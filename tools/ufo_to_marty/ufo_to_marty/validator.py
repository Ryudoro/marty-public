from __future__ import annotations

from collections import Counter

from .conventions import ConventionProfile, DEFAULT_CONVENTIONS
from .diagnostics import DiagnosticBag
from .expressions import CppExpressionTranslator
from .ir import ModelIR
from .model_utils import order_expression_items, particle_bindings
from .structures import ColorEmitter, LorentzEmitter, StructureContext

_SUPPORTED_SPINS = {1, 2, 3}
_SUPPORTED_COLORS = {1, 3, -3, 6, -6, 8}


def _unsupported(bag: DiagnosticBag, strict: bool, code: str, message: str, context=None) -> None:
    method = bag.error if strict else bag.warning
    method(code, message, context)


def validate_model(
    model: ModelIR,
    *,
    strict: bool = False,
    conventions: ConventionProfile = DEFAULT_CONVENTIONS,
) -> DiagnosticBag:
    bag = DiagnosticBag()
    particle_names = [particle.name for particle in model.particles]
    parameter_names = [parameter.name for parameter in model.parameters]
    coupling_names = [coupling.name for coupling in model.couplings]
    lorentz_names = [item.name for item in model.lorentz]
    vertex_names = [item.name for item in model.vertices]

    if not model.particles:
        bag.error("empty-particle-list", "UFO model contains no particles")

    for label, values in (
        ("particle", particle_names),
        ("parameter", parameter_names),
        ("coupling", coupling_names),
        ("Lorentz structure", lorentz_names),
        ("vertex", vertex_names),
    ):
        duplicates = sorted(name for name, count in Counter(values).items() if count > 1)
        for duplicate in duplicates:
            bag.error("duplicate-name", f"Duplicate {label} name: {duplicate}")

    known_parameters = set(parameter_names)
    by_particle = {particle.name: particle for particle in model.particles}
    pdg_counts = Counter(particle.pdg_code for particle in model.particles)
    for particle in model.particles:
        if particle.spin not in _SUPPORTED_SPINS:
            _unsupported(
                bag,
                strict,
                "unsupported-spin",
                f"Particle {particle.name} has unsupported UFO spin {particle.spin}",
            )
        if particle.color not in _SUPPORTED_COLORS:
            _unsupported(
                bag,
                strict,
                "unsupported-color",
                f"Particle {particle.name} has unsupported UFO color {particle.color}",
            )
        for property_name, parameter_name in (
            ("mass", particle.mass),
            ("width", particle.width),
        ):
            if parameter_name not in known_parameters:
                bag.error(
                    "unknown-particle-parameter",
                    f"Particle {particle.name} {property_name} refers to unknown parameter "
                    f"{parameter_name}",
                )
        if not particle.selfconjugate:
            partner = by_particle.get(particle.antiname)
            if partner is None:
                bag.error(
                    "missing-antiparticle",
                    f"Particle {particle.name} refers to absent antiparticle {particle.antiname}",
                )
            else:
                if partner.antiname != particle.name:
                    bag.error(
                        "asymmetric-antiparticle",
                        f"Antiparticle relation {particle.name} <-> {particle.antiname} "
                        "is not symmetric",
                    )
                if partner.spin != particle.spin:
                    bag.error(
                        "antiparticle-spin-mismatch",
                        f"Particle pair {particle.name}/{partner.name} has inconsistent spins",
                    )
                if abs(partner.color) != abs(particle.color):
                    bag.error(
                        "antiparticle-color-mismatch",
                        f"Particle pair {particle.name}/{partner.name} has inconsistent colours",
                    )
                if partner.mass != particle.mass or partner.width != particle.width:
                    bag.warning(
                        "antiparticle-parameter-mismatch",
                        f"Particle pair {particle.name}/{partner.name} does not share mass/width "
                        "parameters",
                    )
                if partner.pdg_code != -particle.pdg_code:
                    bag.warning(
                        "antiparticle-pdg-mismatch",
                        f"Particle pair {particle.name}/{partner.name} does not use opposite PDGs",
                    )
        if pdg_counts[particle.pdg_code] > 1:
            bag.warning(
                "duplicate-pdg",
                f"PDG code {particle.pdg_code} is used more than once",
                particle.name,
            )

    _, unresolved_parameters = order_expression_items(model.parameters)
    if unresolved_parameters:
        _unsupported(
            bag,
            strict,
            "cyclic-parameter-dependencies",
            "UFO parameter dependency graph is cyclic or blocked: "
            + ", ".join(sorted(unresolved_parameters)),
        )

    _, unresolved_couplings = order_expression_items(model.couplings)
    if unresolved_couplings:
        _unsupported(
            bag,
            strict,
            "cyclic-coupling-dependencies",
            "UFO coupling dependency graph is cyclic or blocked: "
            + ", ".join(sorted(unresolved_couplings)),
        )

    scalar_symbols = {name: name for name in parameter_names}
    for parameter in model.parameters:
        try:
            CppExpressionTranslator(scalar_symbols).translate(parameter.value)
        except Exception as exc:  # noqa: BLE001 - aggregate validation
            _unsupported(
                bag,
                strict,
                "unsupported-parameter-expression",
                f"Parameter {parameter.name}: {exc}",
                str(parameter.value),
            )

    coupling_symbols = {
        **scalar_symbols,
        **{name: name for name in coupling_names},
    }
    for coupling in model.couplings:
        try:
            CppExpressionTranslator(coupling_symbols).translate(coupling.value)
        except Exception as exc:  # noqa: BLE001 - aggregate validation
            _unsupported(
                bag,
                strict,
                "unsupported-coupling-expression",
                f"Coupling {coupling.name}: {exc}",
                coupling.value,
            )

    bindings = particle_bindings(model, conventions)
    by_lorentz = {item.name: item for item in model.lorentz}
    known_couplings = set(coupling_names)
    for vertex in model.vertices:
        if not vertex.particles:
            bag.error("empty-vertex", f"Vertex {vertex.name} contains no particles")
        if not vertex.color:
            bag.error("empty-color-basis", f"Vertex {vertex.name} has no colour basis")
        if not vertex.lorentz:
            bag.error("empty-lorentz-basis", f"Vertex {vertex.name} has no Lorentz basis")
        if not vertex.couplings:
            bag.error("empty-coupling-map", f"Vertex {vertex.name} has no couplings")

        unknown_particles = [name for name in vertex.particles if name not in bindings]
        for name in unknown_particles:
            bag.error(
                "unknown-vertex-particle",
                f"Vertex {vertex.name} refers to unknown particle {name}",
            )
        spins = [by_particle[name].spin for name in vertex.particles if name in by_particle]
        colors = [by_particle[name].color for name in vertex.particles if name in by_particle]
        if len(spins) != len(vertex.particles):
            continue
        for lorentz_name in vertex.lorentz:
            item = by_lorentz.get(lorentz_name)
            if item is None:
                bag.error(
                    "unknown-lorentz",
                    f"Vertex {vertex.name} refers to unknown Lorentz object {lorentz_name}",
                )
                continue
            if item.spins != spins:
                bag.warning(
                    "lorentz-spin-mismatch",
                    f"{vertex.name}/{lorentz_name}: declared spins {item.spins}, "
                    f"vertex spins {spins}",
                )
            context = StructureContext(
                spins=spins,
                colors=colors,
                conventions=conventions,
            )
            try:
                LorentzEmitter.parse(item.structure, context)
                context.declarations()
            except Exception as exc:  # noqa: BLE001 - diagnostic aggregation
                _unsupported(
                    bag,
                    strict,
                    "unsupported-lorentz",
                    f"{vertex.name}/{lorentz_name}: {exc}",
                    item.structure,
                )
        for color in vertex.color:
            context = StructureContext(
                spins=spins,
                colors=colors,
                conventions=conventions,
            )
            try:
                ColorEmitter.parse(color, context)
                context.declarations()
            except Exception as exc:  # noqa: BLE001 - diagnostic aggregation
                _unsupported(
                    bag,
                    strict,
                    "unsupported-color-structure",
                    f"{vertex.name}: {exc}",
                    color,
                )
        for mapping in vertex.couplings:
            if mapping.coupling not in known_couplings:
                bag.error(
                    "unknown-coupling",
                    f"Vertex {vertex.name} refers to unknown coupling {mapping.coupling}",
                )
            if not 0 <= mapping.color_index < len(vertex.color):
                bag.error(
                    "invalid-color-index",
                    f"Vertex {vertex.name} coupling color index "
                    f"{mapping.color_index} is invalid",
                )
            if not 0 <= mapping.lorentz_index < len(vertex.lorentz):
                bag.error(
                    "invalid-lorentz-index",
                    f"Vertex {vertex.name} coupling Lorentz index "
                    f"{mapping.lorentz_index} is invalid",
                )

    optional = model.metadata.get("optional_collections", {})
    ct_vertices = int(optional.get("ct_vertices", 0) or 0)
    ct_parameters = int(optional.get("ct_parameters", 0) or 0)
    form_factors = int(optional.get("form_factors", 0) or 0)
    if ct_vertices or ct_parameters:
        bag.warning(
            "ignored-counterterms",
            f"UFO contains {ct_vertices} counterterm vertices and "
            f"{ct_parameters} counterterm parameters; ordinary vertices are imported, "
            "UV/R2 collections are not.",
        )
    if form_factors:
        _unsupported(
            bag,
            strict,
            "ignored-form-factors",
            f"UFO declares {form_factors} form factors, which are not supported",
        )

    bag.info(
        "model-counts",
        f"UFO contains {len(model.particles)} particle entries, "
        f"{len(model.vertices)} vertices, {len(model.lorentz)} Lorentz objects "
        f"and {len(model.couplings)} couplings.",
    )
    return bag
