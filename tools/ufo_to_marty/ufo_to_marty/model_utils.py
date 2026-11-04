from __future__ import annotations

import ast
from dataclasses import dataclass
from typing import Any, Iterable, TypeVar

from .conventions import ConventionProfile, DEFAULT_CONVENTIONS
from .ir import ModelIR, ParameterIR, ParticleIR
from .naming import cpp_identifier


@dataclass(frozen=True, slots=True)
class ParticleBinding:
    ufo_name: str
    canonical_name: str
    cpp_name: str
    conjugated: bool
    particle: ParticleIR


@dataclass(frozen=True, slots=True)
class CanonicalParticle:
    particle: ParticleIR
    cpp_name: str
    aliases: tuple[ParticleBinding, ...]


def canonical_particles(
    model: ModelIR,
    conventions: ConventionProfile = DEFAULT_CONVENTIONS,
) -> list[CanonicalParticle]:
    by_name = {particle.name: particle for particle in model.particles}
    consumed: set[str] = set()
    result: list[CanonicalParticle] = []
    used_cpp: set[str] = set()

    def unique_cpp(name: str) -> str:
        base = cpp_identifier(name, prefix="particle")
        candidate = base
        index = 2
        while candidate in used_cpp:
            candidate = f"{base}_{index}"
            index += 1
        used_cpp.add(candidate)
        return candidate

    for particle in model.particles:
        if particle.name in consumed:
            continue
        if particle.selfconjugate or particle.name == particle.antiname:
            cpp_name = unique_cpp(particle.name)
            binding = ParticleBinding(
                particle.name,
                particle.name,
                cpp_name,
                False,
                particle,
            )
            result.append(CanonicalParticle(particle, cpp_name, (binding,)))
            consumed.add(particle.name)
            continue

        partner = by_name.get(particle.antiname)
        candidates = [particle]
        if partner is not None and partner.name != particle.name:
            candidates.append(partner)
        if conventions.conjugate_negative_pdg_member:
            canonical = next(
                (item for item in candidates if item.pdg_code > 0), candidates[0]
            )
        else:
            canonical = candidates[0]
        cpp_name = unique_cpp(canonical.name)
        aliases: list[ParticleBinding] = []
        for item in candidates:
            conjugated = item.name != canonical.name
            aliases.append(
                ParticleBinding(
                    item.name,
                    canonical.name,
                    cpp_name,
                    conjugated,
                    item,
                )
            )
            consumed.add(item.name)
        result.append(CanonicalParticle(canonical, cpp_name, tuple(aliases)))
    return result


def particle_bindings(
    model: ModelIR,
    conventions: ConventionProfile = DEFAULT_CONVENTIONS,
) -> dict[str, ParticleBinding]:
    return {
        alias.ufo_name: alias
        for canonical in canonical_particles(model, conventions)
        for alias in canonical.aliases
    }


def expression_names(value: object) -> set[str]:
    if not isinstance(value, str):
        return set()
    try:
        tree = ast.parse(value.replace("^", "**"), mode="eval")
    except SyntaxError:
        return set()
    names = {node.id for node in ast.walk(tree) if isinstance(node, ast.Name)}
    return names - {
        "complex",
        "cmath",
        "math",
        "sqrt",
        "sin",
        "cos",
        "tan",
        "asin",
        "acos",
        "atan",
        "sinh",
        "cosh",
        "tanh",
        "exp",
        "log",
        "complexconjugate",
        "conj",
        "re",
        "im",
        "sec",
        "csc",
        "cot",
        "abs",
        "pi",
        "I",
        "j",
    }


ExpressionItem = TypeVar("ExpressionItem")


def order_expression_items(
    values: Iterable[ExpressionItem],
) -> tuple[list[ExpressionItem], frozenset[str]]:
    """Topologically order named objects exposing ``name`` and ``value``.

    The returned unresolved set contains cycles and all expressions blocked by
    those cycles. Keeping that information separate lets strict conversion
    reject the model while permissive conversion emits safe symbolic fallbacks
    instead of generated ``unordered_map::at`` calls to entries that do not yet
    exist.
    """

    items = list(values)
    by_name: dict[str, Any] = {str(item.name): item for item in items}
    known_names = set(by_name)
    dependencies = {
        str(item.name): expression_names(item.value) & known_names for item in items
    }
    result: list[ExpressionItem] = []
    ready = [str(item.name) for item in items if not dependencies[str(item.name)]]
    emitted: set[str] = set()
    while ready:
        name = ready.pop(0)
        if name in emitted:
            continue
        emitted.add(name)
        result.append(by_name[name])
        for other in items:
            other_name = str(other.name)
            if other_name in emitted:
                continue
            dependencies[other_name].discard(name)
            if not dependencies[other_name] and other_name not in ready:
                ready.append(other_name)

    unresolved = frozenset(known_names - emitted)
    result.extend(item for item in items if str(item.name) in unresolved)
    return result, unresolved


def topological_parameters(parameters: Iterable[ParameterIR]) -> list[ParameterIR]:
    ordered, _ = order_expression_items(parameters)
    return ordered
