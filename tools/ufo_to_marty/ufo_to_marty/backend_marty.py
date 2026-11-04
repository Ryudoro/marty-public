from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from .conventions import ConventionProfile, DEFAULT_CONVENTIONS
from .diagnostics import DiagnosticBag
from .errors import ConversionError, UnsupportedStructureError
from .expressions import CppExpressionTranslator
from .ir import ModelIR
from .model_utils import canonical_particles, particle_bindings, order_expression_items
from .naming import cpp_identifier, cpp_string
from .structures import ColorEmitter, LorentzEmitter, StructureContext


@dataclass(frozen=True, slots=True)
class MartyBackendOptions:
    model_name: str
    namespace: str = "mty::ufo"
    strict: bool = True
    conventions: ConventionProfile = DEFAULT_CONVENTIONS


@dataclass(frozen=True, slots=True)
class MartyBackendResult:
    header_path: Path
    source_path: Path
    manifest_path: Path
    verifier_path: Path
    generated_vertices: int
    skipped_vertices: int


_SUPPORTED_SPINS = {1, 2, 3}
_SUPPORTED_COLORS = {1, 3, -3, 6, -6, 8}

_COLOR_REP = {
    3: "{1, 0}",
    -3: "{0, 1}",
    6: "{2, 0}",
    -6: "{0, 2}",
    8: "{1, 1}",
}


def _cpp_namespace_open(namespace: str) -> str:
    return "\n".join(f"namespace {part} {{" for part in namespace.split("::") if part)


def _cpp_namespace_close(namespace: str) -> str:
    return "\n".join(
        f"}} // namespace {part}" for part in reversed([p for p in namespace.split("::") if p])
    )


def _particle_constructor(spin: int) -> str:
    if spin == 1:
        return "mty::scalarboson_s"
    if spin == 2:
        return "mty::diracfermion_s"
    if spin == 3:
        return "mty::vectorboson_s"
    raise UnsupportedStructureError(f"Unsupported particle spin {spin}")


def _complex_property(type_name: str) -> str:
    return (
        "csl::ComplexProperty::Complex"
        if type_name.lower() == "complex"
        else "csl::ComplexProperty::Real"
    )


def _cpp_vector_strings(values: list[str]) -> str:
    return "{" + ", ".join(f'\"{cpp_string(value)}\"' for value in values) + "}"


class MartyBackend:
    def __init__(
        self,
        model: ModelIR,
        options: MartyBackendOptions,
        diagnostics: DiagnosticBag,
    ) -> None:
        self.model = model
        self.options = options
        self.diagnostics = diagnostics
        self.class_name = cpp_identifier(options.model_name, prefix="UFOModel")
        if self.class_name[0].islower():
            self.class_name = self.class_name[0].upper() + self.class_name[1:]
        self.file_stem = cpp_identifier(options.model_name, prefix="ufo_model").lower()
        all_canonical = canonical_particles(model, options.conventions)
        self.canonical = [
            item
            for item in all_canonical
            if item.particle.spin in _SUPPORTED_SPINS
            and item.particle.color in _SUPPORTED_COLORS
        ]
        self.skipped_particles = [
            {
                "canonical": item.particle.name,
                "spin": item.particle.spin,
                "color": item.particle.color,
                "aliases": [alias.ufo_name for alias in item.aliases],
                "reason": (
                    f"unsupported particle spin {item.particle.spin}"
                    if item.particle.spin not in _SUPPORTED_SPINS
                    else f"unsupported particle color {item.particle.color}"
                ),
            }
            for item in all_canonical
            if item.particle.spin not in _SUPPORTED_SPINS
            or item.particle.color not in _SUPPORTED_COLORS
        ]
        self.bindings = {
            alias.ufo_name: alias
            for canonical in self.canonical
            for alias in canonical.aliases
        }
        for skipped in self.skipped_particles:
            self.diagnostics.warning(
                "skipped-particle",
                f"Particle {skipped['canonical']} skipped: {skipped['reason']}",
            )
        self.by_particle = {item.name: item for item in model.particles}
        self.by_lorentz = {item.name: item for item in model.lorentz}
        self.by_coupling = {item.name: item for item in model.couplings}
        self.parameter_cpp = {
            item.name: f'ufoParameters_.at("{cpp_string(item.name)}")'
            for item in model.parameters
        }
        self.coupling_cpp = {
            item.name: f'ufoCouplings_.at("{cpp_string(item.name)}")'
            for item in model.couplings
        }
        self.generated_vertex_metadata: list[dict[str, Any]] = []
        self.skipped_vertices: list[dict[str, str]] = []

    def write(self, output_dir: Path) -> MartyBackendResult:
        output_dir.mkdir(parents=True, exist_ok=True)
        header = output_dir / f"{self.file_stem}.h"
        source = output_dir / f"{self.file_stem}.cpp"
        manifest = output_dir / f"{self.file_stem}.manifest.json"
        verifier = output_dir / f"verify_{self.file_stem}.cpp"

        source_text = self._render_source()
        header.write_text(self._render_header(), encoding="utf-8")
        source.write_text(source_text, encoding="utf-8")
        manifest.write_text(
            json.dumps(self._manifest(), indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        verifier.write_text(self._render_verifier(), encoding="utf-8")
        return MartyBackendResult(
            header,
            source,
            manifest,
            verifier,
            len(self.generated_vertex_metadata),
            len(self.skipped_vertices),
        )

    def _render_header(self) -> str:
        namespace = self.options.namespace
        return f'''// Generated by ufo-to-marty. Do not edit manually.
#pragma once

#include <marty.h>

#include <cstddef>
#include <iosfwd>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

{_cpp_namespace_open(namespace)}

class {self.class_name} final : public mty::Model {{
  public:
    {self.class_name}();

    [[nodiscard]] mty::Particle getUFOParticle(std::string_view name) const;
    [[nodiscard]] mty::Insertion getUFOInsertion(
        std::string_view name,
        bool incoming
    ) const;
    [[nodiscard]] csl::Expr getUFOParameter(std::string_view name) const;
    [[nodiscard]] csl::Expr getUFOCoupling(std::string_view name) const;
    [[nodiscard]] std::vector<mty::FeynmanRule> getImportedRules(
        std::string_view particleFilter = {{}},
        std::size_t maxRules = 0
    ) const;
    [[nodiscard]] bool validateImportedModel(std::ostream &out) const;
    void dumpImportedRules(
        std::ostream &out,
        std::string_view particleFilter = {{}},
        std::size_t maxRules = 20
    ) const;

    [[nodiscard]] std::size_t getUFOParticleAliasCount() const noexcept
    {{
        return ufoParticles_.size();
    }}

    [[nodiscard]] std::size_t getUFOCanonicalParticleCount() const noexcept
    {{
        return {len(self.canonical)};
    }}

    [[nodiscard]] std::size_t getUFOInputVertexCount() const noexcept
    {{
        return {len(self.model.vertices)};
    }}

    [[nodiscard]] std::size_t getUFOVertexCount() const noexcept
    {{
        return {len(self.generated_vertex_metadata)};
    }}

    [[nodiscard]] std::size_t getUFOSkippedVertexCount() const noexcept
    {{
        return {len(self.skipped_vertices)};
    }}

    [[nodiscard]] std::size_t getUFORuntimeZeroVertexCount() const noexcept
    {{
        return ufoRuntimeZeroVertices_.size();
    }}

  private:
    void initUFOParameters();
    void initUFOParticles();
    void initUFOVertices();
    void appendImportedRuleMetadata(std::size_t firstRule);

    std::unordered_map<std::string, csl::Expr> ufoParameters_;
    std::unordered_map<std::string, csl::Expr> ufoCouplings_;
    std::unordered_map<std::string, mty::Particle> ufoParticles_;
    std::unordered_map<std::string, bool> ufoConjugated_;
    std::vector<std::vector<std::string>> ufoVertexParticles_;
    std::vector<std::string> ufoNonZeroVertices_;
    std::vector<std::size_t> ufoVertexRuleCounts_;
    std::vector<std::string> ufoRuntimeZeroVertices_;
}};

{_cpp_namespace_close(namespace)}
'''

    def _translate_scalar(
        self,
        value: object,
        *,
        symbols: dict[str, str],
        fallback_name: str,
        property_name: str,
        context: str,
    ) -> str | None:
        try:
            translated = CppExpressionTranslator(symbols).translate(value)
            return translated.cpp
        except UnsupportedStructureError as exc:
            message = f"{context}: {exc}"
            if self.options.strict:
                raise ConversionError(message) from exc
            self.diagnostics.warning("symbolic-expression-fallback", message)
            return None

    def _render_parameter_init(self) -> str:
        lines = ["void %s::initUFOParameters()" % self.class_name, "{"]
        ordered_parameters, unresolved_parameters = order_expression_items(
            self.model.parameters
        )
        symbols: dict[str, str] = {}
        for parameter in ordered_parameters:
            prop = _complex_property(parameter.type)
            escaped = cpp_string(parameter.name)
            if parameter.name == "ZERO":
                lines.append('    ufoParameters_.emplace("ZERO", CSL_0);')
                symbols[parameter.name] = self.parameter_cpp[parameter.name]
                continue
            value_cpp = None
            if parameter.name not in unresolved_parameters:
                value_cpp = self._translate_scalar(
                    parameter.value,
                    symbols=symbols,
                    fallback_name=parameter.name,
                    property_name=prop,
                    context=f"Parameter {parameter.name}",
                )
            if value_cpp is None:
                lines.append(
                    f'    ufoParameters_.emplace("{escaped}", '
                    f'csl::constant_s("{escaped}", {prop}));'
                )
            elif parameter.nature.lower() == "external":
                # External UFO parameters are independent inputs. Their UFO
                # values are numerical defaults, so preserving them as named
                # CSL constants is both useful and valid.  CSL deliberately
                # rejects symbolic expressions as the value of a Literal.
                lines.append(
                    f'    ufoParameters_.emplace("{escaped}", '
                    f'csl::constant_s("{escaped}", {value_cpp}, {prop}));'
                )
            else:
                # Internal UFO parameters are definitions in terms of other
                # parameters.  Store the translated expression itself rather
                # than trying to use it as the numerical value of a CSL
                # Constant (which raises when the expression is a Sum/Prod).
                lines.append(
                    f'    ufoParameters_.emplace("{escaped}", {value_cpp});'
                )
            symbols[parameter.name] = self.parameter_cpp[parameter.name]

        ordered_couplings, unresolved_couplings = order_expression_items(
            self.model.couplings
        )
        coupling_symbols = dict(self.parameter_cpp)
        coupling_property = "csl::ComplexProperty::Complex"
        for coupling in ordered_couplings:
            escaped = cpp_string(coupling.name)
            value_cpp = None
            if coupling.name not in unresolved_couplings:
                value_cpp = self._translate_scalar(
                    coupling.value,
                    symbols=coupling_symbols,
                    fallback_name=coupling.name,
                    property_name=coupling_property,
                    context=f"Coupling {coupling.name}",
                )
            if value_cpp is None:
                lines.append(
                    f'    ufoCouplings_.emplace("{escaped}", '
                    f'csl::constant_s("{escaped}", {coupling_property}));'
                )
            else:
                # A UFO coupling is normally a symbolic expression such as
                # i*g or i*g_L*ProjL.  It is not a numerical value for a CSL
                # Literal, therefore keep the translated expression directly.
                lines.append(
                    f'    ufoCouplings_.emplace("{escaped}", {value_cpp});'
                )
            coupling_symbols[coupling.name] = self.coupling_cpp[coupling.name]
        lines.append("}")
        return "\n".join(lines)

    def _render_particle_init(self) -> str:
        colored = any(abs(item.particle.color) != 1 for item in self.canonical)
        lines = [f"void {self.class_name}::initUFOParticles()", "{"]
        if colored:
            lines.extend(
                [
                    '    addGaugedGroup(mty::group::Type::SU, "C", 3);',
                    "    init(false);",
                    '    removeParticle("A_C");',
                ]
            )
        for canonical in self.canonical:
            particle = canonical.particle
            constructor = _particle_constructor(particle.spin)
            label = particle.name
            if particle.texname and particle.texname != particle.name:
                label += f" ; {particle.texname}"
            local = f"particle_{canonical.cpp_name}"
            lines.append(
                f'    auto {local} = {constructor}("{cpp_string(label)}", *this);'
            )
            lines.append(
                f"    {local}->setSelfConjugate({'true' if particle.selfconjugate else 'false'});"
            )
            if particle.mass != "ZERO":
                lines.append(
                    f'    {local}->setMass(ufoParameters_.at("{cpp_string(particle.mass)}"));'
                )
            if particle.width != "ZERO":
                lines.append(
                    f'    {local}->setWidth(ufoParameters_.at("{cpp_string(particle.width)}"));'
                )
            if particle.color in _COLOR_REP:
                lines.append(
                    f'    {local}->setGroupRep("C", {_COLOR_REP[particle.color]});'
                )
            if particle.goldstone:
                lines.append(f"    {local}->setPhysical(false);")
            lines.append(f"    addParticle({local}, false);")
            for alias in canonical.aliases:
                lines.append(
                    f'    ufoParticles_.emplace("{cpp_string(alias.ufo_name)}", {local});'
                )
                lines.append(
                    f'    ufoConjugated_.emplace("{cpp_string(alias.ufo_name)}", '
                    f"{'true' if alias.conjugated else 'false'});"
                )
        lines.append("}")
        return "\n".join(lines)

    def _render_vertex(self, vertex_index: int) -> str | None:
        vertex = self.model.vertices[vertex_index]
        unsupported_legs = [
            name for name in vertex.particles if name not in self.bindings
        ]
        if unsupported_legs:
            reason = "references skipped particle(s): " + ", ".join(unsupported_legs)
            message = f"Vertex {vertex.name} skipped: {reason}"
            if self.options.strict:
                raise ConversionError(message)
            self.diagnostics.warning("skipped-vertex", message)
            self.skipped_vertices.append({"name": vertex.name, "reason": reason})
            return None
        particles = [self.by_particle[name] for name in vertex.particles]
        spins = [item.spin for item in particles]
        colors = [item.color for item in particles]
        context = StructureContext(
            spins=spins,
            colors=colors,
            conventions=self.options.conventions,
        )
        try:
            lorentz_cpp = {
                name: LorentzEmitter.parse(self.by_lorentz[name].structure, context)
                for name in vertex.lorentz
            }
            color_cpp = [ColorEmitter.parse(item, context) for item in vertex.color]
            terms = []
            for mapping in vertex.couplings:
                coupling = self.coupling_cpp[mapping.coupling]
                if not self.options.conventions.coupling_contains_vertex_i:
                    coupling = f"(CSL_I * ({coupling}))"
                color = color_cpp[mapping.color_index]
                lorentz = lorentz_cpp[vertex.lorentz[mapping.lorentz_index]]
                terms.append(f"(({coupling}) * ({color}) * ({lorentz}))")
            if not terms:
                raise UnsupportedStructureError("Vertex contains no coupling components")
        except (KeyError, UnsupportedStructureError) as exc:
            message = f"Vertex {vertex.name} skipped: {exc}"
            if self.options.strict:
                raise ConversionError(message) from exc
            self.diagnostics.warning("skipped-vertex", message)
            self.skipped_vertices.append({"name": vertex.name, "reason": str(exc)})
            return None

        declarations = context.declarations(model_var="(*this)")
        block: list[str] = ["    {", f"        // UFO vertex {vertex.name}"]
        n = len(vertex.particles)
        momentum_items = ", ".join(
            f'csl::Tensor("p_{index + 1}", &csl::Minkowski)' for index in range(n)
        )
        block.append(
            f"        std::vector<csl::Tensor> momenta = {{{momentum_items}}};"
        )
        block.append("        std::vector<mty::QuantumField> fields;")
        block.append(f"        fields.reserve({n});")
        for index, particle_name in enumerate(vertex.particles):
            escaped = cpp_string(particle_name)
            block.extend(
                [
                    "        {",
                    f'            csl::Expr fieldExpr = ufoParticles_.at("{escaped}")->getInstance(momenta.at({index}));',
                    f'            if (ufoConjugated_.at("{escaped}"))',
                    "                fieldExpr = csl::GetComplexConjugate(fieldExpr);",
                    "            auto fieldPtr = std::dynamic_pointer_cast<mty::QuantumField>(fieldExpr);",
                    f'            HEPAssert(fieldPtr, mty::error::TypeError, "Cannot instantiate UFO leg {escaped}");',
                    "            mty::QuantumField field = *fieldPtr;",
                    "            const bool ufoParticleFlag = field.isComplexConjugate();",
                    "            field.setParticle(ufoParticleFlag);",
                    f"            field.setIncoming({'true' if self.options.conventions.all_momenta_incoming else 'false'});",
                    "            field.setExternal(true);",
                    "            fields.push_back(std::move(field));",
                    "        }",
                ]
            )
        for declaration in declarations:
            block.append(f"        {declaration}")
        if any("colorGroup->" in expression for expression in color_cpp):
            block.append("        auto *colorGroup = getGauge()->getGaugedGroup(0);")
        expression = terms[0] if len(terms) == 1 else "csl::sum_s({" + ", ".join(terms) + "})"
        block.append(
            '        const bool traceVertex = std::getenv("MARTY_UFO_IMPORT_TRACE") != nullptr;'
        )
        block.append(
            f'        if (traceVertex) std::cerr << "[UFO import trace] begin {cpp_string(vertex.name)}\\n";'
        )
        block.append(f"        csl::Expr vertexExpression = {expression};")
        block.append(
            "        vertexExpression = csl::DeepRefreshed(vertexExpression);"
        )
        block.append("        if (vertexExpression == CSL_0) {")
        block.append(
            f'            ufoRuntimeZeroVertices_.push_back("{cpp_string(vertex.name)}");'
        )
        block.append(
            f'            if (traceVertex) std::cerr << "[UFO import trace] skip zero {cpp_string(vertex.name)}\\n";'
        )
        block.append("        } else {")
        block.append(
            "            const std::size_t firstRule = getFeynmanRules().size();"
        )
        block.append(
            "            mty::AddExternalFeynmanRule("
            "*this, fields, vertexExpression);"
        )
        block.append(
            "            const std::size_t generatedRuleCount "
            "= getFeynmanRules().size() - firstRule;"
        )
        block.append(
            f'            ufoNonZeroVertices_.push_back("{cpp_string(vertex.name)}");'
        )
        block.append(
            "            ufoVertexRuleCounts_.push_back(generatedRuleCount);"
        )
        block.append("            appendImportedRuleMetadata(firstRule);")
        block.append(
            f'            if (traceVertex) std::cerr << "[UFO import trace] end {cpp_string(vertex.name)} rules+=" << generatedRuleCount << "\\n";'
        )
        block.append("        }")
        block.append("    }")
        self.generated_vertex_metadata.append(
            {
                "name": vertex.name,
                "particles": vertex.particles,
                "arity": len(vertex.particles),
                "components": len(terms),
                "color": list(vertex.color),
                "lorentz": [
                    {
                        "name": name,
                        "spins": list(self.by_lorentz[name].spins),
                        "structure": self.by_lorentz[name].structure,
                    }
                    for name in vertex.lorentz
                ],
                "couplings": [
                    {
                        "color_index": mapping.color_index,
                        "lorentz_index": mapping.lorentz_index,
                        "name": mapping.coupling,
                        "value": self.by_coupling[mapping.coupling].value,
                        "order": dict(self.by_coupling[mapping.coupling].order),
                    }
                    for mapping in vertex.couplings
                ],
            }
        )
        return "\n".join(block)

    def _render_vertex_init(self) -> str:
        self.generated_vertex_metadata.clear()
        self.skipped_vertices.clear()
        blocks = []
        for index in range(len(self.model.vertices)):
            block = self._render_vertex(index)
            if block:
                blocks.append(block)
        return "\n".join(
            [
                f"void {self.class_name}::initUFOVertices()",
                "{",
                *blocks,
                "}",
            ]
        )

    def _render_rule_metadata_helper(self) -> str:
        return f'''void {self.class_name}::appendImportedRuleMetadata(std::size_t firstRule)
{{
    const auto &rules = getFeynmanRules();
    if (firstRule > rules.size())
        return;

    for (std::size_t i = firstRule; i < rules.size(); ++i) {{
        std::vector<std::string> names;
        const auto &fields = rules[i].getFieldProduct();
        names.reserve(fields.size());
        for (const auto &storedField : fields) {{
            const auto physicalField = storedField.getConjugatedField();
            std::string matched;
            for (const auto &[name, particle] : ufoParticles_) {{
                if (physicalField.getQuantumParent() != particle.get())
                    continue;
                const auto conjugated = ufoConjugated_.find(name);
                if (conjugated == ufoConjugated_.end())
                    continue;
                if (!physicalField.isSelfConjugate()
                    && physicalField.isComplexConjugate() != conjugated->second) {{
                    continue;
                }}
                if (matched.empty() || name < matched)
                    matched = name;
            }}
            names.push_back(matched.empty() ? std::string("<unmapped>") : matched);
        }}
        ufoVertexParticles_.push_back(std::move(names));
    }}
}}'''

    def _render_validation(self) -> str:
        expected = len(self.generated_vertex_metadata)
        return f'''bool {self.class_name}::validateImportedModel(std::ostream &out) const
{{
    bool valid = true;
    const auto &rules = const_cast<{self.class_name} *>(this)->getFeynmanRules();
    if (ufoParticles_.size() != {sum(len(item.aliases) for item in self.canonical)}) {{
        out << "[UFO validation] particle alias count mismatch: "
            << ufoParticles_.size() << " != {sum(len(item.aliases) for item in self.canonical)}\\n";
        valid = false;
    }}
    if (ufoNonZeroVertices_.size() + ufoRuntimeZeroVertices_.size()
        != {expected}) {{
        out << "[UFO validation] nonzero/runtime-zero vertex partition mismatch: "
            << ufoNonZeroVertices_.size() << " + "
            << ufoRuntimeZeroVertices_.size() << " != {expected}\\n";
        valid = false;
    }}
    if (ufoNonZeroVertices_.size() != ufoVertexRuleCounts_.size()) {{
        out << "[UFO validation] per-vertex rule-count metadata mismatch\\n";
        valid = false;
    }}
    std::size_t countedRules = 0;
    std::size_t noNewRuleVertices = 0;
    const std::size_t countedVertices = std::min(
        ufoNonZeroVertices_.size(), ufoVertexRuleCounts_.size());
    for (std::size_t i = 0; i < countedVertices; ++i) {{
        const std::size_t count = ufoVertexRuleCounts_[i];
        countedRules += count;
        if (count == 0) {{
            ++noNewRuleVertices;
        }}
    }}
    if (noNewRuleVertices != 0) {{
        out << "[UFO validation] " << noNewRuleVertices
            << " nonzero UFO vertex/vertices produced no new MARTY rule "
               "after canonicalization/deduplication\\n";
    }}
    if (countedRules != rules.size()) {{
        out << "[UFO validation] per-vertex rule-count sum mismatch: "
            << countedRules << " != " << rules.size() << '\\n';
        valid = false;
    }}
    if (!ufoRuntimeZeroVertices_.empty()) {{
        out << "[UFO validation] skipped " << ufoRuntimeZeroVertices_.size()
            << " exactly-zero UFO vertex/vertices at runtime:";
        for (const auto &name : ufoRuntimeZeroVertices_)
            out << ' ' << name;
        out << '\\n';
    }}
    if (ufoVertexParticles_.size() != rules.size()) {{
        out << "[UFO validation] vertex metadata count mismatch\\n";
        valid = false;
    }}

    const bool deepValidation = std::getenv("MARTY_UFO_DEEP_VALIDATE") != nullptr;
    const bool traceValidation = std::getenv("MARTY_UFO_IMPORT_TRACE") != nullptr;
    const std::size_t checked = std::min(rules.size(), ufoVertexParticles_.size());
    for (std::size_t i = 0; i < checked; ++i) {{
        if (traceValidation)
            out << "[UFO validation trace] rule " << i << " / " << checked << '\\n';
        const auto &rule = rules[i];
        const auto &expectedParticles = ufoVertexParticles_[i];
        if (rule.isZero() || rule.isEmpty()) {{
            out << "[UFO validation] rule " << i << " is empty or zero\\n";
            valid = false;
            continue;
        }}
        if (rule.getFieldProduct().size() != expectedParticles.size()) {{
            out << "[UFO validation] rule " << i << " has wrong arity\\n";
            valid = false;
            continue;
        }}
        for (std::size_t leg = 0; leg < expectedParticles.size(); ++leg) {{
            const auto &name = expectedParticles[leg];
            if (name == "<unmapped>") {{
                out << "[UFO validation] rule " << i << ", leg " << leg
                    << " cannot be mapped to a UFO particle\\n";
                valid = false;
                continue;
            }}
            const auto &storedField = rule.getFieldProduct()[leg];
            const auto physicalField = storedField.getConjugatedField();
            if (physicalField.getQuantumParent() != ufoParticles_.at(name).get()) {{
                out << "[UFO validation] rule " << i << ", leg " << leg
                    << " maps to the wrong particle\\n";
                valid = false;
            }}
            const bool expectedConjugated = ufoConjugated_.at(name);
            if (!physicalField.isSelfConjugate()
                && physicalField.isComplexConjugate() != expectedConjugated) {{
                out << "[UFO validation] rule " << i << ", leg " << leg
                    << " has the wrong conjugation\\n";
                valid = false;
            }}
        }}
        if (deepValidation) {{
            mty::FeynmanRule expandedRule = rule;
            csl::Tensor validationPoint("ufo_validation_x_" + std::to_string(i),
                                        &csl::Minkowski);
            std::vector<csl::Tensor> validationMomenta;
            validationMomenta.reserve(expectedParticles.size());
            for (std::size_t leg = 0; leg < expectedParticles.size(); ++leg) {{
                validationMomenta.emplace_back(
                    "ufo_validation_p_" + std::to_string(i) + "_"
                        + std::to_string(leg),
                    &csl::Minkowski);
            }}
            auto firstMomentum = validationMomenta.begin();
            csl::Expr expanded = expandedRule.getFieldProduct(
                validationPoint, firstMomentum, validationMomenta.end());
            if (expanded == CSL_0) {{
                out << "[UFO validation] rule " << i
                    << " cannot be expanded for amplitude construction\\n";
                valid = false;
            }}
        }}
    }}
    if (valid)
        out << "[UFO validation] model import is internally consistent.\\n";
    return valid;
}}'''

    def _render_rule_dump(self) -> str:
        return f'''std::vector<mty::FeynmanRule> {self.class_name}::getImportedRules(
    std::string_view particleFilter,
    std::size_t maxRules
) const
{{
    const auto &rules = const_cast<{self.class_name} *>(this)->getFeynmanRules();
    const std::size_t available = std::min(rules.size(), ufoVertexParticles_.size());
    std::vector<mty::FeynmanRule> selected;
    selected.reserve(maxRules == 0 ? available : std::min(maxRules, available));
    for (std::size_t i = 0; i < available; ++i) {{
        const auto &particles = ufoVertexParticles_[i];
        if (!particleFilter.empty()
            && std::find(particles.begin(), particles.end(), particleFilter)
                == particles.end()) {{
            continue;
        }}
        if (maxRules != 0 && selected.size() >= maxRules)
            break;
        selected.push_back(rules[i]);
    }}
    return selected;
}}

void {self.class_name}::dumpImportedRules(
    std::ostream &out,
    std::string_view particleFilter,
    std::size_t maxRules
) const
{{
    const auto &rules = const_cast<{self.class_name} *>(this)->getFeynmanRules();
    const std::size_t available = std::min(rules.size(), ufoVertexParticles_.size());
    std::size_t shown = 0;
    for (std::size_t i = 0; i < available; ++i) {{
        const auto &particles = ufoVertexParticles_[i];
        if (!particleFilter.empty()
            && std::find(particles.begin(), particles.end(), particleFilter)
                == particles.end()) {{
            continue;
        }}
        if (maxRules != 0 && shown >= maxRules)
            break;
        out << "[UFO->MARTY rule " << i << "] ";
        for (const auto &name : particles)
            out << name << ' ';
        out << '\\n' << rules[i] << '\\n';
        ++shown;
    }}
    out << "[UFO->MARTY rule dump] shown " << shown
        << " / " << available << " imported rules";
    if (!particleFilter.empty())
        out << " containing '" << particleFilter << "'";
    out << '\\n';
}}'''

    def _render_source(self) -> str:
        # Render vertices first because validation embeds the generated count.
        vertex_init = self._render_vertex_init()
        namespace = self.options.namespace
        return f'''// Generated by ufo-to-marty. Do not edit manually.
#include "{self.file_stem}.h"

#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <utility>

{_cpp_namespace_open(namespace)}

{self.class_name}::{self.class_name}()
{{
    setEnableChecks(false);
    initUFOParameters();
    initUFOParticles();
    beginExternalFeynmanRules();
    initUFOVertices();
}}

mty::Particle {self.class_name}::getUFOParticle(std::string_view name) const
{{
    auto found = ufoParticles_.find(std::string(name));
    if (found == ufoParticles_.end())
        throw std::out_of_range("Unknown UFO particle: " + std::string(name));
    return found->second;
}}

mty::Insertion {self.class_name}::getUFOInsertion(
    std::string_view name,
    bool incoming
) const
{{
    auto particle = getUFOParticle(name);
    mty::Insertion insertion(particle);
    auto conjugated = ufoConjugated_.find(std::string(name));
    if (conjugated == ufoConjugated_.end())
        throw std::out_of_range("Unknown UFO particle: " + std::string(name));
    if (conjugated->second && !particle->isSelfConjugate())
        insertion = mty::AntiPart(insertion);
    return incoming ? mty::Incoming(insertion) : mty::Outgoing(insertion);
}}

csl::Expr {self.class_name}::getUFOParameter(std::string_view name) const
{{
    auto found = ufoParameters_.find(std::string(name));
    if (found == ufoParameters_.end())
        throw std::out_of_range("Unknown UFO parameter: " + std::string(name));
    return found->second;
}}

csl::Expr {self.class_name}::getUFOCoupling(std::string_view name) const
{{
    auto found = ufoCouplings_.find(std::string(name));
    if (found == ufoCouplings_.end())
        throw std::out_of_range("Unknown UFO coupling: " + std::string(name));
    return found->second;
}}

{self._render_parameter_init()}

{self._render_particle_init()}

{vertex_init}

{self._render_rule_metadata_helper()}

{self._render_rule_dump()}

{self._render_validation()}

{_cpp_namespace_close(namespace)}
'''

    def _render_verifier(self) -> str:
        qualified = "::".join(
            [part for part in self.options.namespace.split("::") if part]
            + [self.class_name]
        )
        return rf'''// Generated runtime test for {self.class_name}.
#include "{self.file_stem}.h"

#include <cstdlib>
#include <iostream>
#include <map>
#include <memory>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {{

std::size_t parseOptionalCount(int &i, int argc, char **argv, std::size_t fallback)
{{
    if (i + 1 < argc && argv[i + 1][0] != '-')
        return static_cast<std::size_t>(
            std::strtoull(argv[++i], nullptr, 10));
    return fallback;
}}

bool containsRawLorentzObjects(csl::Expr const &expression)
{{
    // Indexed momenta are not by themselves evidence of an unfinished
    // Lorentz reduction: e.g. p_mu q^mu is already a scalar even if MARTY has
    // not rewritten it as s_ij.  First reject genuinely free indices, then
    // look for unreduced Dirac/Lorentz tensors that numerical code generation
    // cannot consume directly.
    if (!csl::Abbrev::getFreeStructure(expression).empty())
        return true;

    if (expression->dependsOn(mty::dirac4.gamma.get())
        || expression->dependsOn(mty::dirac4.gamma_chir.get())
        || expression->dependsOn(mty::dirac4.sigma.get())
        || expression->dependsOn(mty::dirac4.P_L.get())
        || expression->dependsOn(mty::dirac4.P_R.get())
        || expression->dependsOn(mty::dirac4.C_matrix.get())
        || expression->dependsOn(csl::Minkowski.getEpsilon().get()))
        return true;

    std::ostringstream out;
    out << expression;
    const std::string text = out.str();
    return text.find("g_Minko_{{") != std::string::npos;
}}

std::shared_ptr<mty::wick::Graph> buildDisplayableRuleGraph(
    mty::FeynmanRule const &rule,
    std::size_t ruleIndex)
{{
    auto const &ruleFields = rule.getFieldProduct();
    if (ruleFields.empty())
        return {{}};

    const csl::Tensor vertexPoint(
        "ufo_rule_vertex_" + std::to_string(ruleIndex),
        &csl::Minkowski);
    std::map<csl::Tensor, std::size_t> vertexIds;
    vertexIds.emplace(vertexPoint, ruleIndex);

    std::vector<mty::QuantumField> graphFields;
    graphFields.reserve(2 * ruleFields.size());
    std::vector<mty::QuantumFieldParent *> madePhysical;
    std::vector<mty::QuantumFieldParent *> madeEnabled;

    for (std::size_t leg = 0; leg < ruleFields.size(); ++leg) {{
        auto *parent = ruleFields[leg].getQuantumParent();
        if (not parent->isPhysical()) {{
            parent->setPhysical(true);
            madePhysical.push_back(parent);
        }}
        if (not parent->isEnabledInDiagrams()) {{
            parent->setEnabledInDiagrams(true);
            madeEnabled.push_back(parent);
        }}

        mty::QuantumField internal = ruleFields[leg];
        internal.setPoint(vertexPoint);
        internal.setExternal(false);
        internal.setIncoming(false);
        internal.setParticle(internal.isComplexConjugate());
        internal.setDerivativeStructure(csl::IndexStructure());
        graphFields.push_back(internal);

        mty::QuantumField external = internal.getConjugatedField();
        const csl::Tensor externalPoint(
            "ufo_rule_leg_" + std::to_string(ruleIndex) + "_"
                + std::to_string(leg),
            &csl::Minkowski);
        external.setPoint(externalPoint);
        external.setExternal(true);
        external.setIncoming(true);
        external.setParticle(external.isComplexConjugate());
        external.setDerivativeStructure(csl::IndexStructure());
        graphFields.push_back(external);
    }}

    // Build the topology directly from QuantumField objects.  Going through
    // a CSL product is incorrect here because the copied Lorentz/Dirac indices
    // belong to the analytical rule and can appear twice with the same
    // variance before Wick contraction (for example nu, nu in an FFV rule).
    // The Graph API only needs the field topology for visualisation.
    std::vector<std::shared_ptr<mty::wick::Graph>> frontier;
    frontier.push_back(std::make_shared<mty::wick::Graph>(
        graphFields, vertexIds, true));

    const std::size_t maxSteps = graphFields.size() / 2;
    for (std::size_t step = 0; step < maxSteps; ++step) {{
        std::vector<std::shared_ptr<mty::wick::Graph>> next;
        for (auto const &graph : frontier) {{
            if (graph && graph->isFullyConnected()) {{
                next.push_back(graph);
                continue;
            }}
            if (!graph)
                continue;
            auto expanded = graph->contractionStep();
            for (auto &candidate : expanded) {{
                if (candidate && candidate->isPhysical())
                    next.push_back(std::move(candidate));
            }}
        }}
        frontier = std::move(next);
        if (frontier.empty())
            break;
    }}

    for (auto *parent : madePhysical)
        parent->setPhysical(false);
    for (auto *parent : madeEnabled)
        parent->setEnabledInDiagrams(false);

    for (auto const &graph : frontier) {{
        if (graph && !graph->empty() && graph->isFullyConnected()
            && graph->isPhysical() && graph->isValid())
            return graph;
    }}
    return {{}};
}}

std::vector<std::shared_ptr<mty::wick::Graph>> buildDisplayableRuleGraphs(
    std::vector<mty::FeynmanRule> const &selectedRules)
{{
    std::vector<std::shared_ptr<mty::wick::Graph>> displayGraphs;
    displayGraphs.reserve(selectedRules.size());
    for (std::size_t i = 0; i < selectedRules.size(); ++i) {{
        auto diagram = buildDisplayableRuleGraph(selectedRules[i], i);
        if (not diagram || diagram->empty()) {{
            std::cerr
                << "[UFO rule viewer] could not reconstruct a drawable "
                   "diagram for selected rule " << i << '\n';
            continue;
        }}
        displayGraphs.push_back(std::move(diagram));
    }}
    return displayGraphs;
}}

void printUsage(char const *program)
{{
    std::cerr
        << "Usage: " << program << " [options]\n"
        << "  --dump-rules [N]           print imported MARTY rules\n"
        << "  --show-rules [N]           open MARTY rule viewer\n"
        << "  --save-rules FILE          save selected rule diagrams as JSON\n"
        << "  --particle UFO_NAME        filter rule operations\n"
        << "  --incoming UFO_NAME        add an incoming process leg (repeatable)\n"
        << "  --outgoing UFO_NAME        add an outgoing process leg (repeatable)\n"
        << "  --force-particle UFO_NAME  retain diagrams containing this particle\n"
        << "  --show-amplitude           open MARTY amplitude viewer\n"
        << "  --save-amplitude FILE      save amplitude diagrams as JSON\n"
        << "  --squared-amplitude        calculate and print |M|^2\n"
        << "  --no-amplitude-simplify   keep the raw ruled amplitude before MARTY simplification\n"
        << "  --assert-scalar-square     fail if |M|^2 retains raw Lorentz indices\n"
        << "  --squared-per-diagram      square each diagram independently\n"
        << "  --expect-min-diagrams N    fail below this diagram count\n"
        << "  --expect-diagrams N        require exactly this diagram count\n";
}}

}} // namespace

int main(int argc, char **argv)
{{
    try {{
        {qualified} model;
        const bool valid = model.validateImportedModel(std::cout);

        bool dumpRules = false;
        bool showRules = false;
        std::size_t ruleLimit = 20;
        std::string particleFilter;
        std::string saveRulesPath;
        std::vector<std::string> incomingNames;
        std::vector<std::string> outgoingNames;
        std::vector<std::string> forcedParticles;
        bool showAmplitude = false;
        bool squaredAmplitude = false;
        bool simplifyAmplitude = true;
        bool assertScalarSquare = false;
        bool squaredPerDiagram = false;
        std::string saveAmplitudePath;
        std::size_t expectedMinDiagrams = 0;
        std::optional<std::size_t> expectedDiagrams;

        for (int i = 1; i < argc; ++i) {{
            const std::string arg = argv[i];
            if (arg == "--dump-rules") {{
                dumpRules = true;
                ruleLimit = parseOptionalCount(i, argc, argv, 20);
            }} else if (arg == "--show-rules") {{
                showRules = true;
                ruleLimit = parseOptionalCount(i, argc, argv, 20);
            }} else if (arg == "--save-rules" && i + 1 < argc) {{
                saveRulesPath = argv[++i];
            }} else if (arg == "--particle" && i + 1 < argc) {{
                particleFilter = argv[++i];
            }} else if (arg == "--incoming" && i + 1 < argc) {{
                incomingNames.emplace_back(argv[++i]);
            }} else if (arg == "--outgoing" && i + 1 < argc) {{
                outgoingNames.emplace_back(argv[++i]);
            }} else if (arg == "--force-particle" && i + 1 < argc) {{
                forcedParticles.emplace_back(argv[++i]);
            }} else if (arg == "--show-amplitude") {{
                showAmplitude = true;
            }} else if (arg == "--save-amplitude" && i + 1 < argc) {{
                saveAmplitudePath = argv[++i];
            }} else if (arg == "--squared-amplitude") {{
                squaredAmplitude = true;
            }} else if (arg == "--no-amplitude-simplify") {{
                simplifyAmplitude = false;
            }} else if (arg == "--assert-scalar-square") {{
                assertScalarSquare = true;
            }} else if (arg == "--squared-per-diagram") {{
                squaredPerDiagram = true;
            }} else if (arg == "--expect-min-diagrams" && i + 1 < argc) {{
                expectedMinDiagrams = static_cast<std::size_t>(
                    std::strtoull(argv[++i], nullptr, 10));
            }} else if (arg == "--expect-diagrams" && i + 1 < argc) {{
                expectedDiagrams = static_cast<std::size_t>(
                    std::strtoull(argv[++i], nullptr, 10));
            }} else {{
                printUsage(argv[0]);
                return 2;
            }}
        }}

        if (dumpRules)
            model.dumpImportedRules(std::cout, particleFilter, ruleLimit);

        if (showRules || !saveRulesPath.empty()) {{
            auto selectedRules = model.getImportedRules(particleFilter, ruleLimit);
            if (selectedRules.empty()) {{
                std::cerr << "[UFO rule viewer] no imported rule matches the selection\n";
                return 1;
            }}
            std::cout << "[UFO rule viewer] selected " << selectedRules.size()
                      << " rule(s)\n";
            auto displayGraphs = buildDisplayableRuleGraphs(selectedRules);
            if (displayGraphs.empty()) {{
                std::cerr
                    << "[UFO rule viewer] no drawable rule diagram could be "
                       "reconstructed\n";
                return 1;
            }}
            std::cout << "[UFO rule viewer] reconstructed "
                      << displayGraphs.size() << " drawable diagram(s)\n";
            if (!saveRulesPath.empty()) {{
                mty::SaveDiagrams(saveRulesPath, displayGraphs, false);
                std::cout << "[UFO rule viewer] saved diagrams to "
                          << saveRulesPath << '\n';
            }}
            if (showRules)
                mty::Show(displayGraphs, false);
        }}

        const bool processRequested
            = !incomingNames.empty() || !outgoingNames.empty();
        if ((showAmplitude || squaredAmplitude || assertScalarSquare
             || squaredPerDiagram || !saveAmplitudePath.empty()
             || !forcedParticles.empty())
            && !processRequested) {{
            std::cerr << "Amplitude options require --incoming/--outgoing legs.\n";
            return 2;
        }}

        if (processRequested) {{
            if (incomingNames.empty() || outgoingNames.empty()) {{
                std::cerr << "A process requires at least one incoming and one "
                             "outgoing leg.\n";
                return 2;
            }}
            std::vector<mty::Insertion> insertions;
            insertions.reserve(incomingNames.size() + outgoingNames.size());
            for (const auto &name : incomingNames)
                insertions.push_back(model.getUFOInsertion(name, true));
            for (const auto &name : outgoingNames)
                insertions.push_back(model.getUFOInsertion(name, false));

            mty::FeynOptions options;
            options.simplifyAmplitudes = simplifyAmplitude;
            for (const auto &name : forcedParticles) {{
                options.addFilter(
                    mty::filter::forceParticle(model.getUFOParticle(name)));
            }}

            std::cout << "[UFO amplitude] tree-level process: ";
            for (std::size_t i = 0; i < incomingNames.size(); ++i) {{
                if (i != 0)
                    std::cout << " + ";
                std::cout << incomingNames[i];
            }}
            std::cout << " -> ";
            for (std::size_t i = 0; i < outgoingNames.size(); ++i) {{
                if (i != 0)
                    std::cout << " + ";
                std::cout << outgoingNames[i];
            }}
            std::cout << '\n';

            auto amplitude = model.computeAmplitude(
                mty::Order::TreeLevel, insertions, options);
            std::cout << "[UFO amplitude] diagrams: " << amplitude.size() << '\n';
            if (expectedMinDiagrams != 0
                && amplitude.size() < expectedMinDiagrams) {{
                std::cerr << "[UFO amplitude] expected at least "
                          << expectedMinDiagrams << " diagram(s)\n";
                return 1;
            }}
            if (expectedDiagrams && amplitude.size() != *expectedDiagrams) {{
                std::cerr << "[UFO amplitude] expected exactly "
                          << *expectedDiagrams << " diagram(s), found "
                          << amplitude.size() << '\n';
                return 1;
            }}

            mty::Display(amplitude);
            if (squaredPerDiagram) {{
                std::size_t squareFailures = 0;
                for (std::size_t i = 0; i < amplitude.size(); ++i) {{
                    std::vector<mty::FeynmanDiagram> oneDiagram{{
                        amplitude.getDiagrams().at(i)}};
                    mty::Amplitude oneAmplitude(
                        amplitude.getOptions(),
                        std::move(oneDiagram),
                        amplitude.getKinematics());
                    try {{
                        const csl::Expr squared
                            = model.computeSquaredAmplitude(oneAmplitude);
                        std::cout
                            << "[UFO squared amplitude diagram " << i
                            << "] PASS\n" << squared << '\n';
                    }} catch (std::exception const &error) {{
                        ++squareFailures;
                        std::cout
                            << "[UFO squared amplitude diagram " << i
                            << "] FAIL\n"
                            << error.what() << '\n';
                    }}
                }}
                std::cout << "[UFO squared-per-diagram summary] "
                          << (amplitude.size() - squareFailures) << " PASS, "
                          << squareFailures << " FAIL\n";
            }}
            if (squaredAmplitude || assertScalarSquare) {{
                const csl::Expr squared = model.computeSquaredAmplitude(amplitude);
                if (assertScalarSquare) {{
                    if (containsRawLorentzObjects(squared)) {{
                        std::cerr
                            << "[UFO scalar square] FAIL: raw Lorentz objects remain\n"
                            << squared << '\n';
                        return 1;
                    }}
                    std::cout
                        << "[UFO scalar square] PASS: fully reduced scalar expression\n";
                }}
                if (squaredAmplitude)
                    std::cout << "[UFO squared amplitude]\n" << squared << '\n';
            }}
            if (!saveAmplitudePath.empty()) {{
                mty::SaveDiagrams(saveAmplitudePath, amplitude);
                std::cout << "[UFO amplitude] saved diagrams to "
                          << saveAmplitudePath << '\n';
            }}
            if (showAmplitude)
                mty::Show(amplitude);
        }}

        return valid ? 0 : 1;
    }} catch (std::exception const &error) {{
        std::cerr << "[UFO verifier error] " << error.what() << '\n';
        return 1;
    }}
}}
'''

    def _manifest(self) -> dict[str, Any]:
        return {
            "format": "ufo-to-marty-manifest-v1",
            "model_name": self.options.model_name,
            "class_name": self.class_name,
            "namespace": self.options.namespace,
            "source": self.model.source,
            "conventions": self.options.conventions.to_dict(),
            "counts": {
                "ufo_particle_entries": len(self.model.particles),
                "canonical_marty_particles": len(self.canonical),
                "skipped_canonical_particles": len(self.skipped_particles),
                "parameters": len(self.model.parameters),
                "couplings": len(self.model.couplings),
                "ufo_vertices": len(self.model.vertices),
                "ufo_decays": len(self.model.decays),
                "generated_vertices": len(self.generated_vertex_metadata),
                "skipped_vertices": len(self.skipped_vertices),
            },
            "skipped_particles": self.skipped_particles,
            "parameters": [
                {
                    "name": parameter.name,
                    "nature": parameter.nature,
                    "type": parameter.type,
                    "value": parameter.value,
                    "lhablock": parameter.lhablock,
                    "lhacode": parameter.lhacode,
                }
                for parameter in self.model.parameters
            ],
            "particles": [
                {
                    "canonical": item.particle.name,
                    "pdg": item.particle.pdg_code,
                    "spin": item.particle.spin,
                    "color": item.particle.color,
                    "mass": item.particle.mass,
                    "width": item.particle.width,
                    "charge": item.particle.charge,
                    "selfconjugate": item.particle.selfconjugate,
                    "aliases": [
                        {
                            "name": alias.ufo_name,
                            "conjugated": alias.conjugated,
                        }
                        for alias in item.aliases
                    ],
                }
                for item in self.canonical
            ],
            "vertices": self.generated_vertex_metadata,
            "decays": [
                {
                    "name": decay.name,
                    "particle": decay.particle,
                    "partial_widths": [
                        {
                            "daughters": channel.daughters,
                            "value": channel.value,
                        }
                        for channel in decay.partial_widths
                    ],
                }
                for decay in self.model.decays
            ],
            "skipped_vertices": self.skipped_vertices,
            "diagnostics": [item.to_dict() for item in self.diagnostics.items],
        }
