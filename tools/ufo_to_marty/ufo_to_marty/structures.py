from __future__ import annotations

import ast
from dataclasses import dataclass, field
from typing import Literal, Sequence

from .conventions import ConventionProfile, DEFAULT_CONVENTIONS
from .errors import UnsupportedStructureError

IndexKind = Literal["lorentz", "dirac", "color_adjoint", "color_fundamental"]


@dataclass(slots=True)
class StructureContext:
    spins: Sequence[int]
    colors: Sequence[int]
    conventions: ConventionProfile = DEFAULT_CONVENTIONS
    dummy_indices: dict[tuple[IndexKind, int], str] = field(default_factory=dict)

    def is_leg_reference(self, value: int) -> bool:
        return value >= (1 if self.conventions.ufo_leg_numbering_starts_at_one else 0)

    def leg_position(self, value: int) -> int:
        if not self.is_leg_reference(value):
            raise UnsupportedStructureError(f"Index {value} is a dummy index, not a leg")
        return value - (1 if self.conventions.ufo_leg_numbering_starts_at_one else 0)

    def index(self, value: int, kind: IndexKind) -> str:
        if self.is_leg_reference(value):
            leg = self.leg_position(value)
            if leg >= len(self.spins):
                raise UnsupportedStructureError(
                    f"Structure references leg {value}, but vertex has {len(self.spins)} legs"
                )
            if kind in {"lorentz", "dirac"}:
                return f"fields.at({leg}).getIndexStructureView().back()"
            return f"fields.at({leg}).getIndexStructureView()[0]"
        key = (kind, value)
        if key not in self.dummy_indices:
            tag = {
                "lorentz": "mu",
                "dirac": "a",
                "color_adjoint": "A",
                "color_fundamental": "i",
            }[kind]
            self.dummy_indices[key] = f"ufo_{tag}_{abs(value)}"
        return self.dummy_indices[key]

    def _color_reference(self, kind: IndexKind) -> str:
        wanted = {8} if kind == "color_adjoint" else {3, 6}
        for leg, color in enumerate(self.colors):
            if abs(color) in wanted:
                return f"fields.at({leg}).getQuantumParent()"
        label = "adjoint" if kind == "color_adjoint" else "fundamental"
        raise UnsupportedStructureError(
            f"Cannot construct a dummy {label} colour index without a matching vertex leg"
        )

    def declarations(self, *, model_var: str = "*this") -> list[str]:
        result: list[str] = []
        for (kind, _), name in sorted(self.dummy_indices.items(), key=lambda item: item[1]):
            if kind == "lorentz":
                result.append(f"csl::Index {name} = mty::MinkowskiIndex();")
            elif kind == "dirac":
                result.append(f"csl::Index {name} = mty::DiracIndex();")
            else:
                reference = self._color_reference(kind)
                result.append(
                    f"csl::Index {name} = {model_var}.generateIndex(\"C\", {reference});"
                )
        return result


class _StructureEmitter(ast.NodeVisitor):
    allowed_functions: set[str] = set()

    def __init__(self, context: StructureContext) -> None:
        self.context = context
        self._dummy_lorentz_uses: dict[int, int] = {}

    def _index(self, value: int, kind: IndexKind) -> str:
        index = self.context.index(value, kind)
        if kind != "lorentz" or self.context.is_leg_reference(value):
            return index

        # UFO uses a repeated negative integer to denote a contracted dummy
        # Lorentz index, without encoding covariant/contravariant variance.
        # CSL requires the two occurrences to have opposite variance.  Emit
        # the first occurrence as the declared index and the second as its
        # flipped (+index) form; repeat this pairing for structures in which
        # the same dummy label occurs more than twice.
        uses = self._dummy_lorentz_uses.get(value, 0)
        self._dummy_lorentz_uses[value] = uses + 1
        return index if uses % 2 == 0 else f"+{index}"

    @classmethod
    def parse(cls, expression: str, context: StructureContext) -> str:
        text = expression.strip().replace("^", "**")
        try:
            node = ast.parse(text, mode="eval").body
        except SyntaxError as exc:
            raise UnsupportedStructureError(
                f"Cannot parse structure {expression!r}: {exc}"
            ) from exc
        return cls(context).visit(node)

    def visit_Constant(self, node: ast.Constant) -> str:
        if isinstance(node.value, int):
            if node.value == 0:
                return "CSL_0"
            if node.value == 1:
                return "CSL_1"
            if node.value == 2:
                return "CSL_2"
            return f"csl::int_s({node.value})"
        if isinstance(node.value, float):
            return f"csl::float_s({node.value:.17g}L)"
        if isinstance(node.value, complex):
            return (
                f"(csl::float_s({node.value.real:.17g}L) + CSL_I * "
                f"csl::float_s({node.value.imag:.17g}L))"
            )
        raise UnsupportedStructureError(f"Unsupported structure literal {node.value!r}")

    def visit_Name(self, node: ast.Name) -> str:
        if node.id in {"I", "j"}:
            return "CSL_I"
        raise UnsupportedStructureError(f"Unsupported bare structure name {node.id!r}")

    def visit_UnaryOp(self, node: ast.UnaryOp) -> str:
        operand = self.visit(node.operand)
        if isinstance(node.op, ast.USub):
            return f"(-({operand}))"
        if isinstance(node.op, ast.UAdd):
            return f"(+({operand}))"
        raise UnsupportedStructureError("Unsupported unary operator in structure")

    def visit_BinOp(self, node: ast.BinOp) -> str:
        left = self.visit(node.left)
        right = self.visit(node.right)
        if isinstance(node.op, ast.Add):
            return f"(({left}) + ({right}))"
        if isinstance(node.op, ast.Sub):
            return f"(({left}) - ({right}))"
        if isinstance(node.op, ast.Mult):
            return f"(({left}) * ({right}))"
        if isinstance(node.op, ast.Div):
            return f"(({left}) / ({right}))"
        if isinstance(node.op, ast.Pow):
            return f"csl::pow_s(({left}), ({right}))"
        raise UnsupportedStructureError("Unsupported binary operator in structure")

    @staticmethod
    def _integer(node: ast.AST) -> int:
        if isinstance(node, ast.Constant) and isinstance(node.value, int):
            return node.value
        if (
            isinstance(node, ast.UnaryOp)
            and isinstance(node.op, ast.USub)
            and isinstance(node.operand, ast.Constant)
            and isinstance(node.operand.value, int)
        ):
            return -node.operand.value
        raise UnsupportedStructureError("UFO tensor indices must be integer literals")

    def visit_Call(self, node: ast.Call) -> str:
        if not isinstance(node.func, ast.Name):
            raise UnsupportedStructureError("Qualified tensor functions are unsupported")
        name = node.func.id
        if name not in self.allowed_functions:
            raise UnsupportedStructureError(f"Unsupported tensor function {name!r}")
        return self.emit_call(name, node.args)

    def emit_call(self, name: str, args: list[ast.AST]) -> str:
        raise NotImplementedError

    def generic_visit(self, node: ast.AST) -> str:
        raise UnsupportedStructureError(
            f"Unsupported structure syntax: {type(node).__name__}"
        )


class LorentzEmitter(_StructureEmitter):
    allowed_functions = {
        "P",
        "PSlash",
        "Metric",
        "Gamma",
        "Gamma5",
        "ProjM",
        "ProjP",
        "Sigma",
        "Identity",
        "Epsilon",
        "C",
    }

    def emit_call(self, name: str, args: list[ast.AST]) -> str:
        values = [self._integer(arg) for arg in args]
        idx = self._index
        if name == "P":
            if len(values) != 2:
                raise UnsupportedStructureError("P(mu, leg) expects two arguments")
            return f"momenta.at({self.context.leg_position(values[1])})({idx(values[0], 'lorentz')})"
        if name == "PSlash":
            if len(values) != 3:
                raise UnsupportedStructureError("PSlash(leg,a,b) expects three arguments")
            dummy = -100000 - values[0]
            momentum_mu = idx(dummy, "lorentz")
            gamma_mu = idx(dummy, "lorentz")
            p = (
                f"momenta.at({self.context.leg_position(values[0])})"
                f"({momentum_mu})"
            )
            gamma = (
                "mty::dirac4.gamma({"
                f"{gamma_mu}, {idx(values[1], 'dirac')}, "
                f"{idx(values[2], 'dirac')}"
                "})"
            )
            return f"(({p}) * ({gamma}))"
        if name == "Metric":
            if len(values) != 2:
                raise UnsupportedStructureError("Metric expects two arguments")
            return (
                "csl::Minkowski.getMetric()({"
                f"{idx(values[0], 'lorentz')}, {idx(values[1], 'lorentz')}"
                "})"
            )
        if name == "Gamma":
            if len(values) != 3:
                raise UnsupportedStructureError("Gamma expects three arguments")
            return (
                "mty::dirac4.gamma({"
                f"{idx(values[0], 'lorentz')}, {idx(values[1], 'dirac')}, "
                f"{idx(values[2], 'dirac')}"
                "})"
            )
        if name in {"Gamma5", "ProjM", "ProjP", "Identity", "C"}:
            if len(values) != 2:
                raise UnsupportedStructureError(f"{name} expects two arguments")
            projector_m = (
                "mty::dirac4.P_L"
                if self.context.conventions.proj_m_is_left
                else "mty::dirac4.P_R"
            )
            projector_p = (
                "mty::dirac4.P_R"
                if self.context.conventions.proj_m_is_left
                else "mty::dirac4.P_L"
            )
            tensor = {
                "Gamma5": "mty::dirac4.gamma_chir",
                "ProjM": projector_m,
                "ProjP": projector_p,
                "Identity": "mty::dirac4.getDelta()",
                "C": "mty::dirac4.C_matrix",
            }[name]
            return (
                f"{tensor}({{{idx(values[0], 'dirac')}, "
                f"{idx(values[1], 'dirac')}}})"
            )
        if name == "Sigma":
            if len(values) != 4:
                raise UnsupportedStructureError("Sigma expects four arguments")
            return (
                "mty::dirac4.sigma({"
                f"{idx(values[0], 'lorentz')}, {idx(values[1], 'lorentz')}, "
                f"{idx(values[2], 'dirac')}, {idx(values[3], 'dirac')}"
                "})"
            )
        if name == "Epsilon":
            if len(values) != 4:
                raise UnsupportedStructureError("Epsilon expects four arguments")
            joined = ", ".join(idx(value, "lorentz") for value in values)
            return f"csl::Minkowski.getEpsilon()({{{joined}}})"
        raise UnsupportedStructureError(f"Unsupported Lorentz function {name}")


class ColorEmitter(_StructureEmitter):
    allowed_functions = {
        "Identity",
        "T",
        "f",
        "d",
        "Epsilon",
        "EpsilonBar",
    }

    def _color_kind(self, value: int) -> IndexKind:
        if self.context.is_leg_reference(value):
            color = abs(self.context.colors[self.context.leg_position(value)])
            return "color_adjoint" if color == 8 else "color_fundamental"
        return "color_fundamental"

    def emit_call(self, name: str, args: list[ast.AST]) -> str:
        values = [self._integer(arg) for arg in args]
        idx = self.context.index
        if name == "Identity":
            if len(values) != 2:
                raise UnsupportedStructureError("Color Identity expects two arguments")
            a = idx(values[0], self._color_kind(values[0]))
            b = idx(values[1], self._color_kind(values[1]))
            return f"{a}.getSpace()->getDelta()({{{a}, {b}}})"
        if name == "T":
            if len(values) != 3:
                raise UnsupportedStructureError("T expects three arguments")
            adj = idx(values[0], "color_adjoint")
            i = idx(values[1], "color_fundamental")
            j = idx(values[2], "color_fundamental")
            reference = (
                values[1]
                if self.context.is_leg_reference(values[1])
                else values[2]
            )
            if not self.context.is_leg_reference(reference):
                raise UnsupportedStructureError(
                    "T with only dummy fundamental indices is not yet supported"
                )
            return (
                f"getGenerator(\"C\", fields.at({self.context.leg_position(reference)}).getQuantumParent())"
                f"({{{adj}, {i}, {j}}})"
            )
        if name in {"f", "d"}:
            if len(values) != 3:
                raise UnsupportedStructureError(f"{name} expects three arguments")
            indices = ", ".join(idx(value, "color_adjoint") for value in values)
            tensor = "colorGroup->getF()" if name == "f" else "colorGroup->getD(3)"
            return f"{tensor}({{{indices}}})"
        if name in {"Epsilon", "EpsilonBar"}:
            if len(values) != 3:
                raise UnsupportedStructureError(f"{name} expects three arguments")
            indices = [idx(value, "color_fundamental") for value in values]
            expr = f"{indices[0]}.getSpace()->getEpsilon()({{{', '.join(indices)}}})"
            return f"csl::GetComplexConjugate({expr})" if name == "EpsilonBar" else expr
        raise UnsupportedStructureError(f"Unsupported color function {name}")
