from __future__ import annotations

import ast
import math
from dataclasses import dataclass
from typing import Mapping

from .errors import UnsupportedStructureError


@dataclass(frozen=True, slots=True)
class TranslatedExpression:
    cpp: str
    dependencies: frozenset[str]


class CppExpressionTranslator(ast.NodeVisitor):
    """Translate the scalar expression subset used by UFO parameters."""

    _functions = {
        "sqrt": "csl::sqrt_s",
        "sin": "csl::sin_s",
        "cos": "csl::cos_s",
        "tan": "csl::tan_s",
        "asin": "csl::asin_s",
        "acos": "csl::acos_s",
        "atan": "csl::atan_s",
        "sinh": "csl::sinh_s",
        "cosh": "csl::cosh_s",
        "tanh": "csl::tanh_s",
        "exp": "csl::exp_s",
        "log": "csl::log_s",
        "complexconjugate": "csl::GetComplexConjugate",
        "conj": "csl::GetComplexConjugate",
        "re": "csl::GetRealPart",
        "im": "csl::GetImaginaryPart",
        "abs": "csl::abs_s",
    }

    def __init__(self, symbols: Mapping[str, str]) -> None:
        self.symbols = symbols
        self.dependencies: set[str] = set()

    def translate(self, value: object) -> TranslatedExpression:
        if isinstance(value, bool):
            return TranslatedExpression("CSL_1" if value else "CSL_0", frozenset())
        if isinstance(value, int):
            return TranslatedExpression(self._number(value), frozenset())
        if isinstance(value, float):
            return TranslatedExpression(self._number(value), frozenset())
        if isinstance(value, dict) and "__complex__" in value:
            real, imag = value["__complex__"]
            cpp = (
                f"csl::complex_s({self._number(real)}, "
                f"{self._number(imag)})"
            )
            return TranslatedExpression(cpp, frozenset())
        text = str(value).strip().replace("^", "**")
        try:
            node = ast.parse(text, mode="eval").body
        except SyntaxError as exc:
            raise UnsupportedStructureError(
                f"Unsupported UFO scalar expression {value!r}: {exc}"
            ) from exc
        cpp = self.visit(node)
        return TranslatedExpression(cpp, frozenset(self.dependencies))

    @staticmethod
    def _number(value: int | float) -> str:
        if isinstance(value, int):
            if value == 0:
                return "CSL_0"
            if value == 1:
                return "CSL_1"
            if value == 2:
                return "CSL_2"
            return f"csl::int_s({value})"
        if not math.isfinite(value):
            raise UnsupportedStructureError(f"Non-finite UFO value: {value}")
        return f"csl::float_s({value:.17g}L)"

    def visit_Constant(self, node: ast.Constant) -> str:
        if isinstance(node.value, (int, float)):
            return self._number(node.value)
        if isinstance(node.value, complex):
            return (
                f"({self._number(node.value.real)} + CSL_I * "
                f"{self._number(node.value.imag)})"
            )
        raise UnsupportedStructureError(
            f"Unsupported scalar literal in UFO expression: {node.value!r}"
        )

    def visit_Name(self, node: ast.Name) -> str:
        if node.id in {"I", "j"}:
            return "CSL_I"
        if node.id in {"pi", "Pi"}:
            return "csl::constant_s(\"pi\", csl::float_s(3.14159265358979323846L))"
        if node.id not in self.symbols:
            raise UnsupportedStructureError(
                f"Unknown symbol {node.id!r} in UFO scalar expression"
            )
        self.dependencies.add(node.id)
        return self.symbols[node.id]

    def visit_Attribute(self, node: ast.Attribute) -> str:
        dotted = self._dotted_name(node)
        if dotted in {"cmath.pi", "math.pi"}:
            return "csl::constant_s(\"pi\", csl::float_s(3.14159265358979323846L))"
        raise UnsupportedStructureError(f"Unsupported scalar attribute {dotted!r}")

    def visit_UnaryOp(self, node: ast.UnaryOp) -> str:
        operand = self.visit(node.operand)
        if isinstance(node.op, ast.USub):
            return f"(-({operand}))"
        if isinstance(node.op, ast.UAdd):
            return f"(+({operand}))"
        raise UnsupportedStructureError("Unsupported unary operator")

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
        raise UnsupportedStructureError("Unsupported binary operator")

    def visit_Call(self, node: ast.Call) -> str:
        name = self._dotted_name(node.func)
        short = name.rsplit(".", 1)[-1]
        args = [self.visit(item) for item in node.args]
        if short == "complex":
            if len(args) != 2:
                raise UnsupportedStructureError("complex() expects two arguments")
            return f"(({args[0]}) + CSL_I * ({args[1]}))"
        if short == "sec":
            return f"csl::pow_s(csl::cos_s({args[0]}), -1)"
        if short == "csc":
            return f"csl::pow_s(csl::sin_s({args[0]}), -1)"
        if short == "cot":
            return f"csl::pow_s(csl::tan_s({args[0]}), -1)"
        if short in self._functions:
            if len(args) != 1:
                raise UnsupportedStructureError(f"{short}() expects one argument")
            return f"{self._functions[short]}({args[0]})"
        raise UnsupportedStructureError(f"Unsupported UFO scalar function {name!r}")

    @staticmethod
    def _dotted_name(node: ast.AST) -> str:
        if isinstance(node, ast.Name):
            return node.id
        if isinstance(node, ast.Attribute):
            return f"{CppExpressionTranslator._dotted_name(node.value)}.{node.attr}"
        raise UnsupportedStructureError("Expected a function or attribute name")

    def generic_visit(self, node: ast.AST) -> str:
        raise UnsupportedStructureError(
            f"Unsupported UFO scalar syntax: {type(node).__name__}"
        )
