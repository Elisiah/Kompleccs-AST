from dataclasses import dataclass
import sympy as sp
from .core import KNum


class Expr:
    pass


@dataclass(frozen=True)
class Literal(Expr):
    value: sp.Expr | KNum


@dataclass(frozen=True)
class Name(Expr):
    name: str


@dataclass(frozen=True)
class Combine(Expr):
    left: Expr
    right: Expr


@dataclass(frozen=True)
class Multiply(Expr):
    left: Expr
    right: Expr


@dataclass(frozen=True)
class Divide(Expr):
    left: Expr
    right: Expr


@dataclass(frozen=True)
class Power(Expr):
    left: Expr
    right: Expr


@dataclass(frozen=True)
class Subtract(Expr):
    """Ordinary real scalar subtraction"""
    left: Expr
    right: Expr


@dataclass(frozen=True)
class Negate(Expr):
    operand: Expr


@dataclass(frozen=True)
class Call(Expr):
    name: str
    args: tuple[Expr, ...]


BINARY = (Combine,Multiply,Divide,Power,Subtract)
SYMBOLS = {Combine:"⊕",Multiply:"*",Divide:"/",Power:"^",Subtract:"-"}


def pretty(expr):
    if isinstance(expr,Literal):
        if isinstance(expr.value,KNum):
            z=expr.value
            return "zero" if z.is_zero else f"polar({z.radius}, {z.direction})"
        return str(expr.value)
    if isinstance(expr,Name):
        return expr.name
    if isinstance(expr,BINARY):
        return f"({pretty(expr.left)} {SYMBOLS[type(expr)]} {pretty(expr.right)})"
    if isinstance(expr,Negate):
        return f"(-{pretty(expr.operand)})"
    if isinstance(expr,Call):
        return f"{expr.name}({', '.join(map(pretty,expr.args))})"
    raise TypeError(f"Unknown node: {type(expr)}")
