from dataclasses import dataclass
from enum import Enum
import sympy as sp

from .ast import Expr, pretty
from . import core

class Domain(Enum):
    R = "R"
    P = "P"
    K = "K"
    K_STAR = "K*"

    def __str__(self):
        return self.value

    def check(self, value):
        if isinstance(value, (tuple, Domain, FunctionDef)):
            raise core.MathError("Expected a number")

        if self is Domain.R:
            if isinstance(value, core.KNum):
                raise core.MathError("Expected value in R")
            return core.real(value)

        if not isinstance(value, core.KNum):
            r = core.real(value)

            if core.sign(r) < 0:
                value = core.KNum(-r, sp.Rational(3,2))
            else:
                value = core.KNum(r)

        if self is Domain.P and not value.is_zero:
            if core.sign(sp.Mod(value.direction, 1)) != 0:
                raise core.MathError("Value not in P")

        if self is Domain.K_STAR and value.is_zero:
            raise core.MathError("0 is not in K*")

        return value

@dataclass(frozen=True)
class FunctionDef:
    parameter: str
    domain: Domain
    codomain: Domain
    body: Expr

    def __str__(self):
        return (
            f"({self.parameter}: {self.domain}) -> "
            f"{self.codomain} = {pretty(self.body)}"
        )