from dataclasses import dataclass
from enum import Enum
import sympy as sp

from .ast import Expr, pretty
from .sets import Arc
from . import core

class Domain(Enum):
    R = "R"
    P = "P"
    K = "K"
    K_STAR = "K*"

    def __str__(self):
        return self.value

    def check(self, value):
        if isinstance(
            value, (tuple, Arc, Domain, PowerSet, FunctionDef)
        ):
            raise core.MathError(
                f"Expected a number in {self}."
            )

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
class PowerSet:
    base: Domain

    def __str__(self):
        return f"Set({self.base})"

    def check(self, value):
        if isinstance(value, tuple):
            return tuple(
                self.base.check(x) for x in value
            )

        if isinstance(value, Arc):
            if self.base is Domain.K:
                return value
            if self.base is Domain.K_STAR and not value.is_zero:
                return value

        raise core.MathError(f"Arc is not a subset in {self.base}")


def parse_domain(source):
    if source.startswith("Set(") and source.endswith(")"):
        return PowerSet(Domain(source[4:-1]))

    return Domain(source)

@dataclass(frozen=True)
class FunctionDef:
    parameter: str
    domain: Domain | PowerSet
    codomain: Domain | PowerSet
    body: Expr

    def __str__(self):
        return (
            f"({self.parameter}: {self.domain}) -> "
            f"{self.codomain} = {pretty(self.body)}"
        )