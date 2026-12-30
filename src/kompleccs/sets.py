# file for implementing power sets on subtractions etc.

from dataclasses import dataclass
import sympy as sp
from . import core

@dataclass(frozen=True)
class Arc:
    midpoint: core.KNum
    half_width: sp.Expr = sp.Rational(1/2)

    @property
    def endpoints(self):
        r = self.midpoint.radius
        t = self.midpoint.direction

        return(
            core.KNum(r, t - self.half_width),
            core.KNum(r, t + self.half_width)
        )

    def __str__(self):
        a,b = self.endpoints
        return f"Arc: ({a}, {self.midpoint}, {b})"


# from -x = xjq
def negations(z):
    z = core.as_k(z)
    if z.is_zero:
        return(core.ZERO,)
    return Arc(core.multiply(z, core.CONSTANTS["jq"]))