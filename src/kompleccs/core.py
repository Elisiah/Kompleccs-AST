from dataclasses import dataclass
from fractions import Fraction
import sympy as sp


class MathError(ValueError):
    """An operation is undefined"""


class Undecided(MathError):
    """Cannot determine a required comparison"""


def real(value):
    if isinstance(value, Fraction):
        value = sp.Rational(value.numerator, value.denominator)
    if isinstance(value, float):
        value = sp.Rational(str(value))
    if not isinstance(value, (int, sp.Expr)):
        raise MathError("Use a Python integer or a SymPy real expression")
    value = sp.sympify(value)
    if value.is_real is not True or value.is_finite is not True:
        raise MathError("Expected a finite real scalar.")
    return sp.simplify(value)


def sign(value):
    value = sp.simplify(value)
    if value.is_zero is True:
        return 0
    if value.is_positive is True:
        return 1
    if value.is_negative is True:
        return -1
    raise Undecided(f"Cannot determine sign of {value}.")


def angle_mod(t):
    return sp.simplify(sp.Mod(t, 3))


@dataclass(frozen=True)
class KNum:
    radius: sp.Expr
    direction: sp.Expr = sp.S.Zero

    def __post_init__(self):
        r, t = real(self.radius), real(self.direction)
        s = sign(r)
        if s < 0:
            raise MathError("Canonical negative not yet implemented")
        object.__setattr__(self, "radius", r)
        object.__setattr__(self, "direction", sp.S.Zero if s == 0 else angle_mod(t))

    @property
    def is_zero(self):
        return self.radius.is_zero is True

    def __str__(self):
        if self.is_zero:
            return "0"

        unit = RAY_NAMES.get(self.direction)

        if unit is not None:
            if self.radius == 1:
                return unit

            if self.radius.is_Integer:
                return f"{self.radius}{unit}"

            return f"({self.radius}){unit}"

        if self.radius == 1:
            return f"c({self.direction})"

        radius = (
            f"({self.radius})"
            if self.radius.is_Add
            else str(self.radius)
        )

        return f"{radius}*c({self.direction})"

    def approx(self, digits=12):
        return (sp.N(self.radius, digits), None if self.is_zero else sp.N(self.direction, digits))


RAY_NAMES = {sp.Rational(0): "e", sp.Rational(1, 2): "j",
             sp.Rational(1): "q", sp.Rational(3, 2): "jq",
             sp.Rational(2): "p", sp.Rational(5, 2): "jp",
             sp.Rational(1, 3): "eta", sp.Rational(2, 3): "mu"}


def c(t):
    return KNum(1, t)


ZERO, e, q, p, j = KNum(0), c(0), c(1), c(2), c(sp.Rational(1, 2))
eta, mu = c(sp.Rational(1, 3)), c(sp.Rational(2, 3))
jq, jp = c(sp.Rational(3, 2)), c(sp.Rational(5, 2))
CONSTANTS = {"e": e, "q": q, "p": p, "j": j, "jq": c(sp.Rational(3, 2)),
             "jp": c(sp.Rational(5, 2)), "eta": eta, "mu": mu, "η": eta, "μ": mu,
             "zero": ZERO, "pi": sp.pi}


def as_k(x):
    if isinstance(x, KNum):
        return x
    x = real(x)
    if sign(x) < 0:
        return KNum(-x, jq.direction)

    return KNum(x, 0)


def delta(a, b):
    """Signed shortest angular displacement a -> b, in units of pi."""
    if a.is_zero or b.is_zero:
        raise MathError("The origin has no direction.")
    return sp.simplify(angle_mod(b.direction - a.direction + sp.Rational(3, 2)) - sp.Rational(3, 2))


def combine(a, b):
    a, b = as_k(a), as_k(b)
    if a.is_zero:
        return b
    if b.is_zero:
        return a
    d = delta(a, b)
    if sign(1 - sp.Abs(d)) > 0:
        x = sp.simplify(a.radius + b.radius * sp.cos(sp.pi * d))
        y = sp.simplify(b.radius * sp.sin(sp.pi * d))
        r = sp.simplify(sp.sqrt(x*x + y*y))
        if sign(r) == 0:
            return ZERO
        return KNum(r, a.direction + sp.atan2(y, x) / sp.pi)
    diff = sp.simplify(a.radius - b.radius)
    s = sign(diff)
    return KNum(diff, a.direction) if s > 0 else (KNum(-diff, b.direction) if s < 0 else ZERO)


def multiply(a, b):
    a, b = as_k(a), as_k(b)
    return KNum(a.radius*b.radius, a.direction+b.direction)


def divide(a, b):
    a, b = as_k(a), as_k(b)
    if b.is_zero:
        raise MathError("Division by zero.")
    return KNum(a.radius/b.radius, a.direction-b.direction)


def power(a, n):
    a, n = as_k(a), real(n)
    if n.is_integer is not True:
        raise MathError("Noninteger powers should use roots(z, n).")
    if a.is_zero:
        if sign(n) <= 0:
            raise MathError("Zero to a nonpositive power is undefined.")
        return ZERO
    return KNum(a.radius**n, n*a.direction)


def roots(a, n):
    a, n = as_k(a), real(n)
    if n.is_integer is not True or sign(n) <= 0:
        raise MathError("Root count must be a positive integer.")
    if n > 10000:
        raise MathError("Root count exceeds the computation limit of 10000.")
    if a.is_zero:
        return (ZERO,)
    return tuple(KNum(a.radius**(1/n), (a.direction+3*k)/n) for k in range(int(n)))


def conjugate(z):
    return reflect(e, z)


def distance(a, b):
    a, b = as_k(a), as_k(b)
    if a.is_zero:
        return b.radius
    if b.is_zero:
        return a.radius
    d = sp.Abs(delta(a,b))
    if sign(1-d) <= 0:
        return sp.simplify(a.radius+b.radius)
    return sp.simplify(sp.sqrt(a.radius**2+b.radius**2-2*a.radius*b.radius*sp.cos(sp.pi*d)))


def midpoint(a, b):
    z = combine(a,b)
    return KNum(z.radius/2,z.direction)


def negate(a):
    return multiply(jq, a)


def reflect(a, z):
    a, z = as_k(a), as_k(z)
    if a.is_zero:
        raise MathError("Reflection axis must have a direction.")

    return KNum(
        z.radius,
        2 * a.direction - z.direction
    )

def projection(a):
    a = as_k(a)
    if a.is_zero:
        return ZERO
    k = sp.floor(a.direction+sp.Rational(1,2))
    return KNum(a.radius*sp.cos(sp.pi*(a.direction-k)), k)


def transverse(a):
    return multiply(j,projection(divide(a,j)))


def common_half_plane(*points):
    points = [as_k(a) for a in points]
    active = [a.direction for a in points if not a.is_zero]
    if len(active) < 2:
        return True
    unknown = False
    for start in active:
        try:
            if all(sign(1-angle_mod(t-start)) >= 0 for t in active):
                return True
        except Undecided:
            unknown = True
    if unknown:
        raise Undecided("Could not determine common half-plane membership.")
    return False


def equal_k(a,b):
    a,b=as_k(a),as_k(b)
    return sign(a.radius-b.radius)==0 and (a.is_zero or sign(sp.Abs(delta(a,b)))==0)

def get_axial_tuple(value):
    if isinstance(value, KNum):
        if value.is_zero:
            raise MathError("Zero has no unique axial.")

        t = value.direction
        return tuple(c(t + k) for k in range(3))

    t = real(value)
    return tuple(angle_mod(t + k) for k in range(3))

def get_real_line(a):
    a = as_k(a)
    if a.is_zero:
        raise MathError("Zero has no unique real line.")
    unit = c(a.direction)
    
    return unit, negate(unit)
