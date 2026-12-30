from .ast import *
from . import core
import sympy as sp
from .functions import Domain, FunctionDef, PowerSet
from .sets import Arc, negations


class Unbound(core.MathError):
    pass


def _scalar(x):
    if isinstance(x,(core.KNum,tuple)):
        raise core.MathError("Expected a real scalar.")
    return core.real(x)


def _single(x):
    if isinstance(
        x, (tuple, Arc, Domain, PowerSet, FunctionDef)
    ):
        raise core.MathError("Expected a single number.")

    return x


def operation(node,a,b):
    a,b=_single(a),_single(b)
    is_k=isinstance(a,core.KNum) or isinstance(b,core.KNum)
    if isinstance(node,Combine):
        return core.combine(a,b) if is_k else core.real(a+b)
    if isinstance(node,Multiply):
        return core.multiply(a,b) if is_k else core.real(a*b)
    if isinstance(node,Divide):
        if is_k:return core.divide(a,b)
        if core.sign(b)==0:raise core.MathError("Division by zero.")
        return core.real(a/b)
    if isinstance(node,Power):
        if isinstance(b,core.KNum):
            raise core.MathError("Exponent must be real.")
        if is_k:return core.power(a,b)
        if core.sign(a)==0 and core.sign(b)<=0:
            raise core.MathError("Zero to a nonpositive power is undefined.")
        return core.real(a**b)
    if isinstance(node,Subtract):
        return core.real(_scalar(a)-_scalar(b))
    raise TypeError(type(node))


def _arg(z):
    z = core.as_k(z)
    if z.is_zero:
        raise core.MathError("The origin has no direction.")
    return z.direction


def _defect(a,b,c):
    return core.distance(core.combine(core.combine(a,b),c),core.combine(a,core.combine(b,c)))

# already worked but incase they type it as ast
def sqrt_value(x):
    if isinstance(x, core.KNum):
        return core.roots(x, 2)

    return core.real(sp.sqrt(_scalar(x)))


def cbrt_value(x):
    if isinstance(x, core.KNum):
        return core.roots(x, 3)

    return core.real(sp.real_root(_scalar(x), 3))

FUNCTIONS={
    "c":(1,lambda t:core.c(_scalar(t))),
    "polar":(2,lambda r,t:core.KNum(_scalar(r),_scalar(t))),
    "mag":(1,lambda z:core.as_k(z).radius if isinstance(z,core.KNum) else sp.Abs(_scalar(z))),
    "arg":(1,_arg),
    "dist":(2,core.distance),
    "midpoint":(2,core.midpoint),
    "conj":(1,core.conjugate),
    "roots":(2,core.roots),
    "R":(1,core.projection),
    "I":(1,core.transverse),
    "cosK":(1,lambda t:core.projection(core.c(_scalar(t)))),
    "sinK":(1,lambda t:core.projection(core.divide(core.c(_scalar(t)),core.j))),
    "sqrt":(1,lambda x:core.real(sp.sqrt(_scalar(x)))),
    "sin":(1,lambda x:core.real(sp.sin(_scalar(x)))),
    "cos":(1,lambda x:core.real(sp.cos(_scalar(x)))),
    "exp":(1,lambda x:core.real(sp.exp(_scalar(x)))),
    "log":(1,lambda x:core.real(sp.log(_scalar(x)))),
    "atan": (1,lambda x: core.real(sp.atan(_scalar(x)))),
    "atan2":(2,lambda y,x:core.real(sp.atan2(_scalar(y),_scalar(x)))),
    "Abs":(1,lambda x:core.real(sp.Abs(_scalar(x)))),
    "floor":(1,lambda x:core.real(sp.floor(_scalar(x)))),
    "Mod":(2,lambda x,y:core.real(sp.Mod(_scalar(x),_scalar(y)))),
    "defect":(3,_defect),
    "get_axial_tuple": (1, core.get_axial_tuple),
    "reflect": (2, core.reflect),
    "get_real_line": (1, core.get_real_line),
    "sqrt": (1, sqrt_value),
    "cbrt": (1, cbrt_value),
    "negations": (1, lambda x: negations(Domain.K.check(x))),
}


def evaluate(expr, env=None, _active=frozenset()):
    env={} if env is None else env
    if isinstance(expr,Literal):
        return expr.value
    if isinstance(expr, Name):
        if expr.name in env:
            val = env[expr.name]

            if isinstance(val, Expr):
                if expr.name in _active:
                    raise core.MathError(
                        f"Cyclic definition: {expr.name}"
                    )
                return evaluate(
                    val, env, _active | {expr.name}
                )
            return val

        if expr.name in core.CONSTANTS:
            return core.CONSTANTS[expr.name]

        raise Unbound(f"Unbound symbol: {expr.name}")
    if isinstance(expr,BINARY):
        return operation(expr,evaluate(expr.left,env,_active),evaluate(expr.right,env,_active))
    if isinstance(expr, Negate):
        value = evaluate(expr.operand, env, _active)
        if isinstance(value, core.KNum):
            return core.negate(value)
        return core.real(-_scalar(value))
    if isinstance(expr, Call):
        if expr.name in ("domain", "codomain"):
            if len(expr.args) != 1:
                raise core.MathError(
                    f"{expr.name} expects one function."
                )
            f = evaluate(expr.args[0], env, _active)
            if not isinstance(f, FunctionDef):
                raise core.MathError(
                    "Expected a user-defined function."
                )
            return (
                f.domain if expr.name == "domain"
                else f.codomain
            )
        f = env.get(expr.name)
        if isinstance(f, FunctionDef):
            if len(expr.args) != 1:
                raise core.MathError(
                    f"{expr.name} expects one argument."
                )
            key = ("function", expr.name)
            if key in _active:
                raise core.MathError(
                    f"Recursive call: {expr.name}"
                )
            value = f.domain.check(
                evaluate(expr.args[0], env, _active)
            )
            local = {**env, f.parameter: value}
            result = evaluate(
                f.body, local, _active | {key}
            )
            return f.codomain.check(result)

        if expr.name not in FUNCTIONS:
            raise core.MathError(
                f"Unknown function: {expr.name}"
            )
        arity, func = FUNCTIONS[expr.name]

        if len(expr.args) != arity:
            raise core.MathError(
                f"{expr.name} expects {arity} arguments."
            )

        return func(*(
            _single(evaluate(arg, env, _active))
            for arg in expr.args
        ))
    raise TypeError(type(expr))


def format_value(v, mode="exact", digits=8):
    if isinstance(v, (Arc, Domain, PowerSet, FunctionDef)):
        return str(v)
    if isinstance(v, tuple):
        return "{" + ", ".join(
            format_value(x, mode, digits) for x in v
        ) + "}"

    exact = str(v)

    if mode == "exact":
        return exact

    if mode == "auto" and len(exact) <= 60:
        return exact

    def decimal(x):
        if x.is_Integer:
            return str(x)

        s = str(sp.N(x, digits))

        if "." in s and "e" not in s.lower():
            s = s.rstrip("0").rstrip(".")

        return s

    if isinstance(v, core.KNum):
        if v.is_zero:
            return "0"

        radius = decimal(v.radius)
        unit = core.RAY_NAMES.get(v.direction)

        if unit is not None:
            result = unit if v.radius == 1 else radius + unit
        else:
            unit = f"c({decimal(v.direction)})"
            result = unit if v.radius == 1 else f"{radius}*{unit}"

    else:
        result = decimal(v)

    return f"≈ {result}" if result != exact else result
