import argparse
import re
import sys

import sympy as sp
from . import core
from .parser import parse_with_info, ParseError
from .ast import pretty
from .core import CONSTANTS, KNum, MathError
from .evaluate import evaluate, format_value, Unbound, FUNCTIONS
from .functions import Domain, FunctionDef, PowerSet, parse_domain
from .sets import Arc

HELP = """Expressions: e + q + p, (e + q) + p, 2e ⊕ 2c(1/3), eta^3
Functions: c, polar, roots, mag, arg, dist, midpoint, conj, R, I,
           cosK, sinK, defect, sqrt, sin, cos, exp, log

Commands:
  let name = expression           save expression
  :ast expression                 show syntax tree
  :info expression                inspect a value
  :approx expression              decimal approximation
  :display                        show display mode
  :display auto|exact|decimal     set display mode
  :list                           list bindings
  :clear                          clear bindings
  :help                           help
  :quit                           exit

Combination is right-associated. Angles are in units of pi."""

def describe(value):
    z = core.as_k(value)

    if z.is_zero:
        return "\n".join([
            "Value:                0",
            "Magnitude:            0",
            "Angle:                undefined",
            "Canonical negative:   0",
            "Triaxial:             undefined",
            "Real line:            undefined",
            "On P:                 True",
            "On J:                 True",
            "Multiplicative order: undefined",
        ])

    r, t = z.radius, z.direction

    def membership(result):
        return "Unknown" if result is None else str(result)

    def fmt_tuple(values):
        return "{" + ", ".join(map(str, values)) + "}"

    if core.sign(r - 1) != 0:
        order = "Infinite"
    elif isinstance(t, sp.Rational):
        order = str((t / 3).q)
    elif t.is_rational is False:
        order = "Infinite"
    else:
        order = "Unknown"

    polar = (
        f"c({t})" if r == 1
        else f"({r})*c({t})"
    )

    properties = {
        "Value": str(z),
        "Polar": polar,
        "Magnitude": str(r),
        "Angle": f"{t}π",
        "Degrees": f"{sp.simplify(180*t)}°",
        "Canonical negative": str(core.negate(z)),
        "Triaxial": fmt_tuple(core.get_axial_tuple(z)),
        "Real line": fmt_tuple(core.get_real_line(z)),
        "On P": membership(t.is_integer),
        "On J": membership(
            (t - sp.Rational(1, 2)).is_integer
        ),
        "Multiplicative order": order,
    }

    return "\n".join(
        f"{name + ':':22} {result}"
        for name, result in properties.items()
    )
class Session:
    def __init__(self):
        self.env = {}
        self.display_mode = "auto"
        self.display_digits = 8

    def execute(self, line):
        line = line.strip()

        if not line:
            return ""

        if line in (":quit", ":q", "exit"):
            raise EOFError

        if line in (":help", ":h"):
            return HELP

        if line == ":clear":
            self.env.clear()
            return "Cleared."

        if line == ":list":
            return "\n".join(
                f"{k}{v}" if isinstance(v, FunctionDef)
                else f"{k} = {pretty(v)}"
                for k, v in self.env.items()
            ) or "(empty)"

        if line.startswith("let "):
            fn = re.fullmatch(
                r"let\s+([^\W\d]\w*)\s*"
                r"\(\s*([^\W\d]\w*)\s*:\s*"
                r"(Set\(\w+\*?\)|\w+\*?)\s*\)"
                r"\s*->\s*(Set\(\w+\*?\)|\w+\*?)\s*=\s*(.+)",
                line
            )

            if fn:
                name, parameter, domain, codomain, source = fn.groups()

                if (
                    name in CONSTANTS
                    or name in FUNCTIONS
                    or name in ("domain", "codomain")
                ):
                    raise MathError("Cannot overwrite a built-in name.")

                if parameter in CONSTANTS or parameter == name:
                    raise MathError("Invalid parameter name.")

                try:
                    domain = parse_domain(domain)
                    codomain = parse_domain(codomain)
                except ValueError:
                    raise MathError(
                        "Expected R, P, K, K* or Set(...)."
                    ) from None

                parsed = parse_with_info(source)

                f = FunctionDef(
                    parameter,
                    domain,
                    codomain,
                    parsed.expr
                )

                self.env[name] = f

                return self._with_association(
                    parsed, source, f"{name}{f}"
                )

            m = re.fullmatch(
                r"let\s+([^\W\d]\w*)\s*=\s*(.+)", line
            )

            if not m:
                raise ParseError(
                    "Expected a variable or function declaration."
                )

            name, source = m.groups()

            if name in CONSTANTS:
                raise MathError("Cannot overwrite a built-in constant.")

            parsed = parse_with_info(source)
            self.env[name] = parsed.expr

            return self._with_association(
                parsed, source, f"{name} = {pretty(parsed.expr)}"
            )

        if line == ":display":
            return f"Display mode: {self.display_mode}"

        if line.startswith(":display "):
            mode = line.split(maxsplit=1)[1]

            if mode not in ("auto", "exact", "decimal"):
                raise MathError("Expected auto, exact or decimal.")

            self.display_mode = mode
            return f"Display mode: {mode}"

        if line.startswith(":"):
            cmd, _, arg = line.partition(" ")

            if cmd not in (":ast", ":approx", ":info"):
                raise MathError(f"Unknown command: {cmd}")

            if not arg.strip():
                raise MathError(f"Usage: {cmd} expression")

            parsed = parse_with_info(arg)
            expr = parsed.expr

            if cmd == ":ast":
                output = repr(expr)

            elif cmd == ":info":
                output = describe(evaluate(expr, self.env))

            elif cmd == ":approx":
                v = evaluate(expr, self.env)

                def approx(x):
                    if isinstance(x, (Arc, Domain, PowerSet, FunctionDef)):
                        return str(x)

                    if isinstance(x, KNum):
                        r, t = x.approx()
                        return f"radius={r}, t={t}"

                    return str(x.evalf(12))

                output = (
                    "\n".join(map(approx, v))
                    if isinstance(v, tuple)
                    else approx(v)
                )

            return self._with_association(parsed, arg, output)

        parsed = parse_with_info(line)
        expr = parsed.expr

        try:
            output = format_value(
                evaluate(expr, self.env),
                self.display_mode,
                self.display_digits
            )

        except Unbound:
            output = (
                pretty(expr)
                + "\n  (unbound values remain)"
            )

        return self._with_association(parsed, line, output)

    @staticmethod
    def _with_association(result, source, output):
        if not result.assumed_association:
            return output

        grouping = pretty(result.expr)

        if "⊕" not in source:
            grouping = grouping.replace(" ⊕ ", "+")

        return f"assuming {grouping}\n{output}"

def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Kompleccs experimental mathematics REPL"
    )

    ap.add_argument(
        "-c", "--command",
        action="append",
        help="Execute one command; repeat to share a session."
    )

    args = ap.parse_args(argv)
    session = Session()

    def run(line):
        try:
            out = session.execute(line)
            if out:
                print(out)
            return True
        except (ValueError, ArithmeticError) as exc:
            print(f"Error: {exc}", file=sys.stderr)
            return False

    if args.command is not None:
        ok = True
        try:
            for line in args.command:
                ok = run(line) and ok
        except EOFError:
            pass
        return 0 if ok else 1

    print("Kompleccs 0.1 :help for commands")
    prompt = input

    if sys.stdin.isatty():
        try:
            from prompt_toolkit import PromptSession
            prompt = PromptSession().prompt
        except ImportError:
            pass

    while True:
        try:
            run(prompt("K> "))
        except EOFError:
            break
        except KeyboardInterrupt:
            print()

    return 0


if __name__ == "__main__":
    raise SystemExit(main())