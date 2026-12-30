from .core import (KNum, ZERO, e, q, p, j, eta, mu, c, combine, multiply, divide,
                   power, roots, conjugate, distance, projection, transverse,
                   midpoint, common_half_plane, equal_k, MathError, Undecided)
from .parser import parse, ParseError
from .evaluate import evaluate

__version__ = "0.1.0"
