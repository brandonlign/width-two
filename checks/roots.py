"""Rational certificate for the two-root construction. Python 3.9+."""

from fractions import Fraction as F
from functools import cache
from math import comb

LEFT, RIGHT = F(5024, 10000), F(5025, 10000)
# Rectangle inclusion-exclusion for L = (200^71,100^129), U = (1).
CORNERS = [(200, 71, 1), (100, 200, 1), (100, 71, -1), (1, 1, 1)]


def require(condition, name):
    if not condition:
        raise ArithmeticError(name)


@cache
def rect(a, b, x, y):
    return (a + b - 1) * comb(a + b - 2, a - 1) * x ** (a - 1) * y ** (b - 1)


def sign(x):
    return sum(c * rect(a, b, x, 1 - x) for a, b, c in CORNERS)


def harmonic(n):
    return sum(F(1, j) for j in range(1, n + 1))


def upper_slope():
    # Bound K(x) in Section 4.4 term by term. Each rectangle value is
    # nondecreasing in x and y when treated as independent arguments.
    def extremum(a, b, c):
        x, y = (RIGHT, 1 - LEFT) if c > 0 else (LEFT, 1 - RIGHT)
        return c * rect(a, b, x, y)

    out = 0
    for a, b, c in CORNERS:
        out += harmonic(a + b - 1) * extremum(a, b, -c)
        out += sum(extremum(a - i, b, c) / i for i in range(1, a))
        out += sum(extremum(a, b - i, c) / i for i in range(1, b))
    return out


def check():
    require(sign(LEFT) > F(4, 1000), "left endpoint")
    require(sign(RIGHT) < -F(8, 10000), "right endpoint")
    require(upper_slope() < -5, "derivative on interval")
    require(1 / (LEFT * (1 - RIGHT)) < F(41, 10), "unrestricted term")
    # exp(1/10) <= 10/9 by comparison with the geometric series.
    require(F(41, 10) * F(10, 9) < 5, "negative value at 1/(10H)")
    print("two-root construction: S(0.5024)>0.004, S(0.5025)<-0.0008, K<-5 on interval")


if __name__ == "__main__":
    check()
