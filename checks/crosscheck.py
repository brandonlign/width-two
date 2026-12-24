"""Independent cross-check of the main finite claims.

Python 3.9+, standard library, exact rational arithmetic. This script shares
no code with threshold.py or roots.py. It computes the order polynomial
directly from the increasing-matching numbers of the incomparability board:
for chains A_1<...<A_m and B_1<...<B_k, row i of the board is the set of
columns x with l_i < x <= u_i, where l_i counts the A below B_i and u_i
counts the A not above B_i. If h_j counts increasing matchings of size j,
then Omega(t) = sum_j h_j binom(t+N-1-j, N) with N = m+k.
"""

from fractions import Fraction
from functools import cache
from math import comb, factorial


def require(condition, context):
    if not condition:
        raise ArithmeticError(context)


def h_vector(m, l, u):
    # dp[j][x] counts j-matchings in the rows processed so far using columns 1 to x.
    top = min(m, len(l))
    dp = [[0] * (m + 1) for _ in range(top + 1)]
    dp[0] = [1] * (m + 1)
    for lo, hi in zip(l, u):
        new = [row[:] for row in dp]
        for j in range(1, top + 1):
            run = 0
            for x in range(m + 1):
                if lo < x <= hi:
                    run += dp[j - 1][x - 1]
                new[j][x] += run
        dp = new
    return [dp[j][m] for j in range(top + 1)]


def linear(m, l, u):
    N = m + len(l)
    h = h_vector(m, l, u)
    return sum(Fraction((-1) ** j * hj, comb(N - 1, j)) for j, hj in enumerate(h)) / N


@cache
def binom_poly(N, a):
    p = [Fraction(1)]
    for s in range(N):
        q = [Fraction(0)] * (len(p) + 1)
        for i, v in enumerate(p):
            q[i] += v * (a - s)
            q[i + 1] += v
        p = q
    return tuple(v / factorial(N) for v in p)


def omega(m, l, u):
    N = m + len(l)
    out = [Fraction(0)] * (N + 1)
    for j, hj in enumerate(h_vector(m, l, u)):
        for i, v in enumerate(binom_poly(N, N - 1 - j)):
            out[i] += hj * v
    return out


def shift(p):
    out = [Fraction(0)] * len(p)
    for i, v in enumerate(p):
        for a in range(i + 1):
            out[a] += v * comb(i, a)
    return out


def partitions(n, largest=None):
    largest = n if largest is None else largest
    if n == 0:
        yield ()
        return
    for x in range(min(n, largest), 0, -1):
        for tail in partitions(n - x, x):
            yield (x,) + tail


def board(m, k, L, U):
    """L[q-1]=a means A_1..A_a < B_{k-q+1}; U[q-1]=a means B_q < A_{m-a+1}..A_m."""
    if len(L) > k or len(U) > k or any(a > m for a in L + U):
        return None
    l, u = [0] * k, [m] * k
    for q, a in enumerate(L, 1):
        l[k - q] = max(l[k - q], a)
    for q, a in enumerate(U, 1):
        u[q - 1] = min(u[q - 1], m - a)
    for i in range(1, k):
        l[i] = max(l[i], l[i - 1])
    for i in range(k - 2, -1, -1):
        u[i] = min(u[i], u[i + 1])
    if any(a > b for a, b in zip(l, u)) or l == u:
        return None
    return l, u


def transpose(shape):
    return tuple(
        sum(a >= j for a in shape) for j in range(1, (shape[0] if shape else 0) + 1)
    )


HOOKS = {(5, 1, 1, 1), (6, 1, 1)}
HOOKS |= {transpose(h) for h in HOOKS}


def threshold(max_pairs=8, max_len=20):
    for s in range(1, max_pairs + 1):
        checked = 0
        for r in range(s + 1):
            for L in partitions(r):
                for U in partitions(s - r):
                    exception = (L in HOOKS and not U) or (U in HOOKS and not L)
                    if exception:
                        continue
                    for m in range(1, max_len + 1):
                        for k in range(1, max_len + 1):
                            b = board(m, k, L, U)
                            if b is None:
                                continue
                            checked += 1
                            if linear(m, *b) <= 0:
                                raise ArithmeticError((s, L, U, m, k))
        print(
            f"{s} cross-chain pairs: {checked} nonexceptional boards with chains up to {max_len}, "
            "all linear coefficients positive"
        )


def hooks():
    for L, length in [((5, 1, 1, 1), 54), ((6, 1, 1), 139)]:
        before = linear(length - 1, *board(length - 1, length - 1, L, ()))
        at = linear(length, *board(length, length, L, ()))
        require(before > 0 > at, ("hook", L, length))
        print(f"hook {L}: positive at length {length - 1}, {at} at length {length}")


def family_of_Q(max_z=12):
    count = 0
    for z in range(max_z + 1):
        for r in range(3):
            m, k = 22 + z, 21 + 2 * z + r
            p = omega(m, *board(m, k, (13, 13, 13, 13, 1), ()))
            require(p[1] < 0 and all(v > 0 for v in shift(p)), ("family", m, k))
            count += 1
    p = omega(22, *board(22, 21, (13, 13, 13, 13, 1), ()))
    require(p[1] == Fraction(-2098, 3179576907), "Q")
    print(
        f"Q: linear coefficient {p[1]}; sizes 43..{43 + 3 * max_z + 2}: "
        f"negative linear coefficient and positive Ehrhart polynomial in all {count} cases"
    )


def single_comparison(max_len=12):
    count = 0
    for m in range(1, max_len + 1):
        for k in range(1, max_len + 1):
            for p in range(1, m + 1):
                for q in range(1, k + 1):
                    b = board(m, k, (p,) * q, ())
                    if b is None:
                        continue
                    formula = Fraction(
                        comb(m - 1, p - 1) * comb(k - 1, q - 1),
                        (m + k) * comb(m + k - 1, p + q - 1),
                    )
                    require(linear(m, *b) == formula, ("single", m, k, p, q))
                    count += 1
    print(f"single-comparison formula: exact match in {count} cases")


if __name__ == "__main__":
    threshold()
    hooks()
    family_of_Q()
    single_comparison()
