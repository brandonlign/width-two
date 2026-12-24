"""Exact certificates for the cross-pair threshold and the 43-element family.

Python 3.9+, standard library. Each interpolation node is checked by two
independent counts. No floating point or external computer algebra is used.
"""

from fractions import Fraction
from functools import cache
from itertools import product
from math import comb, factorial, prod


def require(condition, context):
    if not condition:
        raise ArithmeticError(context)


def partitions(n, largest=8):
    if n == 0:
        yield ()
    for x in range(min(n, largest), 0, -1):
        for tail in partitions(n - x, x):
            yield (x,) + tail


def width(shape):
    return shape[0] if shape else 0


def depth(L, U):
    return max(i + a for shape in (L, U) for i, a in enumerate(shape))


def matching_counts(m, k, L, U):
    # Section 3. dp[x][d] counts size-d increasing matchings ending in column x.
    limit = min(m, k)
    dp = [[0] * (limit + 1) for _ in range(m + 1)]
    dp[0][0] = 1
    for row in range(k):
        lo = L[k - 1 - row] if row >= k - len(L) else 0
        hi = m - (U[row] if row < len(U) else 0)
        if lo > hi:
            return None
        prefix = dp[0].copy()
        for x in range(1, m + 1):
            old = dp[x]
            if lo < x <= hi:
                dp[x] = [0] + [old[d + 1] + prefix[d] for d in range(limit)]
            prefix = [v + w for v, w in zip(prefix, old)]
    return list(map(sum, zip(*dp)))


def ideal_counts(m, k, L, U):
    # Enumerate admissible prefix pairs directly from the generating relations.
    ok = [
        [
            all(y < k - r or x >= a for r, a in enumerate(L))
            and all(x < m - r or y >= a for r, a in enumerate(transpose(U)))
            for y in range(k + 1)
        ]
        for x in range(m + 1)
    ]
    f = [[0] * (k + 1) for _ in range(m + 1)]
    f[0][0] = 1
    values = [0]
    for _ in range(m + k):
        # Two prefix sums count chains of ideals including repeated ideals.
        for row in f:
            for j in range(1, k + 1):
                row[j] += row[j - 1]
        for i in range(1, m + 1):
            for j in range(k + 1):
                f[i][j] += f[i - 1][j]
        for i, row in enumerate(f):
            for j in range(k + 1):
                if not ok[i][j]:
                    row[j] = 0
        values.append(f[m][k])
    return values


@cache
def transpose(L):
    return tuple(sum(a >= j for a in L) for j in range(1, width(L) + 1))


def differences(values):
    while values:
        yield values[0]
        values = [b - a for a, b in zip(values, values[1:])]


@cache
def linear_from_ideals(m, k, L, U):
    ds = differences(ideal_counts(m, k, L, U))
    return sum(Fraction((-1) ** (r - 1) * x, r) for r, x in enumerate(ds) if r)


def scale(n, D):
    return prod(range(n - D, n + 1))


@cache
def numerator(m, k, L, U):
    H = matching_counts(m, k, L, U)
    # Cross-check admissibility by expanding only the two corner diagrams.
    lower = {(p, k - q) for q, a in enumerate(L) for p in range(1, a + 1)}
    upper = {(m + 1 - p, q + 1) for q, a in enumerate(U) for p in range(1, a + 1)}
    require((H is None) == bool(lower & upper), ("overlap", m, k, L, U))
    if H is None:
        return None
    # Equation (2.2) gives the scaled linear coefficient T(m, k).
    n, D = m + k, depth(L, U)
    lost = [comb(m, j) * comb(k, j) - h for j, h in enumerate(H)]
    require(not any(lost[D + 1 :]), (m, k, L, U, "degree"))
    val = sum(
        (-1) ** (j - 1) * factorial(j) * lost[j] * prod(range(n - D, n - j))
        for j in range(1, min(D, len(H) - 1) + 1)
    )
    require(val == scale(n, D) * linear_from_ideals(m, k, L, U), (m, k, L, U, "linear"))
    return val


def coefficients(m, k, L, U):
    # Expand n! times the order polynomial from ideal counts in the Newton basis.
    n = m + k
    poly, falling = [0] * (n + 1), [1]
    for j, x in enumerate(differences(ideal_counts(m, k, L, U))):
        for i, v in enumerate(falling):
            poly[i] += x * v * (factorial(n) // factorial(j))
        falling = [a - j * b for a, b in zip([0] + falling, falling + [0])]
    return poly


def certify(L, U):
    m0, k0 = max(1, width(L), width(U)), max(1, len(L), len(U))
    M, K = width(L) + width(U), len(L) + len(U)
    d = depth(L, U) - 1
    # Table 1 columns: patterns, regions, strips, points, entries.
    counts = [1, 0, 0, 0, 0]

    def check(values):
        require(values[0] > 0 and min(values) >= 0, (L, U, values))
        counts[-1] += len(values)

    # Check the finite box and the two strips outside the quadrant.
    for i in range(m0, M):
        for j in range(k0, K):
            val = numerator(i, j, L, U)
            if val is not None:
                counts[3] += 1
                check([val])
        counts[2] += 1
        check(list(differences([numerator(i, K + y, L, U) for y in range(d + 1)])))
    for j in range(k0, K):
        counts[2] += 1
        check(list(differences([numerator(M + x, j, L, U) for x in range(d + 1)])))

    # The two substitutions in Section 3 cover the quadrant. Take differences
    # first along y, then along x for each fixed order of the y-difference.
    for a, b in [(1, 0), (0, 1)]:
        counts[1] += 1
        rows = []
        for x in range(d + 1):
            values = [
                numerator(M + a * x + y, K + b * x + y, L, U) for y in range(d + 1 - x)
            ]
            rows.append(list(differences(values)))
        mixed = []
        for h in range(d + 1):
            column = [row[h] for row in rows[: d + 1 - h]]
            mixed.extend(differences(column))
        check(mixed)
    return counts


def check_hook(L):
    D = depth(L, ())
    start = width(L)
    ds = list(differences([numerator(start + i, start + i, L, ()) for i in range(D)]))
    expected = (
        [1200, 2760, 2424, 648, -72]
        if L[0] == 5
        else [30960, 58320, 57600, 28512, 5232, -240]
    )
    require(ds == expected, ("hook differences", L, ds))

    def eval_at(m):
        return sum(c * comb(m - start, i) for i, c in enumerate(ds))

    lead = Fraction(ds[-1], factorial(D - 1) * 2 ** (D - 1))
    require(lead == (Fraction(-3, 16) if L[0] == 5 else Fraction(-1, 16)), L)
    first = 54 if L[0] == 5 else 139
    require(all(eval_at(m) > 0 for m in range(start, first)), L)
    require(max(differences([eval_at(first + i) for i in range(D)])) < 0, L)
    print(
        L,
        "leading constant",
        lead,
        "first negative square",
        first,
        "linear coefficient",
        Fraction(eval_at(first), scale(2 * first, D)),
    )


def threshold():
    hooks = {(5, 1, 1, 1), (6, 1, 1)}
    hooks |= {transpose(h) for h in list(hooks)}
    expected_rows = [
        (2, 4, 0, 0, 4),
        (5, 10, 2, 0, 28),
        (10, 20, 8, 0, 100),
        (20, 40, 22, 2, 290),
        (36, 72, 52, 8, 704),
        (65, 130, 112, 29, 1635),
        (110, 220, 224, 72, 3372),
        (177, 354, 428, 178, 6468),
    ]
    print("pairs  patterns  regions  strips  points  entries")
    for s in range(1, 9):
        cases = [
            certify(L, U)
            for r in range(s + 1)
            for L, U in product(partitions(r), partitions(s - r))
            if L not in hooks and U not in hooks
        ]
        row = tuple(map(sum, zip(*cases)))
        require(row == expected_rows[s - 1], ("Table 1", s, row))
        print(s, *row)
    for L in [(5, 1, 1, 1), (6, 1, 1)]:
        check_hook(L)
    example = (5, 1, 1, 1)
    require(
        Fraction(numerator(54, 54, example, ()), scale(108, 5))
        == Fraction(-4573, 19135541880),
        "108 elements",
    )


def panova_example():
    L = (13, 13, 13, 13, 1)
    expected = Fraction(-2098, 3179576907)
    require(
        Fraction(numerator(22, 21, L, ()), scale(43, 16)) == expected, "43 elements"
    )
    require(numerator(22, 21, L, ()) == -98847068459876352000, "T_0(0)")
    p = coefficients(22, 21, L, ())
    require(
        p[1] == expected * factorial(43) and min(p[2:]) > 0 and p[0] == 0, "Q signs"
    )
    print("Q: linear coefficient", expected, "all higher coefficients positive")
    # Theorem 6.1: N = 43 + 3z + r. Each T_r has degree at most 15.
    for r in range(3):
        values = [numerator(22 + x, 21 + 2 * x + r, L, ()) for x in range(16)]
        ds = list(differences(values))
        require(max(ds) < 0, (r, ds))
        lead = Fraction(ds[-1], factorial(15) * 3**15)
        require(lead == Fraction(-2776112, 14348907), r)
        print("residue", r, "all 16 differences negative, limit", lead)


def report():
    # The matching recursion rejects overlapping corner diagrams before
    # counting ideals. Only admissible inputs reach the second method.
    candidates = numerator.cache_info().currsize
    verified = linear_from_ideals.cache_info().currsize
    require(
        (candidates, verified) == (11243, 10957), ("input counts", candidates, verified)
    )
    print(
        candidates,
        "distinct inputs,",
        candidates - verified,
        "overlapping diagrams excluded",
    )
    print("matching and ideal counts agree on", verified, "valid inputs")


if __name__ == "__main__":
    threshold()
    panova_example()
    report()
