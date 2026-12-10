"""Exact finite checks for Cycle phases and diminishing returns of Gaussian measurements.

Uses Python 3.10+ and its standard library. Matrix entries are Gaussian integers.
Submatrix inverse traces use principal cofactors, independently of the
Schur-complement and walk expansions in the paper.
"""

from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations
from math import ceil


ZERO, ONE = (0, 0), (1, 0)


def add(z, w):
    return (z[0] + w[0], z[1] + w[1])


def mul(z, w):
    return (z[0] * w[0] - z[1] * w[1], z[0] * w[1] + z[1] * w[0])


def power(z, exponent):
    result = ONE
    for _ in range(exponent):
        result = mul(result, z)
    return result


def scalar(a, z):
    return (a * z[0], a * z[1])


def hermitian_edge(matrix, i, j, z):
    matrix[i][j] = z
    matrix[j][i] = (z[0], -z[1])


def blank(n):
    return [[ZERO for _ in range(n)] for _ in range(n)]


def vertices(mask):
    return [i for i in range(mask.bit_length()) if (mask >> i) & 1]


def cycle_sum(h, subset):
    nodes = vertices(subset)
    a = nodes[0]
    total = ZERO
    for tail in permutations(nodes[1:]):
        path = (a, *tail, a)
        w = ONE
        for i, j in zip(path, path[1:]):
            w = mul(w, h[i][j])
        total = add(total, w)
    assert total[1] == 0
    return total[0]


def principal_determinants(q):
    @lru_cache(None)
    def determinant(subset):
        ids = vertices(subset)
        values = {0: ONE}
        for row in ids:
            following = {}
            for used, value in values.items():
                for col in ids:
                    bit = 1 << col
                    if used & bit:
                        continue
                    inversions = (used >> (col + 1)).bit_count()
                    term = mul(value, q[row][col])
                    if inversions % 2:
                        term = scalar(-1, term)
                    new = used | bit
                    following[new] = add(following.get(new, ZERO), term)
            values = following
        d = values[subset]
        assert d[1] == 0 and d[0] > 0
        return d[0]

    return determinant


def target_variance(det, subset, target):
    bit = 1 << target
    if not (subset & bit):
        return F(0)
    return F(det(subset ^ bit), det(subset))


def trace_variance(det, subset):
    return sum(target_variance(det, subset, j) for j in vertices(subset))


def path_minors(m):
    # det(s I - adjacency of a path) and its first derivative at s=4.
    p, dp = [1, 4], [0, 1]
    for i in range(2, m + 1):
        p.append(4 * p[-1] - p[-2])
        dp.append(p[-2] + 4 * dp[-1] - dp[-2])
    return p[m], dp[m], p[m - 1], dp[m - 1]


def check_bad_cycle(n):
    p, dp, pm, dpm = path_minors(n - 2)
    g, k = F(1, p), F(dp, p * p)
    diagonal_shift = F(pm, p)
    weight = 1 + F(pm * dp - dpm * p, p * p)
    re = g - 3
    c_squared = re * re + 16
    threshold = -weight * c_squared / (k * re)
    endpoint = max(10, ceil(threshold + diagonal_shift + 1))
    t = endpoint - diagonal_shift
    assert t * t > c_squared
    q = blank(n)
    for i in range(n):
        q[i][i] = (endpoint if i in (0, n - 1) else 4, 0)
    for i in range(n - 1):
        hermitian_edge(q, i, i + 1, (-1, 0))
    hermitian_edge(q, 0, n - 1, (3, -4))
    det = principal_determinants(q)
    full = (1 << n) - 1
    a, b = 1, 1 << (n - 1)
    actual = (trace_variance(det, full) + trace_variance(det, full ^ a ^ b)
              - trace_variance(det, full ^ a) - trace_variance(det, full ^ b))
    predicted = (2 * weight * c_squared / t + 2 * k * re) / (t * t - c_squared)
    assert actual == predicted and actual < 0
    return actual


def hierarchy_witness(n):
    # Choose a rational unit phase with (n-1)theta < pi/2 < n theta < pi.
    for b in range(2, 3 * n):
        direction = (b * b - 1, 2 * b)
        unit_denominator = b * b + 1
        powers = [power(direction, j) for j in range(1, n + 1)]
        if (all(x > 0 and y > 0 for x, y in powers[:-1])
                and powers[-1][0] < 0 < powers[-1][1]):
            break
    else:
        raise AssertionError("no rational direction found")
    h = blank(n)
    for i, j in combinations(range(n), 2):
        hermitian_edge(h, i, j, ONE)
    scale = 2
    full = (1 << n) - 1
    while True:
        for i in range(n):
            hermitian_edge(h, i, (i + 1) % n, scalar(scale, direction))
        if cycle_sum(h, full) < 0:
            break
        scale *= 2
    for mask in range(1, full):
        if mask.bit_count() >= 2:
            assert cycle_sum(h, mask) > 0

    row_bound = 2 * scale * unit_denominator + n - 3
    phase_margin = F(powers[-2][0], unit_denominator ** (n - 1))
    m = 2 * row_bound
    while True:
        error = F(row_bound ** 2, m - row_bound)
        if (1 + error) ** (n - 1) - 1 < phase_margin:
            break
        m *= 2
    # All derivatives through order n-2 have the correct sign at all loads.
    # The preceding rational bound certifies the uniform phase argument.
    # Independently test finite exact-observation differences using cofactors.
    while True:
        q = [[scalar(-1, x) for x in row] for row in h]
        for i in range(n):
            q[i][i] = (m, 0)
        det = principal_determinants(q)
        vals = [target_variance(det, mask, 0) for mask in range(full + 1)]
        mobius = vals.copy()
        for i in range(n):
            for mask in range(full + 1):
                if mask & (1 << i):
                    mobius[mask] -= mobius[mask ^ (1 << i)]
        if mobius[full] < 0:
            break
        m *= 2
    # With the target retained, any proper mixed difference based at zero
    # is a coefficient on a proper support; all are strictly positive here.
    for mask in range(1, full):
        if mask & 1:
            assert mobius[mask] > 0
    # Also check every lower-order difference at every eligible base,
    # including bases on which multiple nontrivial coefficients contribute.
    checks = 0
    rest = full ^ 1
    for directions in range(1, full + 1):
        if directions & 1 or directions == rest:
            continue
        allowed = rest ^ directions
        base = allowed
        while True:
            v = F(0)
            s = directions
            while True:
                v += (-1) ** (directions.bit_count() - s.bit_count()) * vals[1 | base | s]
                if not s:
                    break
                s = (s - 1) & directions
            assert v > 0
            checks += 1
            if not base:
                break
            base = (base - 1) & allowed
    return b, scale, m, cycle_sum(h, full), checks


def check_cancellation():
    # Star edges 5, other upper-triangular edges 3+4i. One 4-cycle is
    # negative, but the sum over the three unoriented 4-cycles is positive.
    h = blank(4)
    for i, j in combinations(range(4), 2):
        hermitian_edge(h, i, j, (5, 0) if i == 0 else (3, 4))
    for mask in range(1, 16):
        if mask.bit_count() >= 2:
            assert cycle_sum(h, mask) > 0
    bad = mul(mul(h[0][1], h[1][2]), mul(h[2][3], h[3][0]))
    assert bad[0] == -175 and cycle_sum(h, 15) == 2150


if __name__ == "__main__":
    check_cancellation()
    print("K4 cancellation: negative cycle real part -175, total oriented cycle sum 2150.")
    for n in range(3, 10):
        value = check_bad_cycle(n)
        print(f"Cycle length {n}: trace difference {value}")
    for n in range(3, 9):
        b, scale, m, h, checks = hierarchy_witness(n)
        print(f"Hierarchy n={n}: b={b}, edge scale={scale}, diagonal={m}, "
              f"cycle sum={h}, positive lower differences={checks}, top difference negative.")
