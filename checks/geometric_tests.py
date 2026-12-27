#!/usr/bin/env python3
"""Exact arithmetic examples for the scheme, transport and fixed-block results.

Python 3.9+, standard library. Polynomials are in increasing degree order.
"""
from itertools import product, combinations
from math import gcd, prod


def diagonal_operation(factors):
    """Two entries prescribed by the division recursion, in an affine frame."""
    r, a = len(factors), factors[-1]
    sub = tuple(v // a for v in factors if v > a)
    if not sub:
        return [0] * r + [1], [a]
    f0, g0 = diagonal_operation(sub)
    f = [0] * (r - len(sub)) + f0
    for i, value in enumerate(g0):
        f[i] += value
    return f, [a * v for v in f0]


def multiply_mod_monic(f, g):
    d = len(f) - 1
    assert len(g) <= d and f[-1] == 1
    col = g + [0] * (d - len(g))
    columns = []
    for _ in range(d):
        columns.append(col)
        shift = [0] + col
        col = [shift[i] - col[-1] * f[i] for i in range(d)]
    return [list(row) for row in zip(*columns)]


def determinant(rows):
    """Fraction-free elimination with row exchanges."""
    a = [list(r) for r in rows]
    last, sign = 1, 1
    for k in range(len(a) - 1):
        pivot = next((j for j in range(k, len(a)) if a[j][k]), None)
        if pivot is None:
            return 0
        if pivot != k:
            a[pivot], a[k] = a[k], a[pivot]
            sign = -sign
        for i in range(k + 1, len(a)):
            for j in range(k + 1, len(a)):
                value = a[k][k] * a[i][j] - a[i][k] * a[k][j]
                a[i][j], remainder = divmod(value, last)
                assert remainder == 0
        last = a[k][k]
    return sign * a[-1][-1]


def invariant_factors(matrix):
    """Independent Smith check from all determinantal divisors."""
    d, last, out = len(matrix), 1, []
    for j in range(1, d + 1):
        indices = list(combinations(range(d), j))
        delta = 0
        for rows, cols in product(indices, repeat=2):
            delta = gcd(delta, determinant([[matrix[r][c] for c in cols] for r in rows]))
        assert delta and delta % last == 0
        out.append(delta // last)
        last = delta
    return tuple(reversed(out))


def schemes():
    count, concentrated = 0, 0
    for r in range(1, 6):
        for a in (2, 3, 4, 6):
            for successive in product((1, 2, 3, 4), repeat=r-1):
                factors = tuple(a * prod(successive[:i]) for i in reversed(range(r)))
                f, g = diagonal_operation(factors)
                assert len(f) == r + 1 and f[r] == 1 and any(g) and len(g) <= r
                matrix = multiply_mod_monic(f, g)
                got = invariant_factors(matrix)
                assert got == factors, (factors, f, g, matrix, got)
                count += 1
                for p in (2, 3):
                    d = factors[0]
                    while d % p == 0:
                        d //= p
                    if d == 1:
                        assert all(x % p == 0 for x in f[:-1] + g)
                        concentrated += 1
    assert diagonal_operation([8, 2]) == ([4, 0, 1], [0, 2])
    return count, concentrated


def unit_tests():
    """Compare the ideals (p^c,t) and (p^c,t-p) through their character actions."""
    count = 0
    for p, c in ((2, 2), (2, 3), (3, 2), (3, 3), (5, 2)):
        for depth in range(1, c + 2):
            q = p ** min(depth, c)
            for w in (0, p):
                for a, b, d in product(range(0, q, p), range(q), range(q)):
                    value = (a + b*w + d*w*w) % q
                    operator = tuple((1+value)*char % q for char in range(q))
                    assert (operator == tuple(range(q))) == (value == 0)
                    count += 1
            assert ((1+p) % q != 1) == (depth >= 2)
    return count


def rank_length(rows, p, n):
    """Log base p of the size of the image over Z/p^n, rectangular matrices."""
    if not rows:
        return 0
    q = p**n
    a = [[x % q for x in row] for row in rows]
    total, width = 0, len(a[0])
    for k in range(min(len(a), width)):
        pivot, level = None, n
        for i in range(k, len(a)):
            for j in range(k, width):
                x = a[i][j]
                if x:
                    v = 0
                    while x % p == 0:
                        v += 1
                        x //= p
                    if v < level:
                        pivot, level = (i, j), v
                        if not v:
                            break
            if not level:
                break
        if pivot is None:
            break
        total += n - level
        i, j = pivot
        a[k], a[i] = a[i], a[k]
        for row in a:
            row[k], row[j] = row[j], row[k]
        step = p**level
        unit = pow(a[k][k] // step, -1, q)
        a[k] = [(x * unit) % q for x in a[k]]
        for row in a[k+1:]:
            ratio, rem = divmod(row[k], step)
            assert not rem
            for j in range(k, width):
                row[j] = (row[j] - ratio * a[k][j]) % q
    return total


def integral_cups():
    """Cyclic calculation of the cup image in Hom(L_b,L_r) modulo coboundaries.

    The action on the two blocks is 1+X. A cyclic quotient of sufficiently
    high p-power order realizes the blocks and the normalized character.
    Coboundaries span X_r h - h X_b, since multiplication by 1+X_b is invertible.
    The value of the cup on a generator is the invariant matrix itself.
    """
    count = 0
    for p, n, b, r in product((2, 3, 5), range(1, 4), range(1, 7), range(1, 7)):
        d = b * r
        coboundaries, invariant = [], []
        for i, j in product(range(r), range(b)):
            v = [0] * d
            if i + 1 < r:
                v[(i+1)*b+j] += 1
            if j:
                v[i*b+j-1] -= 1
            coboundaries.append(v)
        for i in range(max(0, r - b), r):
            v = [0] * d
            for j in range(min(b, r-i)):
                v[(i+j)*b+j] = 1
            invariant.append(v)
        rank = rank_length(coboundaries, p, n)
        assert rank == n * (d - min(b,r))
        actual = rank_length(coboundaries + invariant, p, n) - rank
        expected = 0
        if b == r:
            k = gcd(p**n, r)
            while k < p**n:
                k *= p
                expected += 1
        assert actual == expected, (p, n, b, r, actual, expected)
        count += 1
    return count


def translated_windows():
    """Finite single-parameter model of cancellation and exact passage.

    M=1+sum_i p^i X^(-d_i) e_12. On a window of size a the scalar diagonal
    of X^a M is zero. The off-diagonal matrix below acts by convolution.
    This tests the algebra of clearing and translation, independently of
    the analytic action theorem for arithmetic sections.
    """
    count = 0
    for p in (2, 3, 5):
        for n in range(1, 5):
            for poles in product((0, 1, 3, 4), repeat=n):
                a = max(poles) + 1
                for j in range(6):
                    mat = [[sum(p**i for i, d in enumerate(poles)
                                if a + j - d + col == row)
                            for col in range(a)] for row in range(a)]
                    for s in range(n + 1):
                        multiplied = [[p**s * x for x in row] for row in mat]
                        length = rank_length(multiplied, p, n)
                        assert (length == 0) == (max(poles[:n-s], default=0) <= j)
                        count += 1
    return count


def kernel_position():
    """Check the obstruction to taking ker N before cohomology.

    Use all nilpotent upper triangular 3-by-3 N and the first b coordinate
    lines B. The sequence is B -> Z -> Z/B. Compute the comparison kernel,
    the quotient invariants, and the connecting image in B/NB independently
    by enumerating vectors. These are finite models for the linear algebra
    *after* semistable comparison. No field period computations are assumed.
    """
    count = shifted = 0
    for p in (2, 3, 5, 7):
        for x, y, z in product(range(p), repeat=3):
            def N(v):
                return ((v[1]*x + v[2]*y) % p, v[2]*z % p, 0)
            vectors = list(product(range(p), repeat=3))
            fixed = {v for v in vectors if not any(N(v))}
            for b in range(4):
                boundary = [v for v in vectors if not any(v[b:])]
                NB = {N(v) for v in boundary}
                images = {v[b:] for v in fixed}
                lifts = [v for v in vectors if not any(N(v)[b:])]
                qfixed = {v[b:] for v in lifts}
                connecting = {N(v) for v in lifts}
                kernel = {v[b:] for v in lifts if N(v) in NB}
                assert kernel == images
                assert len(qfixed) * len(NB) == len(images) * len(connecting)
                assert len(fixed) == len(images) * len(fixed.intersection(boundary))
                if x == 0 and y == 0 and z == p-1 and b == 2:
                    # One trivial boundary summand and the two-dimensional
                    # Kummer block. The quotient line has no invariant lift.
                    assert (len(images), len(qfixed), len(connecting)) == (1, p, p)
                if not (x or y or z) and b == 2:
                    assert len(images) == len(qfixed) == p
                count += 1
                shifted += len(images) < len(qfixed)
    return count, shifted


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    print("Diagonal operations and single-prime supports", *schemes())
    print("Local unit and embedding checks", unit_tests())
    print("Cups on integral blocks", integral_cups())
    print("Cleared translations at finite precision", translated_windows())
    print("Kernel comparisons and nonzero connecting maps", *kernel_position())
