#!/usr/bin/env python3
"""Independent finite checks for relative scaling and the recovery of the Smith exponents.

Uses normalized bar matrices over Z, without using the periodic decomposition
from the proof. The two-column test keeps the common proper contraction.
Python 3.9+, standard library only.
"""
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import comb, isqrt, prod


def add(row, i, val):
    x = row.get(i, 0) + val
    if x:
        row[i] = x
    else:
        row.pop(i, None)


def smith(rows):
    """Nonzero integral Smith entries by sparse unimodular reduction.

    Eliminate unit pivots first. On the unit-free submatrix use
    Euclidean row and column moves until the pivot divides every entry.
    """
    a = [dict(r) for r in rows if r]
    diag = []
    while a:
        cand = None
        for i, row in enumerate(a):
            for j, x in row.items():
                if not cand or abs(x) < cand[0]:
                    cand = (abs(x), i, j)
                    if abs(x) == 1:
                        break
            if cand[0] == 1:
                break
        n, i, j = cand
        pivot = a.pop(i)
        if pivot[j] < 0:
            pivot = {c: -x for c, x in pivot.items()}
        smaller = False
        for row in a:
            if j not in row:
                continue
            q, r = divmod(row[j], n)
            for c, x in pivot.items():
                add(row, c, -q*x)
            if r:
                smaller = True
                break
        if not smaller:
            # The pivot column is cleared; its multiples can now be
            # subtracted in other columns by changing only the pivot row.
            pivot = {c: x % n for c, x in pivot.items() if x % n}
            pivot[j] = n
            if len(pivot) > 1:
                smaller = True
            elif n > 1:
                # A remaining entry indivisible by n can be brought
                # into the pivot row and reduced on the next iteration.
                row = next((w for w in a if any(x % n for x in w.values())), None)
                if row is not None:
                    for c, x in row.items():
                        add(pivot, c, x % n)
                    smaller = True
        if smaller:
            a.append(pivot)
        else:
            diag.append(n)
        a = [r for r in a if r]
    assert all(y % x == 0 for x, y in zip(diag, diag[1:]))
    return diag


@lru_cache(None)
def nonzero(moduli):
    return tuple(x for x in product(*(range(n) for n in moduli)) if any(x))


def restrict(word, moduli):
    return tuple(tuple(a % n for a, n in zip(x, moduli)) for x in word)


def faces(word, moduli):
    yield 1, word[1:]
    for i in range(1, len(word)):
        z = tuple((a+b) % n for a, b, n in zip(word[i-1], word[i], moduli))
        if any(z):
            yield (-1)**i, word[:i-1] + (z,) + word[i+1:]
    yield (-1)**len(word), word[:-1]


def bar_cone(old, new, proper=()):
    """Cone of the actual inflation on the two-column positive Cech complex.

    Column 0 is the first proper quotient (second is trivial);
    column 1 is the full group. For (x,y) -> y diag(p^a_i) x these
    are exactly the quotients in the paper. If proper=(), column 0
    vanishes. Cone convention (b,a) -> (d b + f a,-d a).
    """
    groups = ((proper, new), (proper, old))

    def basis(degree):
        for source in (0, 1):
            for col in (0, 1):
                n = degree+source-col
                if n > 0:
                    for word in product(nonzero(groups[source][col]), repeat=n):
                        yield source, col, word

    def matrix(degree):
        index = {v: i for i, v in enumerate(basis(degree))}
        rows = []
        for source, col, word in basis(degree+1):
            row = {}
            sign = (-1)**source
            if len(word) > 1:
                for s, w in faces(word, groups[source][col]):
                    add(row, index[source, col, w], s*sign*(-1)**col)
            if col and proper:
                w = restrict(word, proper)
                if all(map(any, w)):
                    add(row, index[source, 0, w], -sign)
            if not source:
                w = restrict(word, groups[1][col])
                if all(map(any, w)):
                    add(row, index[1, col, w], 1)
            rows.append(row)
        return rows

    prev = None
    result = []
    for i in (1, 2, 3):
        mat = matrix(i)
        if prev is not None:
            for row in mat:
                composition = {}
                for ix, v in row.items():
                    for j, x in prev[ix].items():
                        add(composition, j, v*x)
                assert not composition
        diag = smith(mat)
        if i in (2, 3):
            # Since the target of the next differential is free, the
            # torsion of this cokernel equals the torsion of cohomology.
            result.append(sorted(n for n in diag if n > 1))
        prev = mat
    return result


def test_bar():
    samples = [(2, (0,), 1), (2, (1,), 1), (2, (2,), 1),
               (2, (1,), 2), (2, (0, 1), 1), (2, (0, 2), 1),
               (2, (1, 1), 1), (2, (0, 0, 0), 1),
               (2, (0, 0, 1), 1), (3, (1,), 1), (3, (0, 0), 1)]
    count = 0
    for p, a, t in samples:
        n = tuple(p**s for s in a)
        nn = tuple(p**(s+t) for s in a)
        b = tuple(p**(s-min(a)) for s in a)
        expected = [[p**t]*len(a),
                    sorted([p**t]*comb(len(a), 2) +
                           [p**min(t, x, y) for x, y in
                            combinations_with_replacement(a, 2) if x and y])]
        for q in [()] + ([b] if prod(b) > 1 else []):
            got = bar_cone(n, nn, q)
            assert got == expected, (p, a, t, q, got, expected)
            count += 1
    print('Integral bar cones:', count, 'Smith comparisons, including proper quotients')


def exponents(a, e, f, u):
    # Additive cyclic decomposition in the basis pi^i, i=0,..,e-1,
    # of an Eisenstein extension x^e=p over an unramified base.
    return sorted(max(0, (x+u+e-1-i)//e)
                  for x in a for i in range(e) for _ in range(f))


def log_order(a, e, f, u, t):
    lam = exponents(a, e, f, u)
    return t*comb(len(lam), 2) + sum(min(t, x, y)
                  for x, y in combinations_with_replacement(lam, 2))


def recover(observations, e, f, r):
    d = e*f*r
    at_least = []
    prev = 0
    for n in range(1, max(e*t-u for u, t in observations)+1):
        t = (n+e-1)//e
        u = e*t-n
        total = 0
        for j in range(1, t+1):
            diff = observations[u, j] - observations[u, j-1] - comb(d, 2)
            b = (isqrt(1+8*diff)-1)//2
            assert b*(b+1) == 2*diff
            total += b
        assert total % f == 0
        now = total//f - u*r
        at_least.append(now-prev)
        prev = now
        if at_least[-1] == 0:
            return tuple(sorted(sum(b >= i for b in at_least) for i in range(1, r+1)))
    raise AssertionError('insufficient observations')


def test_recovery():
    count = misses = 0
    for e in range(1, 5):
        for f in (1, 2):
            for r in range(1, 4):
                for a in combinations_with_replacement(range(6), r):
                    obs = {(u, t): log_order(a, e, f, u, t)
                           for u in range(e) for t in range(1+(6+e-1)//e)}
                    assert recover(obs, e, f, r) == a
                    count += 1
            for k in range(1, 2*e+1):
                a, b = (k-1, k+1), (k, k)
                for u in range(e):
                    different = any(log_order(a, e, f, u, t) != log_order(b, e, f, u, t)
                                    for t in (1, 2, 3, 4))
                    assert different == ((k+u) % e == 0)
                    misses += 1
    assert [log_order(a, 2, 1, 1, 1) for a in ((0, 2), (1, 1))] == [12, 16]
    print('DVR recovery:', count, 'lists;', misses, 'omitted-residue tests')


def test_minors():
    """Section 43. Determine the ideal of maximal minors as a Z-lattice."""
    def mul(x, y):
        a, b = x
        c, d = y
        return (a*c-5*b*d, a*d+b*c)

    def sub(x, y):
        return (x[0]-y[0], x[1]-y[1])

    def ideal_smith(gens):
        # Include the products with sqrt(-5), giving a generating set over Z.
        vs = list(gens) + [mul(x, (0, 1)) for x in gens]
        return smith([{i: v for i, v in enumerate(x) if v} for x in vs])

    z, one, two, c = (0, 0), (1, 0), (2, 0), (1, 1)
    cols = [(one, z), (z, two), (z, z), (z, z), (one, z), (z, c)]
    minors = [sub(mul(x, w), mul(y, v))
              for i, (x, y) in enumerate(cols) for v, w in cols[i+1:]]
    assert ideal_smith([x for col in cols for x in col]) == [1, 1]
    assert ideal_smith(minors) == [1, 2]
    assert all((a+b) % 2 == 0 for a, b in minors)
    products = [mul(x, y) for x in minors for y in minors]
    assert all(a % 2 == b % 2 == 0 for a, b in products)
    assert ideal_smith(products) == [2, 2]
    assert all(a*a+5*b*b != 2 for a, b in product(range(-2, 3), repeat=2))
    assert [log_order((0, 1), 2, 1, u, 1) for u in (0, 1)] == [7, 12]
    print('Exterior square: index 2, square (2), relative log orders 7 and 12')


def test_precision():
    """Check the fibres of the finite observations and sharp price bounds."""
    from fractions import Fraction
    count = primitive = 0
    for e, f, r, N in product(range(1, 5), (1, 2), (1, 2, 3, 4), (1, 2)):
        E = e*N
        direct, inverse = {}, {}
        z = Fraction(2, 3)
        maximal_ratio = 1
        for a in combinations_with_replacement(range(E+3), r):
            cap = tuple(min(x, E) for x in a)
            obs = tuple(log_order(a, e, f, u, t)
                        for u in range(e) for t in range(1, N+1))
            assert direct.setdefault(cap, obs) == obs
            assert inverse.setdefault(obs, cap) == cap
            count += 1
            if min(a):
                continue
            s = cap.count(E)
            G = sum(z**x for x in a if x < E)
            P = sum(z**x for x in a)
            h = [sum(x >= n for x in a) for n in range(1, E+1)]
            assert G <= P <= G+s*z**E
            assert G+s*z**E == r-(1-z)*sum(c*z**i for i, c in enumerate(h))
            assert (P == G) == (s == 0)
            assert (P == G+s*z**E) == (a == cap)
            maximal_ratio = max(maximal_ratio, (G+s*z**E)/G)
            primitive += 1
            if r == 2:
                assert sum(exponents(a, e, f, 0)) == f*a[1]
        assert maximal_ratio == 1+(r-1)*z**E
        if r > 2:
            for k in range(1, e+1):
                left, right = (0,)*(r-2)+(k-1, k+1), (0,)*(r-2)+(k, k)
                assert sum(z**x for x in left)-sum(z**x for x in right) == z**(k-1)*(1-z)**2
                for u in range(e):
                    same = exponents(left, e, f, u) == exponents(right, e, f, u)
                    assert same == ((u+k) % e != 0)
    print('Precision:', count, 'lists, including', primitive, 'primitive cases')


if __name__ == '__main__':
    test_bar()
    test_recovery()
    test_minors()
    test_precision()
