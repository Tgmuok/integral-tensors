#!/usr/bin/env python3
"""Tests in Sections 36 and 38 using the finite category itself.

The first check uses the category nerve over the closed point for
A=diag(1,2), T_A(x,y)=yAx, over Z_(2). The coefficients are extended
by zero to the generic fibre. Every string with nonzero final value
stays in the closed fibre. Arithmetic lengths in the second test are
checked at the level of the finite labels. No analytic category is
simulated. The last test enumerates interval sampling patterns.
"""
from functools import lru_cache
from itertools import combinations_with_replacement, product
from relative_groups import log_order, nonzero, restrict, faces, smith, add

# 0, 1 are singleton experiments. 2 is the full experiment.
# Labels for the new top C_2 x C_4 are encoded by (epsilon << 2) | j.
def project(x, y, a):
    if x == y:
        return a
    assert y == 2
    return a % 2 if x == 0 else 0


def plus(x, a, b, scaled):
    if x == 2 and scaled:
        return ((a ^ b) & 4) + ((a+b) % 4)
    return (a+b) % (1 if x == 1 else 2)


@lru_cache(None)
def strings(length, scaled, single):
    if not length:
        return tuple((x, ()) for x in ((2,) if single else (0, 1, 2)))
    result = []
    for x, word in strings(length-1, scaled, single):
        y = word[-1][0] if word else x
        n = (2, 1, 8 if scaled else 2)[y]
        for z in ((y, 2) if y < 2 else (2,)):
            for a in range(n):
                if y != z or a:
                    result.append((x, word+((z, a),)))
    return tuple(result)


def nerve_cone(single, twist, coupling):
    # Local action on a two-dimensional F_2 module is either trivial
    # or (x,y) -> (x+a*y,y). 1 -> top lands in the fixed line.
    # On 0 -> top choose zero, identity or the equivariant nilpotent map.
    def act(x, z, a, i):
        bit = 1 << i
        if twist and a % 2 and i:
            bit ^= 1
        if x != z and x == 0:
            bit = (0, bit, bit >> 1)[coupling]
        return bit

    def basis(n):
        for source in (0, 1):
            for x, w in strings(n+source, not source, single):
                z = w[-1][0] if w else x
                for i in range(1 if z == 1 else 2):
                    yield source, x, w, i

    def differential(n):
        indices = {item: 1 << i for i, item in enumerate(basis(n))}
        rows = []
        for source, x, w, i in basis(n+1):
            v = indices[source, w[0][0], w[1:], i]
            for j in range(len(w)-1):
                y = w[j-1][0] if j else x
                z, a = w[j]
                t, b = w[j+1]
                c = plus(y, a, project(y, z, b), not source)
                if t != y or c:
                    joined = w[:j]+((t, c),)+w[j+2:]
                    v ^= indices[source, x, joined, i]
            y = w[-2][0] if len(w) > 1 else x
            z, a = w[-1]
            for j in range(1 if y == 1 else 2):
                if act(y, z, a, j) & (1 << i):
                    v ^= indices[source, x, w[:-1], j]
            if not source:
                old = []
                y = x
                for z, a in w:
                    b = a % 2
                    if y == z and not b:
                        break
                    old.append((z, b))
                    y = z
                else:
                    v ^= indices[1, x, tuple(old), i]
            rows.append(v)
        return len(indices), rows

    prev, out, old_rank = [], [], 0
    for n in range(3 if single else 4):
        size, rows = differential(n)
        pivots = {}
        for v in rows:
            if prev:
                w, comp = v, 0
                while w:
                    comp ^= prev[(w & -w).bit_length()-1]
                    w &= w-1
                assert not comp
            while v:
                i = v.bit_length()
                if i not in pivots:
                    pivots[i] = v
                    break
                v ^= pivots[i]
        if n:
            out.append(size-old_rank-len(pivots))
        prev, old_rank = rows, len(pivots)
    return out


def test_actions():
    for twist in (False, True):
        top = nerve_cone(True, twist, 0)
        for coupling in range(3):
            assert nerve_cone(False, twist, coupling) == [0] + top
        if not twist:
            # Two copies of the constant label at the full experiment.
            assert top == [2*2, 2*(2+log_order((0, 1), 1, 1, 0, 1))]
        print('Closed nerve, nontrivial action', twist, 'relative dimensions', top)


def test_finite():
    # Unshifted cone on normalized integral cochains. Compute image
    # orders mod p^t by reducing the complete Smith list including units.
    for p, a, t in [(2, (0,), 2), (2, (1,), 2), (2, (2,), 2),
                    (3, (1,), 1), (2, (1, 1), 1), (2, (0, 1), 1),
                    (2, (0, 0, 1), 1)]:
        groups = [tuple(p**(v+u*t) for v in a) for u in (1, 0)]

        def basis(n):
            for source in range(2):
                for w in product(nonzero(groups[source]), repeat=n+source):
                    yield source, w

        def val(x):
            return 1+val(x//p) if x % p == 0 else 0

        previous, logs = 0, []
        for n in range(3):
            indices = {item: i for i, item in enumerate(basis(n))}
            rows = []
            for source, w in basis(n+1):
                row = {}
                for sign, face in faces(w, groups[source]):
                    add(row, indices[source, face], sign*(-1)**source)
                if not source:
                    image = restrict(w, groups[1])
                    if all(map(any, image)):
                        add(row, indices[1, image], 1)
                rows.append(row)
            log_image = sum(max(0, t-val(d)) for d in smith(rows))
            if n:
                logs.append(len(indices)*t-previous-log_image)
            previous = log_image
        assert logs[0] == len(a)*t
        assert logs[1]-logs[0] == log_order(a, 1, 1, 0, t)
    print('Finite chart labels: 7 direct reductions of normalized cones')


def test_prefixes():
    count = 0
    for e in (1, 2, 3):
        starts = range(e+1)
        E = 2*e
        for r in (2, 3):
            tests = list(combinations_with_replacement(range(E+2), r))
            table = {a: {(u, t): log_order(a, e, 1, u, t)
                         for u in starts for t in (1, 2, 3)} for a in tests}
            for ns in product(range(4), repeat=len(starts)):
                samples = [(u, t) for u in starts for t in range(1, ns[u]+1)]
                indices = {e*t-u for u, t in samples}
                for cap in range(1, E+1):
                    seen = {}
                    injective = True
                    for a in tests:
                        key = tuple(table[a][x] for x in samples)
                        capped = tuple(min(j, cap) for j in a)
                        if seen.setdefault(key, capped) != capped:
                            injective = False
                            break
                    assert injective == (set(range(1, cap+1)) <= indices)
                    count += 1
    print('Initial segments:', count, 'recovery tests including starts beyond e-1')


if __name__ == '__main__':
    test_actions()
    test_finite()
    test_prefixes()
