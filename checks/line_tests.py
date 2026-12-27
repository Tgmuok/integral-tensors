#!/usr/bin/env python3
"""Finite cochain tests for a fixed projective line at p=3.

Use both twists, both Hodge--Tate rows on the two standard opens and
the positive cyclic bar column over a truncated local ring.  Model the
interval by its obstruction map, with arbitrary extra degree-one vectors.
This computes the induced cokernel on H^2 by elimination on cocycles.
"""
from itertools import product
from jets import inversion, units

p = 3


def span_and_relations(columns):
    """Sparse column echelon form over F_3 and a basis of the kernel."""
    pivots = {}
    relations = []
    for j, initial in enumerate(columns):
        c = {i: x % p for i, x in initial.items() if x % p}
        record = {j: 1}
        while c:
            pivot = min(c)
            if pivot not in pivots:
                q = pow(c[pivot], -1, p)
                pivots[pivot] = ({a: b*q % p for a, b in c.items()},
                                 {a: b*q % p for a, b in record.items()})
                break
            q = c[pivot]
            for new, old in zip((c, record), pivots[pivot]):
                for i, y in old.items():
                    val = (new.get(i, 0)-q*y) % p
                    if val:
                        new[i] = val
                    else:
                        new.pop(i, None)
        else:
            relations.append(record)
    return len(pivots), relations


def apply(columns, vector):
    out = {}
    for a, y in vector.items():
        for b, x in columns[a].items():
            out[b] = (out.get(b, 0)+x*y) % p
    return {a: x for a, x in out.items() if x}


def base_chart(twist, local, bound):
    # Rows are O(twist) and O(twist-2)[-1]. All exponents are written
    # in the coordinate t=X0/X1; the second chart uses t^(degree-b).
    # Keep exactly the window [-bound+twist, bound+twist] on the overlap.
    differential = {}
    degrees = {}
    for i in (0, 1):
        d = twist-2*i
        for exponent in range(-bound+twist, bound+twist+1):
            common = (0, i, 2, exponent)
            degrees[common] = i+1
            if exponent >= 0:
                left = (0, i, 0, exponent)
                degrees[left] = i
                differential[left] = {common: 1}
            if exponent <= d:
                right = (0, i, 1, exponent)
                degrees[right] = i
                differential[right] = {common: -1}
    # Positive normalized cochains of Z/3, shifted by one column.
    # Only d^1 is needed, since this piece starts in total degree 2.
    for i in (0, 1):
        for exponent in range(local):
            for a in (1, 2):
                name = (1, i, a, exponent)
                degrees[name] = i+2
                if i:
                    continue
                vector = {}
                for b, c in product((1, 2), repeat=2):
                    target = (1, i, 3+b*3+c, exponent)
                    degrees[target] = i+3
                    vector[target] = int(b == a)+int(c == a)-int((b+c) % 3 == a)
                differential[name] = vector
    return degrees, differential


def total(twist, local, width, obstruction, extra):
    degree, d = base_chart(twist, local, width)
    bases = [[] for _ in range(4)]
    for key, i in degree.items():
        for v in range(len(obstruction)):
            bases[i].append((key, 0, v))
        if i < 3:
            for v in range(1+extra):
                bases[i+1].append((key, 1, v))
    indices = [{x: u for u, x in enumerate(row)} for row in bases]
    maps = []
    for i in range(3):
        cols = []
        for key, j, v in bases[i]:
            col = {indices[i+1][(new, j, v)]: n % p
                   for new, n in d.get(key, {}).items() if n % p}
            if j == 0 and obstruction[v]:
                col[indices[i+1][(key, 1, 0)]] = ((-1)**i*obstruction[v]) % p
            cols.append(col)
        maps.append(cols)
    for i in (1, 2):
        assert all(not apply(maps[i], v) for v in maps[i-1])
    return bases, indices, maps


def absolute_cokernel(local, width, vector, extra):
    left, _, d = total(0, local, width, vector, extra)
    _, right_index, e = total(1, local, width, vector, extra)
    # Multiplication by X0 in the two trivializations. On the source
    # chart it raises the exponent, and on the local summand t^local=0.
    arrow = []
    for degree in range(4):
        cols = []
        for (kind, i, chart, n), j, v in left[degree]:
            if kind == 1 and n+1 == local:
                cols.append({})
            else:
                cols.append({right_index[degree][((kind, i, chart, n+1), j, v)]: 1})
        arrow.append(cols)
    for i in range(3):
        for j, col in enumerate(d[i]):
            assert apply(arrow[i+1], col) == apply(e[i], arrow[i][j])
    cycles = span_and_relations(d[2])[1]
    target_cycles = span_and_relations(e[2])[1]
    images = [apply(arrow[2], col) for col in cycles]
    return len(target_cycles)-span_and_relations(e[1]+images)[0]


def main():
    counts = [0, 0]
    for side, k in enumerate((1, 4)):
        for r in (1, 2):
            g = units(3, r)
            a = [b for b in g if b % 3 == 1]*k
            b = [c for c in g if c % 3 == 2]*k
            # H=j=1/3. Mesh r+1 below and r+2 above.
            needed = inversion(p, a, b)
            allowed = (2*3**(r+side))//3
            assert (needed <= allowed) == (side == 0)
            # In the permutation module coordinates must agree when the
            # mask fails. On the sign line the only passing vector is zero.
            for rep in ((1, -1), (1,)):
                vector = rep if needed > allowed else tuple(0 for _ in rep)
                for length, width, extra in product(range(1, 6), (3, 5, 7), (0, 1)):
                    answer = absolute_cokernel(length, width, vector, extra)
                    assert answer == len(rep)-side
                    counts[side] += 1
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    print("Cokernel tests, lower and upper witnesses", *main())
