#!/usr/bin/env python3
"""Solve the transfer equations over Q for small integral realizations.

Elimination treats the output operator and a separate unknown input operator
as a system of linear equations. It uses no formula for their dimensions.
"""
from itertools import product
from math import gcd
from random import Random

from relative_groups import add, smith


def eliminate(rows):
    """Primitive integer row reduction, with smallest column first."""
    pivots = {}
    for vec in rows:
        row = dict(vec)
        while row:
            j = min(row)
            if j not in pivots:
                if row[j] < 0:
                    row = {k: -x for k, x in row.items()}
                g = gcd(*row.values())
                pivots[j] = {k: x//g for k, x in row.items()}
                break
            u = pivots[j]
            y, z = row[j], u[j]
            if z != 1:
                row = {k: z*x for k, x in row.items()}
            for k, x in u.items():
                add(row, k, -y*x)
    return pivots


def slices(b, m):
    # Find a simultaneous integer specialization by testing the actual ranks.
    random = Random(174 + b*m)
    for _ in range(30):
        B = {word: (sum(word) % b, 1 if not any(word[1:]) else random.randint(1, 17))
             for word in product(range(b), repeat=m)}
        for i in range(m):
            matrix = [{} for _ in range(b*b)]
            for word, (out, val) in B.items():
                matrix[b*word[i]+out][word[:i]+word[i+1:]] = val
            if len(eliminate(matrix)) != b*b:
                break
        else:
            return B
    raise AssertionError('slice ranks')


def entries(B, b, lattices):
    """Yield nonzero integral tensor output vectors at input basis tuples."""
    for word, (v, c) in B.items():
        yield word, {v: c}
        for i, mats in enumerate(lattices):
            for h, mat in enumerate(mats, 1):
                y = {b+u: c*x for (u, w), x in mat.items() if v == w}
                if y:
                    yield (word[:i]+(word[i]+h*b,)+word[i+1:]), y


def constraints(table, i, d, r):
    # Solve A M = M P for the r x d matrices M produced by fixing
    # all arguments except i. First d^2 columns are the variables of P.
    matrices = {}
    for word, out in table:
        key = word[:i]+word[i+1:]
        matrices.setdefault(key, {})[word[i]] = out

    def rows():
        for M in matrices.values():
            by_row = [{} for _ in range(r)]
            for k, col in M.items():
                for y, val in col.items():
                    by_row[y][k] = val
            for y in range(r):
                for j in range(d):
                    row = {d*d+y*r+v: c for v, c in M.get(j, {}).items()}
                    for k, c in by_row[y].items():
                        row[d*k+j] = -c
                    if row:
                        yield row
    pivots = eliminate(rows())
    assert all(i in pivots for i in range(d*d))  # concise at this input
    # All inputs share the SAME r^2 output variables even when their
    # respective unknown input operators have different dimensions.
    return [{col-d*d: x for col, x in v.items()}
            for k, v in pivots.items() if k >= d*d]


def check(name, a, b, lattices, expected):
    m = len(lattices)
    r = a+b
    table = list(entries(slices(b, m), b, lattices))
    assert smith([v for _, v in table]) == [1]*r  # integral output image
    systems = [constraints(table, i, b*(1+len(L)), r) for i, L in enumerate(lattices)]
    dims = {mask: r*r - len(eliminate(row for i, system in enumerate(systems)
                                       if (mask >> i) & 1 for row in system))
            for mask in range(1, 2**m)}
    assert dims[2**m-1] == 1  # centroid over Q
    closures = set()
    for mask in dims:
        observed = sum(1 << i for i in range(m) if dims[mask] == dims[mask | (1 << i)])
        assert expected(mask) == observed, (name, mask, expected(mask), observed)
        closures.add(observed)
    print(name, ':', len(dims), 'tests,', len(closures), 'closed experiments, output rank', r)


def cube(n, a, b):
    vertices = list(product((0, 1), repeat=n))
    positions = list(product(range(a), range(b)))
    lattices = [[{positions[2*i+bit]: 1} for i, bit in enumerate(v)] for v in vertices]

    def closure(mask):
        S = [v for i, v in enumerate(vertices) if (mask >> i) & 1]
        return sum(1 << j for j, v in enumerate(vertices)
                   if all(any(w[k] == v[k] for w in S) for k in range(n)))
    check('cube '+str(n), a, b, lattices, closure)


def run():
    for n, a, b in [(1, 2, 1), (2, 2, 2), (3, 3, 2)]:
        cube(n, a, b)
    # Three incomparable minimal elements in a two-dimensional representation.
    rays = [[{(0, 0): 1}], [{(1, 0): 1}], [{(0, 0): 2, (1, 0): 3}]]
    check('three rays', 2, 1, rays, lambda mask: mask if mask in (1,2,4) else 7)
    # Chain of four elements. The input for the top sees no lower blocks.
    units = [{(0,0): 1}, {(0,1): 1}, {(1,0): 1}]
    check('chain', 2, 2, [units[i:] for i in range(4)],
          lambda mask: (1 << mask.bit_length())-1)


if __name__ == '__main__':
    run()
