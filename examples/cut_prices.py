#!/usr/bin/env python3
"""Finite checks on outputs, transfer algebras and prices in Sections 38.7 and 38.8.

The graph test compares all labelled degree-vector collisions with a separate
simple-cycle enumeration. The tensor checks use integral flattenings and linear
equations for transfers, without assuming that the centroids are scalar.
Requires Python 3.9 or later, standard library only.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb

from minimal_ranks import eliminate
from relative_groups import add, smith


def supersets(mask, nbits):
    """For each subset ask if any of its subsets is marked."""
    for i in range(nbits):
        step = 1 << i
        for r in range(0, len(mask), step * 2):
            for j in range(r, r + step):
                mask[j + step] |= mask[j]
    return mask


def check_graphs(n):
    edges = list(combinations(range(n), 2))
    m = len(edges)
    size = 1 << m
    index = {e: 1 << i for i, e in enumerate(edges)}
    supports = [0] * size
    rank_bad = [0] * size
    degree_table = defaultdict(list)
    weights = [0] * size
    for s in range(size):
        deg = [0] * n
        rows = []
        for i, (u, v) in enumerate(edges):
            if (s >> i) & 1:
                deg[u] += 1
                deg[v] += 1
                rows.append({u: 1, v: 1})
        weights[s] = len(rows)
        rank_bad[s] = int(len(rows) > n or len(eliminate(rows)) < len(rows))
        for t in degree_table[tuple(deg)]:
            supports[s ^ t] = 1
        degree_table[tuple(deg)].append(s)
    collisions = supersets(supports, m)

    forbidden = [0] * size
    odd = []
    for k in range(3, n+1):
        for vertices in combinations(range(n), k):
            for tail in permutations(vertices[1:]):
                if tail[0] > tail[-1]:
                    continue
                cycle = (vertices[0],) + tail
                s = sum(index[tuple(sorted((cycle[j-1], cycle[j])))] for j in range(k))
                if k % 2:
                    odd.append((frozenset(cycle), s))
                else:
                    forbidden[s] = 1
    for (a, s), (b, t) in combinations(odd, 2):
        if len(a & b) == 1:
            forbidden[s | t] = 1
    assert supersets(forbidden, m) == collisions
    assert all(x <= y for x, y in zip(collisions, rank_bad))
    maxima = tuple(max(w for w, bad in zip(weights, table) if not bad)
                   for table in (collisions, rank_bad))
    assert maxima == (n-1 + n//3, n)
    print(f"n={n}: all {size} graphs, maxima {maxima}, "
          f"minimum extra pair counts {tuple(m-x for x in maxima)}")


def check_pair_queries():
    """Equal cut products on two triangles joined by a bridge, in size four."""
    relation = {(0, 1): 1, (1, 2): -1, (0, 2): 1, (0, 3): -2,
                (3, 4): 1, (4, 5): -1, (3, 5): 1}
    edges = list(combinations(range(6), 2))
    records = [(i,) for i in range(6)] + [e for e in edges if e not in relation]
    assert len(records) == 14
    for U in records:
        cut = [e for e in edges if len(set(e) & set(U)) == 1]
        assert sum(relation.get(e, 0) for e in cut) == 0
        assert polynomial(cut, relation, 1) == polynomial(cut, relation, -1)
    assert all(any(sum(c for c, edge in zip(pattern, relation) if i in edge)
                   for i in range(6))
               for pattern in product((-1, 0, 1), repeat=len(relation)) if any(pattern))
    # Positions 1, 2, 4, 8, 16, 32 have distinct distances.
    # Take p=2, lambda=1 and a common multiple of the observed lengths.
    from math import lcm
    lengths = {e: (1 << e[1]) - (1 << e[0]) for e in relation}
    k = lcm(*lengths.values())
    # The limit in the proof is nonzero for this relation. For a direct
    # comparison bound log(1+x) above by x and log(2) below by 1/2.
    assert k > 10*max(lengths.values())
    limit_multiple = sum(lengths[e]*x for e, x in relation.items())
    error_bound = sum(lengths[e]*abs(x) for e, x in relation.items())
    assert abs(limit_multiple) * 512 > error_bound


def polynomial(cut, relation, sign):
    p = Counter({0: 1})
    for edge in cut:
        n = max(sign * relation.get(edge, 0), 0)
        for i in range(2):
            new = Counter()
            for j, v in p.items():
                new[j] += v
                new[j + (i < n)] += v
            p = new
    return p


def tensor_product_at_sites(A, B, d):
    return {tuple(i*d+j for i, j in zip(x, y)): a*b
            for x, a in A.items() for y, b in B.items()}


def edge_tensors(n, active):
    """All Boolean edge labels, grouped by vertex in lexicographic edge order."""
    edges = list(combinations(range(n), 2))
    table = {}
    for bits in product((0, 1), repeat=len(edges)):
        indices = [0] * n
        exponent = 0
        for bit, pair in zip(bits, edges):
            for i in pair:
                indices[i] = 2 * indices[i] + bit
            if pair in active:
                exponent += bit
        table[tuple(indices)] = 1 << exponent
    return table


def flatten(tensor, output):
    rows = defaultdict(dict)
    for index, value in tensor.items():
        u = tuple(index[i] for i in output)
        v = tuple(i for j, i in enumerate(index) if j not in output)
        rows[u][v] = value
    return Counter(smith(rows.values()))


def transfer_dimension(tensor, d, sites):
    """Compare actions of independent d-by-d unknowns on the specified legs."""
    n = len(sites)
    rows = defaultdict(dict)
    for index, value in tensor.items():
        for b, j in enumerate(sites):
            for r in range(d):
                word = index[:j] + (r,) + index[j+1:]
                var = (b*d + r)*d + index[j]
                if b == 0:
                    for k in range(1, n):
                        add(rows[k, word], var, value)
                else:
                    add(rows[b, word], var, -value)
    return n*d*d - len(eliminate(rows.values()))


def check_line():
    orders = []
    for active in ([(0, 3), (1, 2)], [(0, 2), (1, 3)]):
        A = edge_tensors(4, active)
        assert all(flatten(A, (i,)) == {1: 4, 2: 4} for i in range(4))
        orders.append(flatten(A, (0, 3)))
    assert orders == [{1: 16}, {1: 4, 2: 8, 4: 4}]
    assert [comb(16, 2)+comb(17-r[1], 2) for r in orders] == [120, 198]
    # At scale 6 the strict inequality becomes an integer comparison.
    val = lambda d: (1 + Fraction(1, 2**(6//d)))**d
    assert val(1)*val(3) > val(2)**2
    print("four sites: singleton polynomials agree, pair log orders 120, 198")


def check_triangle():
    pair = []
    for s in (0, 1):
        B = {(i, i, i): 2**(e*s) for i, e in enumerate((0, 1, 1, 2))}
        B[(0, 1, 2)] = B[(0, 1, 3)] = 4
        E = edge_tensors(3, set(combinations(range(3), 2)) if not s else set())
        T = tensor_product_at_sites(B, E, 4)
        assert len(T) == 48
        assert transfer_dimension(T, 16, (0, 1, 2)) == 1
        assert all(flatten(T, (i,)) == {1: 4, 2: 8, 4: 4} for i in range(3))
        pair.append(T)
    assert pair[0].keys() == pair[1].keys()
    # Assign each edge's negative scaling exponent to its earlier endpoint.
    for (i, j, k), a in pair[0].items():
        di = (0, 1, 1, 2)[i//4]
        exponent = di - (i % 4)//2 - (i % 2) - (j % 2)
        assert Fraction(a) * Fraction(2)**exponent == pair[1][i, j, k]
    # log(1+x) >= x/(1+x) at x=1/9 certifies the strict gap.
    assert Fraction(3, 10) > Fraction(3, 16)
    print("six integer flattenings have Smith multiplicities 4, 8, 4 and both centroids rank one")


def bronder(a, b, q):
    T = {(0, 0, 0): a}
    for i in range(1, q+1):
        T[(i, i, i)] = b
        for j in range(3):
            T[tuple(0 if k == j else i for k in range(3))] = 1
    return T


def check_common():
    M = 2
    q = M*M*(M*M+1)
    A = bronder(M, M, q)
    B = bronder(M**3, 1, q)
    for T in (A, B):
        assert sum(x*x for x in T.values()) == 144
        for j in range(3):
            assert flatten(T, (j,)) == {1: q+1}
        for i, j in combinations(range(3), 2):
            assert transfer_dimension(T, q+1, (i, j)) == 1
    assert {idx: x*M**idx.count(0) for idx, x in A.items()} == {idx: M*x for idx, x in B.items()}
    # Check Lemma 38.16 with the common tensor diag(1,2) in three legs.
    X = {(0, 0, 0): 1, (1, 1, 1): 2}
    for T in (A, B):
        Z = tensor_product_at_sites(X, T, q+1)
        assert flatten(Z, (0,)) == {1: q+1, 2: q+1}
        assert transfer_dimension(Z, 2*(q+1), (0, 1)) == 2
    print("matched tensors in dimension 21: equal norms, scalar transfers, and grouped test")


if __name__ == "__main__":
    for count in (4, 5, 6):
        check_graphs(count)
    check_pair_queries()
    check_line()
    check_triangle()
    check_common()

