#!/usr/bin/env python3
"""Contraction lattices and normalized group cohomology in Part I.
Build the lattices directly from tensor entries and use a bar resolution."""
from collections import Counter, defaultdict
from itertools import product
from math import gcd, prod
from random import Random
from json import dumps


def check(condition, *data):
    if not condition:
        raise AssertionError(data)


def submasks(mask):
    a = mask
    while a:
        yield a
        a = (a - 1) & mask
    yield 0


def bits(mask):
    return tuple(j for j in range(mask.bit_length()) if mask >> j & 1)


def complexes(m):
    """All nonvoid abstract simplicial complexes on a fixed ground set."""
    n = 1 << m
    required = [sum(1 << (i ^ (1 << j)) for j in bits(i)) for i in range(n)]
    for code in range(1, 1 << n, 2):
        if all(code & w == w for i, w in enumerate(required) if (code >> i) & 1):
            yield frozenset(i for i in range(n) if (code >> i) & 1)


def tensor(m, K, N):
    """Return sparse entries (output basis index, input tuple, coefficient)."""
    U = tuple(i for i in range(1, 1 << m) if i not in K and
              all(i ^ (1 << j) in K for j in bits(i)))
    values = []
    for w in range(1 << len(U)):
        coord = tuple(tuple((w >> a) & 1 for a, F in enumerate(U) if F >> j & 1)
                      for j in range(m))
        coeff = N if U and w + 1 == 1 << len(U) else 1
        values.append((w, coord, coeff))
    return values


def projection(t, indices):
    return tuple(t[i] for i in indices)


def diagonal_image(entries, m, A):
    """Compute L_A for the sparse test tensors.

    Slice by external covectors. Check independence by disjoint coordinate
    support. Divide each primitive slice by its content except at the full
    input. Check that final basis contractions have at most one coordinate.
    """
    inside, outside = bits(A), bits(((1 << m) - 1) ^ A)
    columns, seen, support = defaultdict(dict), set(), set()
    outs = set()
    for out, inp, c in entries:
        outs.add(out)
        outer, key = projection(inp, outside), (out, projection(inp, inside))
        columns[outer][key] = columns[outer].get(key, 0) + c
    diagonal = defaultdict(int)
    for col in columns.values():
        content = gcd(*col.values()) if outside else 1
        line = tuple(sorted((k, c//content) for k, c in col.items()))
        if line in seen:
            continue
        check(support.isdisjoint(col), 'nondisjoint primitive slices')
        support.update(col)
        seen.add(line)
        local = defaultdict(dict)
        for (out, inner), c in col.items():
            check(c % content == 0)
            local[inner][out] = c // content
        for van in local.values():
            check(len(van) == 1, 'nondiagonal contraction', van)
            out, c = next(iter(van.items()))
            diagonal[out] = gcd(diagonal[out], c)
    check(outs == set(diagonal))
    return tuple(diagonal[j] for j in sorted(outs))


def verify_lattices():
    counts, images, contexts = {}, 0, 0
    for m in (2, 3, 4):
        Ks = list(complexes(m))
        counts[m] = len(Ks)
        for K in Ks:
            for N in (4, 6):
                entries = tensor(m, K, N)
                t = {a: diagonal_image(entries, m, a) for a in range(1, 1 << m)}
                for a, d in t.items():
                    check(d[:-1] == (1,) * (len(d) - 1))
                    check(d[-1] == (1 if a in K else N), 'lattice', m, K, N, a, d)
                    images += 1
                    for b in submasks(a):
                        if not b:
                            continue
                        check(all(x % y == 0 for x, y in zip(d, t[b])))
                        contexts += 1
    check(counts == {2: 5, 3: 19, 4: 167}, counts)
    return dict(complexes=counts, contraction_images=images, nested_tests=contexts)


def add(row, j, c):
    if c:
        r = row.get(j, 0) + c
        if r:
            row[j] = r
        elif j in row:
            del row[j]


def chain_condition(previous, current):
    for row in current:
        out = {}
        for i, v in row.items():
            for j, w in previous[i].items():
                add(out, j, v*w)
        check(not out, 'nonzero composite', out)


def image_log(rows, p, k):
    """Base-p logarithm of the image size of an integer matrix mod p**k.

    Eliminate unit pivots. After clearing their columns, divide the
    remaining p-divisible block by p and reduce the modulus accordingly.
    """
    if not k or not rows:
        return 0
    mod = p**k
    piv, order, pending = {}, {}, []

    def clear(r):
        while True:
            j = min((j for j in r if j in piv), key=order.get, default=None)
            if j is None:
                return r
            v = r[j]
            for h, x in piv[j].items():
                b = (r.get(h, 0) - v*x) % mod
                if b:
                    r[h] = b
                else:
                    r.pop(h, None)

    for row in rows:
        r = clear({j: v % mod for j, v in row.items() if v % mod})
        if not r:
            continue
        j = next((j for j in r if r[j] % p), None)
        if j is None:
            if k > 1:
                pending.append(r)
            continue
        inv = pow(r[j], -1, mod)
        order[j] = len(order)
        piv[j] = {i: v*inv % mod for i, v in r.items()}
    rem = []
    for row in pending:
        r = clear(row)
        check(all(v % p == 0 for v in r.values()))
        if r:
            rem.append({j: v//p for j, v in r.items()})
    return k * len(piv) + image_log(rem, p, k-1)


def verify_image_algorithm():
    gen = Random(140254)
    checked = 0
    for p, k in [(2, 1), (2, 2), (2, 3), (3, 2)]:
        q = p**k
        for _ in range(40):
            h, w = gen.randrange(1, 5), gen.randrange(1, 4)
            rows = [{j: gen.randint(-q, q) for j in range(w)} for i in range(h)]
            actual = {tuple(sum(v[j]*c for j, c in row.items()) % q for row in rows)
                      for v in product(range(q), repeat=w)}
            check(p ** image_log(rows, p, k) == len(actual), 'image', rows)
            checked += 1
    return checked


def reduced(K, p, k, bound):
    """Augmented simplicial cochains, indexed by degree starting at -1."""
    sizes, ranks, prev = {}, {-2: 0}, []
    for n in range(-1, bound+1):
        src = {a: j for j, a in enumerate(sorted(a for a in K if bin(a).count('1') == n+1))}
        matrix = []
        for b in sorted(a for a in K if bin(a).count('1') == n+2):
            row = {src[b ^ (1 << bit)]: (-1)**i for i, bit in enumerate(bits(b))}
            matrix.append(row)
        if n > -1:
            chain_condition(prev, matrix)
        ranks[n] = image_log(matrix, p, k)
        sizes[n] = k*len(src) - ranks[n] - ranks[n-1]
        prev = matrix
    return sizes


def basis(total, active, q):
    for a in active:
        b = total - bin(a).count('1') + 1
        if b >= 1:
            for args in product(range(1, q), repeat=b):
                yield a, args


def differential(source, target, q):
    """Rows of the true normalized Cech-bar differential over Z."""
    indexed = {x: j for j, x in enumerate(source)}
    matrix = []
    for A, g in target:
        row = {}
        for j, t in enumerate(bits(A)):
            pos = (A ^ (1 << t), g)
            if pos in indexed:
                add(row, indexed[pos], (-1)**j)
        if len(g) >= 2:
            sign = (-1)**(bin(A).count('1')-1)
            add(row, indexed[A, g[1:]], sign)
            for j in range(1, len(g)):
                r = (g[j-1]+g[j]) % q
                if r:
                    v = g[:j-1] + (r,) + g[j+1:]
                    add(row, indexed[A, v], sign*(-1)**j)
            add(row, indexed[A, g[:-1]], sign*(-1)**len(g))
        matrix.append(row)
    return matrix


def projective_plane():
    facets = ('123', '124', '135', '146', '156', '236', '245', '256', '345', '346')
    K = frozenset(a for u in facets for a in submasks(sum(1 << (int(i)-1) for i in u)))
    faces = [a for a in K if bin(a).count('1') == 3]
    edges = [a for a in K if bin(a).count('1') == 2]
    check(len(faces) == 10 and len(edges) == 15)
    check(all(sum(t & e == e for t in faces) == 2 for e in edges))
    for p,k in [(2,1),(2,2),(2,3),(3,1)]:
        red = reduced(K,p,k,5)
        check(red[1] == red[2] == (1 if p==2 else 0), 'projective plane', red)
    return K


def verify_cohomology():
    tests = Counter()
    for m in (2, 3, 4, 6):
        Ks = list(complexes(m)) if m < 6 else [projective_plane()]
        for K in Ks:
            for p, e, bound in ((2, 1, 6), (3, 1, 5), (2, 2, 4)):
                if m == 4 and e == 2 and len(K) not in (1, 4, 7, 11, 15, 16):
                    continue
                if m == 6:
                    bound = 5 if e == 2 else 6
                    tests['projective_plane_cases'] += 1
                q = p**e
                entries = tensor(m, K, q)
                # Use the actual images to decide which rows occur.
                active = tuple(a for a in range(1, 1 << m)
                               if prod(diagonal_image(entries, m, a)) > 1)
                red = reduced(K, p, e, bound+2)
                previous, source = [], list(basis(1, active, q))
                old_im, tors = Counter(), Counter()
                for n in range(1, bound+1):
                    target = list(basis(n+1, active, q))
                    matrix = differential(source, target, q)
                    if n >= 2:
                        chain_condition(previous, matrix)
                        tests['integral_zero_composites'] += 1
                    for k in (e, e+1):
                        new_im = image_log(matrix, p, k)
                        level = k*len(source) - new_im - old_im[k]
                        if k == e:
                            rhs = sum(red.get(n-b-1, 0) for b in range(1, n+1))
                            check(level == rhs, 'constant coefficients', K, q, n, level, rhs)
                            tests['constant_coefficient_orders'] += 1
                        # H^1 over Z is zero for finite stabilizers here.
                        # Universal coefficients on the positive free complex:
                        # log |H^n mod p^k| = log |H^n[p^k]| + log |H^(n+1)[p^k]|.
                        nxt = level - tors[k]
                        rhs = sum(red.get(n-2*b, 0) for b in range(1, n+2))
                        check(nxt == rhs, 'integral coefficients', K, q, n+1, k, nxt, rhs)
                        tests['integral_torsion_orders'] += 1
                        old_im[k], tors[k] = new_im, nxt
                    previous, source = matrix, target
                tests['complex_modulus_pairs'] += 1
    return dict(tests)


if __name__ == '__main__':
    print(dumps(dict(lattices=verify_lattices(),
                     direct_enumeration=verify_image_algorithm(),
                     cohomology=verify_cohomology()), indent=2, sort_keys=True))
