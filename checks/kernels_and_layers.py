#!/usr/bin/env python3
"""Pure zeros, omitted tests and annihilator quotients in Sections 12, 13 and 17.
The finite rings model the layers of the error ideal."""
from itertools import product, combinations_with_replacement
from functools import lru_cache
from math import comb, gcd, prod
import json


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def pure(columns):
    return tuple(prod(w) for w in product(*columns))


def columns_for_basis(shape):
    return [[tuple(int(a == b) for b in range(n)) for a in range(n)] for n in shape]


def triangular(shape, A, pivot, q):
    """Construct the sparse zeros and check a unitriangular matrix directly."""
    indices = list(product(*(range(n) for n in shape)))
    slots = columns_for_basis(shape)
    o = indices[pivot]
    origins = [c[i] for c, i in zip(slots, o)]
    changes = [tuple(i for i in range(len(o)) if o[i] != b[i]) for b in indices]
    order = sorted(range(len(A)), key=lambda r: len(changes[r]))
    assert order[0] == pivot and gcd(A[pivot], q) == 1
    rows = [pure(origins)]
    for r in order[1:]:
        b = indices[r]
        i, *other = changes[r]
        trial = [c[u] for c, u in zip(slots, b)]
        for mask in product((0, 1), repeat=len(other)):
            for h, bit in zip(other, mask):
                trial[h] = tuple(v + bit*w for v, w in zip(slots[h][b[h]], origins[h]))
            trial[i] = origins[i]
            unit = dot(A, pure(trial)) % q
            if gcd(unit, q) != 1:
                continue
            trial[i] = slots[i][b[i]]
            coeff = dot(A, pure(trial))*pow(unit, -1, q) % q
            trial[i] = tuple((v-coeff*w) % q for v, w in zip(trial[i], origins[i]))
            z = pure(trial)
            assert dot(z, A) % q == 0 and z[r] == 1
            assert all(u == r or not z[u] or len(changes[u]) < len(changes[r])
                       for u in range(len(indices)))
            rows.append(z)
            break
        else:
            raise AssertionError('no admissible row')
    # Removing any one of these tests permits a primitive false positive.
    # Solve directly for the dual vector to each omitted row.
    prime = 2 if q in (2, 4) else 3
    for omit in range(1, len(rows)):
        C = [0]*len(A)
        for j, r in enumerate(order):
            C[r] = (int(j == omit)-dot(C, rows[j])) % prime
        Z = tuple((a+(q//prime)*c) % q for a, c in zip(A, C))
        assert Z[pivot] == A[pivot]
        assert all((dot(Z, rows[j]) % q != 0) == (j == omit)
                   for j in range(1, len(rows)))
        assert all(tuple(t*a % q for a in A) != Z for t in range(q))
    return rows[1:]


def zero_tables(q, shape):
    d = prod(shape)
    universe = list(product(range(q), repeat=d))
    pairs = pivots = negatives = positives = sources = 0
    for A in universe:
        choices = [i for i, a in enumerate(A) if gcd(a, q) == 1]
        if not choices:
            continue
        sources += 1
        for r in choices:
            rows = triangular(shape, A, r, q)
            pivots += 1
            negatives += len(rows)
            if r != choices[0]:
                continue
            # Candidate forms include all nonprimitive and zero candidates.
            span = {tuple(c*a % q for a in A) for c in range(q)}
            for Z in universe:
                passes = all(dot(row, Z) % q == 0 for row in rows)
                assert passes == (Z in span)
                positives += int(passes)
                pairs += 1
    return dict(modulus=q, shape=shape, sources=sources, pivots=pivots,
                candidate_pairs=pairs, accepted=positives, omitted_test_witnesses=negatives)


def gaussian_reduce(x, y, depth):
    """Residue modulo (1+i)^depth by successive division with digits 0 and 1."""
    value = 0
    for k in range(depth):
        r = (x-y) % 2
        x -= r
        assert (x-y) % 2 == 0
        value += r << k
        x, y = (x+y)//2, (y-x)//2
    return value


def ramified(depth):
    # Enumerate old sources by ordinary integers and new candidates by
    # Gaussian digits. Multiplication by an old integer is repeated addition.
    m = 2**((depth+1)//2)
    card = 2**depth
    digits = []
    for b in range(card):
        x = y = 0
        for k in reversed(range(depth)):
            x, y = x-y+((b >> k) & 1), x+y
        assert gaussian_reduce(x, y, depth) == b
        digits.append((x, y))
    times = [[gaussian_reduce(a*x, a*y, depth) for x, y in digits] for a in range(m)]
    plus = [[gaussian_reduce(x+u, y+v, depth) for u, v in digits] for x, y in digits]
    evaluations = {}
    candidates = list(product(range(card), repeat=4))
    for r in product(range(m), repeat=4):
        if not any(r):
            continue
        # Cache only the sparse rows actually used below.
        evaluations[r] = None

    def vanishing_set(row):
        if evaluations[row] is None:
            table = [times[x] for x in row]
            alpha, beta, gamma, delta = table
            evaluations[row] = {idx for idx, (a, b, c, d) in enumerate(candidates)
                                if plus[plus[alpha[a]][beta[b]]][plus[gamma[c]][delta[d]]] == 0}
        return evaluations[row]

    pairs = yes = 0
    for A in product(range(m), repeat=4):
        if not any(a % 2 for a in A):
            continue
        pivot = next(i for i, a in enumerate(A) if a % 2)
        rows = triangular((2, 2), A, pivot, m)
        accepted = set.intersection(*(vanishing_set(tuple(x % m for x in z)) for z in rows))
        span = {tuple(times[a][c] for a in A) for c in range(card)}
        assert {candidates[i] for i in accepted} == span
        pairs += len(candidates)
        yes += len(accepted)
    if depth == 2:
        # R/(1+i) has two elements, its dual tensored with R is R/2R.
        # The two actions on the latter have kernels of 4 and 2 elements.
        assert len(digits) == 4
        assert sum(gaussian_reduce(x-y, x+y, 2) == 0 for x, y in digits) == 2
        assert all((x*y % 2 == 0) == (gaussian_reduce(x*y, x*y, 2) == 0)
                   for x, y in product(range(6), repeat=2))
        assert gaussian_reduce(1, 1, 2) and not gaussian_reduce(0, 2, 2)
    return dict(new_depth=depth, old_modulus=m, candidate_pairs=pairs, accepted=yes)


def truncated(p, degrees):
    """Find all ideals generated by up to two radical elements, then take
    powers, exact annihilators, quotient classes and trace-pairing kernels.
    """
    mons = list(product(*(range(n) for n in degrees)))
    d = len(mons)
    vectors = list(product(range(p), repeat=d))
    nils = [u for u in vectors if not u[0]]
    z = vectors[0]
    full = frozenset(vectors)
    zero = frozenset([z])
    table = [[mons.index(r) if all(x < n for x, n in zip(r, degrees)) else None
              for v in mons for r in [tuple(a+b for a, b in zip(u, v))]]
             for u in mons]

    @lru_cache(None)
    def mul(x, y):
        t = [0]*d
        for i, a in enumerate(x):
            for j, b in enumerate(y):
                k = table[i][j]
                if k is not None:
                    t[k] += a*b
        return tuple(a % p for a in t)

    def generate(xs):
        pool = {z}
        for x in xs:
            if x in pool:
                continue
            pool |= {tuple((v+c*w) % p for v, w in zip(y, x))
                     for c in range(1, p) for y in pool}
        return frozenset(pool)

    def ideal_product(a, b):
        return generate(mul(x, y) for x in a for y in b)

    def ann(a):
        return frozenset(x for x in vectors if all(mul(x, y) == z for y in a))

    def dim(a):
        return next(i for i in range(d+1) if p**i == len(a))

    ideals = {ideal_product(full, (u, v)) for u, v in combinations_with_replacement(nils, 2)}
    assert ann(full) == zero
    principal = {ideal_product(full, (u,)) for u in nils}
    assert principal <= ideals
    layers = tested = dropped = 0
    budget_cases = 0
    for J in ideals:
        power = full
        j = 0
        dims = []
        while power != zero:
            assert j < 1+sum(n-1 for n in degrees)
            annihilator = ann(power)
            qdim = d-dim(annihilator)
            assert qdim == dim(power)
            assert ann(annihilator) == power
            # Coefficient of the top monomial is a Frobenius pairing.
            # The common nullspace must agree with the full annihilator.
            trace_zero = {x for x in vectors if all(mul(x, e)[-1] == 0 for e in power)}
            assert trace_zero == annihilator
            # Test the choice of lift in C_j after a product of two other tags.
            def reduction(v):
                return min(tuple((a+b) % p for a, b in zip(v, u)) for u in annihilator)
            representatives = {v: reduction(v) for v in vectors}
            assert len(set(representatives.values())) == p**qdim
            for x, y in product(vectors, repeat=2):
                delta = tuple((a-b) % p for a, b in zip(
                    mul(x, y), reduction(mul(representatives[x], representatives[y]))))
                assert delta in annihilator
                tested += 1
            dims.append(qdim)
            if len(degrees) == 1:
                h = d-dim(J)
                assert qdim == d-h*j
            power = ideal_product(power, J)
            j += 1
            layers += 1
        for n, r, s in product(range(1, 8), (1, 2, 5), (2, 3, 4)):
            rank_budget = sum(comb(n, j)*r**j*((s-1)*(b-1)+1
                            if len(degrees) == 1 else b**(s-1)) for j, b in enumerate(dims))
            crude = d**(s-1)*sum(comb(n, j)*r**j for j in range(1+sum(a-1 for a in degrees)))
            assert rank_budget <= crude
            dropped += int(rank_budget < crude)
            budget_cases += 1
    return dict(p=p, degrees=degrees, ideals=len(ideals), nonprincipal=len(ideals-principal),
                nonzero_layers=layers, quotient_products=tested,
                budget_cases=budget_cases, strict_drops=dropped)


def interpolation(p, polynomial, max_size):
    """Test the rank decomposition on basis tuples in two finite fields.
    'polynomial' lists the low coefficients of a monic irreducible."""
    h = len(polynomial)
    q = p**h
    digits = [tuple((a//(p**i)) % p for i in range(h)) for a in range(q)]

    def encode(u):
        return sum((t % p)*p**i for i, t in enumerate(u))

    @lru_cache(None)
    def add(a, b):
        return encode(x+y for x, y in zip(digits[a], digits[b]))

    def neg(a):
        return encode(-t for t in digits[a])

    @lru_cache(None)
    def mul(a, b):
        r = [0]*(2*h-1)
        for i, x in enumerate(digits[a]):
            for j, y in enumerate(digits[b]):
                r[i+j] += x*y
        for j in range(2*h-2, h-1, -1):
            for i, z in enumerate(polynomial):
                r[i+j-h] -= r[j]*z
        return encode(r[:h])

    def power(t, j):
        x = 1
        for _ in range(j):
            x = mul(x, t)
        return x

    inv = {i: next(j for j in range(1, q) if mul(i, j) == 1) for i in range(1, q)}
    cases = tuples = 0
    for size, s in product(range(1, max_size+1), (2, 3, 4)):
        r = (s-1)*(size-1)+1
        assert r <= q
        basis = []
        for x in range(r):
            denom = 1
            u = [1]
            for y in range(r):
                if y == x:
                    continue
                denom = mul(denom, add(x, neg(y)))
                u = [add(a, mul(neg(y), b)) for a, b in zip([0]+u, u+[0])]
            basis.append([mul(c, inv[denom]) for c in u[:size]])
        for word in product(range(size), repeat=s-1):
            reconstructed = [0]*size
            for x, u in enumerate(basis):
                value = 1
                for a in word:
                    value = mul(value, power(x, a))
                reconstructed = [add(v, mul(value, c)) for v, c in zip(reconstructed, u)]
            assert reconstructed == [int(j == sum(word)) for j in range(size)]
            tuples += 1
        cases += 1
    return dict(field_order=q, cases=cases, basis_tuples=tuples)


def main():
    if not __debug__:
        raise SystemExit('Run without optimization.')
    results = dict(
        sparse=[zero_tables(q, shape) for q, shape in
                [(2, (1, 1)), (2, (2, 2)), (3, (2, 2)), (4, (2, 2)),
                 (2, (2, 2, 2)), (2, (1, 2, 3))]],
        gaussian=[ramified(j) for j in range(1, 4)],
        annihilators=[truncated(p, ds) for p, ds in
                       [(2, (2,)), (3, (3,)), (2, (4,)), (2, (2, 2))]],
        interpolation=[interpolation(2, (1, 1, 0, 0), 4),
                       interpolation(3, (1, 0), 3)])
    print(json.dumps(results, sort_keys=True, indent=2))


if __name__ == '__main__':
    main()
