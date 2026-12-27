"""Lattices, pullback cokernels and bounded tests in Sections 9–13."""
from itertools import product, combinations
from math import gcd, prod


def verify_matching():
    legs = (1, 2, 3, 4)
    sets = [frozenset(s) for k in range(5) for s in combinations(legs, k)]
    matchings = [((1, 2), (3, 4)), ((1, 3), (2, 4)), ((1, 4), (2, 3))]
    cases = arrows = 0
    for p, edges in product((2, 3, 5), matchings):
        generators = {}
        for S in sets:
            out = [0, 0]
            # Enumerate the actual nonzero coordinates of the transformed tensor.
            for a, bit0, bit1 in product(range(2), repeat=3):
                bits = {i: bit for edge, bit in zip(edges, (bit0, bit1)) for i in edge}
                v = p**(a + bit0 + bit1)
                for i in S:
                    if bits[i] == 0:
                        v *= p
                out[a] = gcd(out[a], v)
            generators[S] = out
            k = sum(bool(S.intersection(edge)) for edge in edges)
            assert out == [p**k, p**(k+1)]
            cases += 1
        for S, R in product(sets, repeat=2):
            if S <= R:
                assert all(b % a == 0 for a, b in zip(generators[S], generators[R]))
                arrows += 1
        recovered = [e for e in combinations(legs, 2)
                     if prod(generators[frozenset(e)]) // prod(generators[frozenset()]) == p**2]
        assert tuple(recovered) == edges
        if p == 2 and edges in matchings[:2]:
            coker_order = prod(generators[frozenset((1,2))]) // prod(generators[frozenset()])
            print("p=2, edges", edges, "cokernel order", coker_order)
    print("Matching checks:", cases, "lattices and", arrows, "inclusions")


unit = ((1, 0), (0, 1))
grid = unit + ((1, 1),)
positions = tuple(product(range(2), repeat=3))


def monomials(a):
    x, y, z = a
    return tuple(x[i] * y[j] * z[k] for i, j, k in positions)


def evaluate(t, coefficients):
    return sum(c * u for c, u in zip(t, coefficients))


def verify_generator_formula():
    # Test common divisors directly on a generating set of the restricted lattices.
    cases = 0
    for t in ((1, 2, -3, 2, 4, 0, 5, -7), (0,)*7 + (12,), (2,)*8):
        for pk in (2, 4, 9, 64):
            for a in product(grid + ((1, -2),), repeat=3):
                generators = [(v, (pk, 0), (0, pk)) for v in a]
                c = gcd(*(evaluate(t, monomials(w)) for w in product(*generators)))
                assert c > 0 and gcd(c, pk) == gcd(evaluate(t, monomials(a)), pk)
                cases += 1
    print("Truncated content checks:", cases)


def verify_finite_test():
    # All nonzero 2 x 2 x 2 tensors of height <= 1, with a fixed first sign.
    # B = 1, m = 2, M = 4, 2^6 > 2 M^2. Directions are reduced up to sign.
    M, pk = 4, 64
    primitive = tuple((i, j) for i, j in product(range(-M, M+1), repeat=2)
                      if gcd(i, j) == 1 and (i > 0 or (i == 0 and j > 0)))
    tests = set()
    for leg in range(3):
        choices = [grid] * 3
        choices[leg] = primitive
        tests.update(monomials(a) for a in product(*choices))
    tests = sorted(tests)
    seen = set()
    for t in product((-1, 0, 1), repeat=8):
        if next((x for x in t if x), 0) != 1:
            continue
        # The congruence is equivalent to the cohomological order test by the one-way test and primitive comparison.
        signature = bytes(evaluate(t, v) % pk == 0 for v in tests)
        assert signature not in seen, t
        seen.add(signature)
    assert len(seen) == (3**8 - 1)//2
    print("Height-one 2x2x2:", len(tests), "distinct tests;",
          len(seen), "distinct signatures modulo overall sign")


if __name__ == "__main__":
    verify_matching()
    verify_generator_formula()
    verify_finite_test()
