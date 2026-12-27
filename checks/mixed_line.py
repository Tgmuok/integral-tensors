#!/usr/bin/env python3
"""Direct normal forms of mixed tensors and inverse costs for two labels.

The normal form routine uses the full cyclotomic product in F_p[t,u].
It does not use the coordinate change or the digit-set calculation.
"""
from fractions import Fraction
from math import comb
from jets import inversion, units


def normal_forms(p, height_digits, mesh, multiplicity):
    # Write N=p^(D+mesh-1), L=(p-1)N.  Work modulo t^L.
    # A nonzero t^a*u^i is stored at key (i,a) in a sparse dict.
    n = p ** (height_digits+mesh-1)
    length = (p-1)*n

    def accumulate(f, i, a, v):
        if a < length:
            value = (v+f.get((i, a), 0)) % p
            if value:
                f[(i, a)] = value
            else:
                f.pop((i, a), None)

    # F = product of (u - ((1+t)^a-1))^multiplicity.  All terms
    # are computed before taking remainders, including the noninitial terms.
    f = {(0, 0): 1}
    degree = 0
    for label in units(p, mesh):
        root = [(j, comb(label, j) % p) for j in range(1, label+1)
                if comb(label, j) % p]
        for _ in range(multiplicity):
            g = {}
            for (i, a), v in f.items():
                accumulate(g, i+1, a, v)
                for j, b in root:
                    accumulate(g, i, a+j, -v*b)
            f = g
            degree += 1
    assert f.pop((degree, 0)) == 1 and degree < length
    assert all(i < degree and a+i >= degree for i, a in f)

    # Consecutive monic remainders of u^b.  At b=c*N the monomial
    # under test is t^((p-1-c)*N)*u^(c*N) times t^(budget*L).
    remainder = {(0, 0): 1}
    orders = {}
    for b in range(1, length+1):
        new = {}
        for (i, a), v in remainder.items():
            if i+1 < degree:
                accumulate(new, i+1, a, v)
            else:
                for (i0, a0), z in f.items():
                    accumulate(new, i0, a+a0, -v*z)
        remainder = new
        if b % n == 0 and b < length:
            order = min((a for i, a in remainder), default=length)
            orders[b//n] = Fraction(max(0, b-order), length)
    # The other endpoint vanishes in the same quotient.
    assert not remainder
    return orders


def digit_cut(p, c, d, k):
    # Independent enumeration of words of length d in the allowed alphabet.
    indices = [0]
    for _ in range(d):
        indices = [x*p+i for x in indices for i in range(c+1)]
    return (max(x for x in indices if x < k)+Fraction(c, p-1))/p**d


def nilpotence_degree(p, k):
    # Multiply by x-y in (F_p[x,y]/(x^k,y^k)) one step at a time.
    f, n = {(0, 0): 1}, 0
    while f:
        g = {}
        for (x, y), v in f.items():
            if x+1 < k:
                g[(x+1, y)] = (g.get((x+1, y), 0)+v) % p
            if y+1 < k:
                g[(x, y+1)] = (g.get((x, y+1), 0)-v) % p
        f = {a: v for a, v in g.items() if v}
        n += 1
    return n


def test():
    layers = words = 0
    for p in (3, 5, 7):
        for d in range(1, 5):
            for mesh in (1, 2, 3):
                if (p-1)*p**(d+mesh-1) > 120:
                    continue
                for k in range(1, p**d):
                    result = normal_forms(p, d, mesh, k)
                    assert set(result) == set(range(1, p-1))
                    layers += 1
                    for c, value in result.items():
                        expected = digit_cut(p, c, d, k)
                        assert value == expected, (p, c, d, mesh, k, value, expected)
                        words += 1
                        if p == 3:
                            assert value == Fraction(nilpotence_degree(p, k), 2*p**d)
    comparisons = 0
    for p, m in ((2, 2), (3, 1)):
        for extra in (0, 1, 2):
            group = units(p, m+extra)
            for k in range(1, 1+18//(p**extra)):
                inside = [a for a in group if a % (p**m) == 1]*k
                outside = [a for a in group if a % (p**m) != 1]*k
                length = inversion(p, inside, outside)
                assert length == p**(m+extra-1)*nilpotence_degree(p, k)
                comparisons += 1
    print("Mixed tensors:", layers, "full products,", words, "orders")
    print("Two-label inverse and nilpotence comparisons:", comparisons)
    for d, k in ((1, 1), (2, 3), (2, 4), (3, 9), (3, 10)):
        print("p=3, height", Fraction(k, 3**d), "cost", normal_forms(3, d, 1, k)[1])


if __name__ == "__main__":
    test()

