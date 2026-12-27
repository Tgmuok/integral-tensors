#!/usr/bin/env python3
"""Direct interpolation in characteristic p, including repeated roots.

Over F_p[[T]], write f for the monic polynomial of one residue class,
g for the complementary product and w=1+T.  Compute 1/g modulo f one
linear factor at a time, retaining an integral numerator.  No Gaussian
binomial formula or identity for the limiting edge enters the algorithm.
"""
from math import comb, gcd
from array import array
import sys


def units(p, r):
    return [a for a in range(1, p**r) if a % p]


def inversion(p, inside, outside):
    # Coefficients lie in F_p[T]/T^(n+1). The denominator divides the
    # resultant and has T-order n. The numerator has some coefficient
    # of order <= n, since multiplying the inverse by g gives 1 modulo f.
    def difference_order(i, j):
        difference = abs(i-j)
        assert difference > 0
        power = 1
        while difference % (power*p) == 0:
            power *= p
        return power

    n = sum(difference_order(i, j) for i in inside for j in outside)
    # Pack a convolution in a large integer, without a carry between
    # coefficients.  Short products are quicker by ordinary convolution.
    code = "H" if (n+1)*(p-1)**2 < 2**16 else "I"
    assert (n+1)*(p-1)**2 < 2**32
    width = array(code).itemsize

    def pack(a):
        digits = array(code, a)
        if sys.byteorder != "little":
            digits.byteswap()
        return int.from_bytes(digits.tobytes(), "little")

    def trim(a):
        while a and a[-1] == 0:
            a.pop()
        return a

    def add(a, b, sign=1):
        c = a[:] + [0]*max(0, len(b)-len(a))
        for i, x in enumerate(b):
            c[i] = (c[i]+sign*x) % p
        return trim(c)

    def mul(a, b):
        if not a or not b:
            return []
        bound = min(n+1, len(a)+len(b)-1)
        if len(a)*len(b) > 240:
            result = pack(a) * pack(b)
            result &= (1 << (8*width*bound))-1
            digits = array(code)
            digits.frombytes(result.to_bytes(width*bound, "little"))
            if sys.byteorder != "little":
                digits.byteswap()
            return trim([x % p for x in digits])
        c = [0]*bound
        for i, x in enumerate(a):
            if x and i < bound:
                for j in range(min(len(b), bound-i)):
                    c[i+j] += x*b[j]
        return trim([x % p for x in c])

    def val(a):
        return next((j for j, x in enumerate(a) if x), n+1)

    def at(poly, c):
        result = []
        for a in reversed(poly):
            result = add(mul(result, c), a)
        return result

    roots = {i: [comb(i, j) % p for j in range(min(i, n)+1)]
             for i in set(inside+outside)}
    f = [[1]]
    for i in inside:
        c = roots[i]
        f = [add(x, mul(c, y), -1) for x, y in zip([[]]+f, f+[[]])]
    degree = len(f)-1
    numerator = [[1]] + [[]]*(degree-1)
    order = 0
    for j in outside:
        c = roots[j]
        fc, nc = at(f, c), at(numerator, c)
        order += val(fc)
        # For a new inverse factor 1/(Z-c), take
        #   N_new(Z) = (f(c)N(Z) - N(c)f(Z))/(Z-c), den_new=den*f(c).
        values = [add(mul(fc, x), mul(nc, y), -1)
                  for x, y in zip(numerator+[[]], f)]
        result = [[] for _ in range(degree)]
        last = []
        for i in range(degree, 0, -1):
            last = add(values[i], mul(c, last))
            result[i-1] = last
        assert not add(values[0], mul(c, last))
        numerator = result
    cost = order-min(map(val, numerator))
    assert order == n and cost >= 0
    return cost


def sample(p, m, r, a, k):
    group = units(p, r)
    inside = [b for b in group if b % (p**m) == a]*k
    outside = [b for b in group if b % (p**m) != a]*k
    result = inversion(p, inside, outside)
    # Convert field valuations into orders in T.
    M = p**(r-m)
    total = M*sum(gcd(p**m, abs(b-a)) for b in units(p, m) if b != a)
    nearest = M*p**(m-1)
    if k == 1:
        assert result == total
    elif len(units(p, m)) == 1:
        assert result == 0
    else:
        ell = k-1
        assert ell in (p, p*p)
        i = ell-1 if m >= 2 else ell
        target = k*total+i*nearest
        assert result >= target, (p, m, r, a, k, result, target)
        if (p, m) == (2, 2):
            assert result == 2*ell*nearest
        else:
            assert target > ell*(total+nearest)
    return result


def test():
    single = jets = equality = strict = trivial = 0
    for p, m, depth in ((2, 1, 2), (2, 2, 2), (2, 3, 1),
                        (3, 1, 2), (3, 2, 1), (5, 1, 1),
                        (5, 2, 0), (7, 1, 0)):
        for r in range(m, m+depth+1):
            for a in units(p, m):
                sample(p, m, r, a, 1)
                single += 1
                for ell in (p, p*p):
                    if (ell+1)*p**(r-m) > 15 or (ell+1)*len(units(p, r)) > 80:
                        continue
                    k = ell+1
                    v = sample(p, m, r, a, k)
                    jets += 1
                    if (p, m) == (2, 1):
                        assert v == 0
                        trivial += 1
                    elif (p, m) == (2, 2):
                        equality += 1
                    else:
                        strict += 1
    return single, jets, equality, strict, trivial


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    print("Simple classes, repeated classes, exceptional, strict, trivial", *test())
