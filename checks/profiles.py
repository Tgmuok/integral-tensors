#!/usr/bin/env python3
"""Finite cyclotomic computations for profile and root tests.

The interpolation ring here has one root per residue class and no
multiplicities. The full arithmetic edge is handled by the proof.
"""
from fractions import Fraction
from itertools import product
from math import comb, gcd


def units(p, m):
    return [i for i in range(1, p**m) if i % p]


def shell(p, a, b):
    """Order of (1+x)^a-(1+x)^b from its actual coefficients."""
    assert a != b
    for r in range(1, max(a, b)+1):
        if (comb(a, r)-comb(b, r)) % p:
            return r
    raise AssertionError("distinct roots expected")


def shell_tests():
    pairs = cases = weighted = 0
    for p, m_max in ((2, 7), (3, 5), (5, 3), (7, 2)):
        for m in range(1, m_max+1):
            group = units(p, m)
            n = len(group)
            distances = {}
            for i, a in enumerate(group):
                for b in group[:i]:
                    k = shell(p, a, b)
                    assert k == gcd(p**m, abs(a-b))
                    distances[a, b] = distances[b, a] = k
                    pairs += 1
            # The numerator of the interpolation projector is monic in Y.
            # Its exact denominator has order the sum of cross differences.
            for a in group:
                degree = sum(distances[a, b] for b in group if a != b)
                assert Fraction(degree, n) == m - Fraction(1, p-1)
                cases += 1
                # Fixed weights on classes mod p^d. The weighted shell
                # integral differs from h(a)*m by a constant for m >= d.
                for d in range(1, m+1):
                    bases = units(p, d)
                    q = p**d
                    for f in (lambda i: i % q, lambda i: int(i % q == 1)):
                        large = Fraction(sum(f(b)*distances[a, b] for b in group if b != a), n)
                        small = Fraction(sum(f(b)*distances[a % q, b] for b in bases
                                             if b != a % q), len(bases))
                        assert large-small == (m-d)*f(a)
                        weighted += 1
    return pairs, cases, weighted


def column_tests():
    """Columns for the action of units on exponents of p-power roots."""
    columns = levels = 0
    for p, m in ((2, 6), (3, 4), (5, 3), (7, 2)):
        group = units(p, m)
        q = p**m
        for d in range(m+1):
            active = [a for a in group if (a-1) % (p**d) == 0]
            # Use row partitions of the column indexed by each root.
            # Rows give the same idempotents for all roots of fixed order.
            by_order = {}
            for b in range(q):
                rows = {}
                for a in active:
                    rows.setdefault(a*b % q, set()).add(a)
                partition = frozenset(frozenset(v) for v in rows.values())
                order = q // gcd(q, b)
                assert by_order.setdefault(order, partition) == partition
                assert all(len({a % order for a in v}) == 1 for v in partition)
                assert len(partition) == len({a % order for a in active})
                columns += 1
            for i in range(1, m+1):
                finer = by_order[p**i]
                coarser = by_order[p**(i-1)]
                assert all(sum(piece <= larger for larger in coarser)==1 for piece in finer)
                levels += 1
    return columns, levels


def root_group_tests():
    """Hom from the additive quotient for a ramified scalar form to roots."""
    count = 0
    for p, e, f, a, m in product((2, 3, 5), (1, 2, 3), (1, 2), range(10), range(6)):
        # A free basis 1,pi,...,pi^(e-1) over the unramified ring, pi^e=p.
        number = 1
        for t in range(e):
            power = max(0, (a-t+e-1)//e)
            choices = sum((p**power*v) % p**m == 0 for v in range(p**m))
            number *= choices**f
        assert number == p**(f*min(a, e*m))
        count += 1
    return count


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    print("Root differences, projector denominators, weighted shells", *shell_tests())
    print("Permutation columns and refinements", *column_tests())
    print("Root-subgroup coefficient tests", root_group_tests())

