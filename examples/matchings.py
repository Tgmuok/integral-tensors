#!/usr/bin/env python3
"""Reproduce the two matching examples in Sections 8, 9, 32 and 33."""

import argparse
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, prod


M1 = ((1, 2), (3, 4))
M2 = ((1, 3), (2, 4))
SELECTED = (1, 2)
MARK = (0, 0, 1, 1)


def prime(text):
    p = int(text)
    if p < 2 or any(p % d == 0 for d in range(2, isqrt(p) + 1)):
        raise argparse.ArgumentTypeError("Choose a prime, for example 2, 3 or 5.")
    return p


def coefficients(edges, p):
    """Index a nonzero coefficient by the common bit and four input edge bits."""
    entries = {}
    for common, b, c in product((0, 1), repeat=3):
        bits = {i: bit for edge, bit in zip(edges, (b, c)) for i in edge}
        key = common, tuple(bits[i] for i in range(1, 5))
        entries[key] = p ** (common + b + c)
    return entries


def output_index(entries, p, selected=()):
    """Compute the index of the image lattice in the two output coordinates."""
    generators = [0, 0]
    for (common, bits), value in entries.items():
        # Scale the edge-zero directions at the selected inputs.
        exponent = sum(bits[i - 1] == 0 for i in selected)
        generators[common] = gcd(generators[common], value * p**exponent)
    return prod(generators)


def measurements(edges, p):
    entries = coefficients(edges, p)
    # Propositions 8.3 and 9.7 identify the two indices with cohomology orders.
    original = output_index(entries, p)
    scaled = output_index(entries, p, SELECTED)
    cokernel, remainder = divmod(scaled, original)
    assert remainder == 0
    # Add p^2 times the full lattice to each of the five selected lines.
    value = entries.get((0, MARK), 0)
    # The five-site label has width 4. Each pair contributes its distance.
    widths = (4,) + tuple(abs(i - j) for i, j in edges)
    cut = set(SELECTED)
    crossing = 1 + sum((i in cut) != (j in cut) for i, j in edges)
    # Each factor contributes s/2 - s^2/(8d) + O(s^4), s = lambda log p.
    return (
        original,
        cokernel,
        value,
        value % (p * p) == 0,
        crossing,
        sum(widths),
        Fraction(len(widths), 2),
        -sum(Fraction(1, 8 * d) for d in widths),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prime", type=prime, default=2, help="weight p (default 2)")
    p = parser.parse_args().prime
    names = (
        "Order of H^5 at output 0",
        "Order of the pullback cokernel",
        "Value on the selected tuple",
        "Depth at least two",
        "Exponent of 1+z in the cut polynomial",
        "Geometric cost divided by log 2",
        "Coefficient of s in the loss",
        "Coefficient of s^2 in the loss",
    )
    first, second = (measurements(edges, p) for edges in (M1, M2))
    assert first == (p, p**2, p, False, 1, 6, Fraction(3, 2), Fraction(-9, 32))
    assert second == (p, p**4, 0, True, 3, 8, Fraction(3, 2), Fraction(-5, 32))
    rows = [(f"p = {p}, s = lambda log p", "M1 (12,34)", "M2 (13,24)")]
    rows.extend((label, str(x), str(y)) for label, x, y in zip(names, first, second))
    a, b, c = (max(map(len, col)) for col in zip(*rows))
    for label, x, y in rows:
        print(f"{label:<{a}}  {x:>{b}}  {y:>{c}}")


if __name__ == "__main__":
    main()
