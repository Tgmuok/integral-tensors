#!/usr/bin/env python3
"""Compute the unit quotient of H^3, then the cokernel of X_0.

Use the positive normalized group cochains of C_3 with the extra degree
shift of one. The base charts are unnecessary in degree three. Vary the
local length, the coefficient dimension, and acyclic coefficient pairs.
"""

from itertools import product
from line_tests import apply, span_and_relations


def faces(word):
    yield word[1:], 1
    for i in range(1, len(word)):
        middle = (word[i-1]+word[i]) % 3
        if middle:  # normalized cochains vanish on the identity
            yield word[:i-1]+(middle,)+word[i+1:], (-1)**i
    yield word[:-1], (-1)**len(word)


def column(length, rank, pairs, include_positive):
    # (coefficient degree, summand, coordinate, t-exponent, group word).
    # The unit is the copy labelled 0.  An acyclic pair maps by identity.
    pieces = [(0, 0)]
    if include_positive:
        pieces.append((1, 1))
    for j in range(pairs):
        pieces.extend([(i, j+2) for i in (0, 1)])
    bases = {}
    index = {}
    for total in (2, 3, 4):
        row = []
        for i, name in pieces:
            b = total-1-i
            if b < 1:
                continue
            for x, a, w in product(range(rank), range(length),
                                   product((1, 2), repeat=b)):
                row.append((i, name, x, a, w))
        bases[total] = row
        index[total] = {k: j for j, k in enumerate(row)}
    diff = {}
    for total in (2, 3):
        cols = [{} for _ in bases[total]]
        for ix, (i, name, x, a, w) in enumerate(bases[total+1]):
            if len(w) > 1:
                for old, sign in faces(w):
                    j = index[total][i, name, x, a, old]
                    cols[j][ix] = (cols[j].get(ix, 0)+sign) % 3
            if i == 1 and name >= 2:
                j = index[total][0, name, x, a, w]
                cols[j][ix] = (-1)**len(w)
        diff[total] = cols
    assert all(not apply(diff[3], col) for col in diff[2])
    cycles = span_and_relations(diff[3])[1]
    return bases[3], index[3], diff[2], cycles


def check(length, rank, pairs):
    base, _, _, unit_cycles = column(length, rank, 0, False)
    extended, index, boundaries, cycles = column(length, rank, pairs, True)
    unit = [{index[base[i]]: v for i, v in z.items()} for z in unit_cycles]
    # In the X_1 frame the two positive columns are the same. The
    # connecting map X_0 raises the exponent of t by one modulo t^length.
    images = []
    for z in cycles:
        image = {}
        for key, value in z.items():
            i, name, x, a, w = extended[key]
            if a+1 < length:
                image[index[i, name, x, a+1, w]] = value
        images.append(image)
    d = len(cycles)-span_and_relations(boundaries+unit)[0]
    c = len(cycles)-span_and_relations(boundaries+unit+images)[0]
    assert (d, c) == (length*rank, rank)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    cases = list(product(range(1, 6), range(1, 4), range(3)))
    for case in cases:
        check(*case)
    print("Positive Hodge-Tate row and unit quotient:", len(cases), "cyclic bar tests")

