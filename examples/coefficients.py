#!/usr/bin/env python3
"""Finite examples for Parts VII and VIII. Python 3.9+, standard library only.

All linear calculations are exact. The checks concern finite diagrams and
arithmetic identities, not the external comparison theorems used in the paper.
"""
from itertools import combinations, product
from math import gcd


def nonempty_subsets(items):
    items = tuple(items)
    for size in range(1, len(items) + 1):
        yield from (frozenset(xs) for xs in combinations(items, size))


def verify_semilattice(order):
    """order[x] is the lower set of x. Return False if joins do not exist."""
    elements = tuple(order)
    upper = {x: {y for y in elements if x in order[y]} for x in elements}
    joins = {}
    for x, y in product(elements, repeat=2):
        common = upper[x] & upper[y]
        least = [z for z in common if common <= upper[z]]
        if len(least) != 1:
            return False
        joins[x, y] = least[0]
    directions = {x for x in elements if any(
        upper[x] - {x} == upper[y] for y in elements)}
    # Join-irreducible for nonempty joins includes all minimal elements.
    generators = {x for x in elements if not any(
        joins[u, v] == x for u, v in product(order[x] - {x}, repeat=2))}
    visible = {x: directions & upper[x] for x in elements}
    active = {x: directions - visible[x] for x in elements}
    for x, y in product(elements, repeat=2):
        assert (active[x] <= active[y]) == (x in order[y])
        assert active[joins[x, y]] == active[x] | active[y]
    for b in directions:
        assert any(b in visible[x] for x in generators)

    # The diagonal part of the simultaneous transfer space is determined
    # by the common indices. A singleton can have extra off-diagonal entries
    # precisely when at least one of its indices is invisible to every other input.
    subsets = list(nonempty_subsets(generators))
    private = {x: visible[x] - set().union(*(
        visible[z] for z in generators - {x})) for x in generators}
    def signature(xs):
        common = directions.intersection(*(visible[z] for z in xs))
        extra = frozenset()
        if len(xs) == 1:
            extra = frozenset(private[next(iter(xs))])
        return frozenset(common), extra
    sig = {xs: signature(xs) for xs in subsets}
    closures = set()
    for xs in subsets:
        actual = frozenset(t for t in generators if all(
            sig[xs | more] == sig[xs | more | {t}]
            for more in [frozenset()] + subsets))
        expected = set(generators)
        for b in elements:
            if xs <= order[b]:
                expected &= order[b]
        assert actual == expected
        closures.add(actual)
    assert len(closures) == len(elements)
    return True


def semilattices():
    count = 0
    for n in range(2, 6):
        pairs = tuple(combinations(range(n), 2))
        for mask in range(1 << len(pairs)):
            lower = {x: {x} for x in range(n)}
            for index, (x, y) in enumerate(pairs):
                if (mask >> index) & 1:
                    lower[y].add(x)
            if all(lower[y] <= lower[x] for x in lower for y in lower[x]):
                count += verify_semilattice(lower)
    # Every axis is an endpoint (0,1) or a free direction (2).
    faces = list(product(range(3), repeat=3))
    assert verify_semilattice({x: {y for y in faces if below(y, x)} for x in faces})
    print("Experimental closures:", count, "naturally labelled orders, plus the 3-cube")


def below(x, y):
    return all(a == b or b == 2 for a, b in zip(x, y))


def dim(x):
    return x.count(2)


def coboundary(x):
    """Incidences for endpoint zero minus endpoint one, in product order."""
    for i, b in enumerate(x):
        if b != 2:
            yield x[:i] + (2,) + x[i + 1:], (-1) ** (b + x[:i].count(2))


def rank_mod(columns, p):
    """Rank of a list of sparse columns over a prime field."""
    basis = {}
    for column in columns:
        work = {i: v % p for i, v in column.items() if v % p}
        while work:
            pivot = min(work)
            if pivot not in basis:
                inv = pow(work[pivot], -1, p)
                basis[pivot] = {i: inv * v % p for i, v in work.items()}
                break
            multiple = work[pivot]
            for i, v in basis[pivot].items():
                a = (work.get(i, 0) - multiple * v) % p
                if a:
                    work[i] = a
                else:
                    work.pop(i, None)
    return len(basis)


def duality():
    tested = 0
    for n in range(1, 4):
        faces = tuple(product(range(3), repeat=n))
        edges = {x: dict(coboundary(x)) for x in faces}
        # Nonconstant scalar diagram. Path independence holds even if
        # some arrows vanish. Work over F_5 to see the orientation signs.
        def arrow(x, y):
            out = 1
            for i, (a, b) in enumerate(zip(x, y)):
                if a != b:
                    out *= (i + 2*a) % 5
            return out % 5
        for x in faces:
            pairs = [(y, z) for y in faces if below(x, y)
                     for z in faces if below(y, z)]
            # Degree dim(z)-dim(y) in double Verdier duality (36.2).
            d = {}
            for y, z in pairs:
                col = {(v, z): edges[v][y] for v in faces if below(x, v) and y in edges[v]}
                for w, sign in edges[z].items():
                    col[y, w] = (-1)**dim(y) * sign * arrow(z, w)
                d[y, z] = col
            def apply(col):
                ans = {}
                for u, a in col.items():
                    for v, b in d[u].items():
                        ans[v] = (ans.get(v, 0) + a*b) % 5
                return {u: a for u, a in ans.items() if a}
            assert all(not apply(col) for col in d.values())
            unit = {(z, z): (-1)**(dim(z)*(dim(z)+1)//2)*arrow(x, z)
                    for z in faces if below(x, z)}
            assert not apply(unit) and unit[x, x] % 5
            # There are no negative degrees, hence this cycle cannot be a boundary.
            assert len(pairs) - 2*rank_mod(d.values(), 5) == 1
            tested += 1
    print("Signed double duality:", tested, "stars over F_5")


def monomials():
    cases = 0
    for n in (1, 2, 3):
        faces = tuple(product(range(3), repeat=n))
        for degree in product((-3, -1, 0, 2), repeat=n):
            # Each multigraded Laurent monomial is a subcomplex.
            lo = min(degree + (0,)) - 1
            hi = max(degree + (0,)) + 1
            sums = [0] * (n + 1)
            for u in product(range(lo, hi+1), repeat=n):
                allowed = [x for x in faces if all(
                    b == 2 or (b == 0 and e <= t) or (b == 1 and e >= 0)
                    for b, e, t in zip(x, u, degree))]
                ranks = [rank_mod((dict(coboundary(x)) for x in allowed
                                   if dim(x) == q), 5) for q in range(n+1)]
                for q in range(n+1):
                    sums[q] += sum(dim(x) == q for x in allowed) - ranks[q] - (ranks[q-1] if q else 0)
            expected = [0]*(n+1)
            multiplicity = 1
            for t in degree:
                multiplicity *= abs(t+1)
            expected[sum(t < -1 for t in degree)] = multiplicity
            assert sums == expected
            cases += 1
    print("Classical monomial complexes:", cases, "multidegrees over F_5")


def lifts():
    count = 0
    for p in (2, 3, 5):
        for a in range(5):
            possible = []
            for r in range(1, 6):
                z = p**r
                # A homomorphism C_(p^a) -> Z/p^r is fixed by a generator image.
                images = [b for b in range(1, z, p) if b * p**a % z == 0]
                if images:
                    possible.append(r)
                for b in images:
                    lift = any((b + t*z) * p**a % (p*z) == 0 for t in range(p))
                    assert lift == (r < a)
                count += 1
            assert possible == list(range(1, a+1))
    print("Constant-coefficient lifts:", count, "precision tests")


def frobenius_and_cycles():
    # W(F_4) = Z_2[z]/(z^2+z+1), sigma(z) = -1-z.
    for j in range(1, 7):
        q = 2**j
        image = {((-b) % q, (-2*b) % q) for b in range(q)}
        kernel = {(a, b) for a, b in product(range(q), repeat=2) if (2*a-b) % q == 0}
        assert image == kernel and len(kernel) == q
    print("Witt trace for F_4: kernel equals image of sigma-1 modulo 2^j for j=1,...,6")
    # Cup monomials in four hyperplane generators use disjoint bit masks.
    def cup(*terms):
        out = {0: 1}
        for term in terms:
            new = {}
            for x, a in out.items():
                for y, b in term.items():
                    if not x & y:
                        new[x | y] = new.get(x | y, 0) + a*b
            out = new
        return out.get(15, 0)
    for p in (2, 3, 5):
        cycle = {2 | 8: 1, 1 | 4: p}
        for r, s in product(range(4), repeat=2):
            top = [cup(cycle, w, v) for w, v in
                   product(({1:p**r}, {2:p**s}), ({4:1}, {8:1}))]
            assert top == [p**r, 0, 0, p**(s+1)]
            assert gcd(*top) == p**min(r, s+1)
            assert sum(c*c for c in cycle.values()) == 1+p*p
    print("Cycle test for diag(1,p): 48 marks, top ideal (p^min(r,s+1)), norm squared 1+p^2")


def ramified_lifts():
    # R = W(F_(2^f))[pi]/(pi^e-2). In a normal integral basis on the
    # unramified factor, multiplication by pi permutes the e layers
    # and doubles the layer which crosses e.
    count = 0
    for e, f in ((1, 2), (2, 1), (2, 2), (3, 1)):
        n = e * f
        def pi(v):
            return tuple(2*x for x in v[-f:]) + v[:-f]
        generators = list(tuple(int(t == j) for j in range(n)) for t in range(n))
        for a in range(0, 4*e + 1):
            # A character on R/pi^a to Z/2^m is specified by the n
            # generator images annihilating the columns of pi^a.
            dimensions = []
            for m in range(1, 6):
                q = 2**m
                possible = [set() for _ in range(n)]
                for column in generators:
                    support = [(i, b) for i, b in enumerate(column) if b]
                    assert len(support) == 1
                    index, scale = support[0]
                    possible[index] = {z for z in range(q) if not (scale*z) % q}
                dims = sum(any(v % 2 for v in opts) for opts in possible)
                assert dims == f * min(e, max(0, a - (m-1)*e))
                dimensions.append(dims)
                count += 1
            assert sum(dimensions) == f*a and dimensions[-1] == 0
            if (e, f, a) in ((2, 1, 3), (2, 1, 4)):
                assert dimensions[:2] == [2, a-2]
            generators = [pi(col) for col in generators]
    print("Ramified reduction images:", count, "tests, including (e,f)=(2,2)")


def frobenius_products():
    # Work over W_m(F_4) in the basis (1,z) with z^2+z+1=0. Check
    # the two-term Leibniz formula with 1-sigma and the trace identity.
    pairs = 0
    for j in (1, 2, 3):
        q = 2**j
        ring = tuple(product(range(q), repeat=2))
        def sigma(x):
            return ((x[0]-x[1]) % q, -x[1] % q)
        def plus(x, y):
            return tuple((s+t) % q for s,t in zip(x,y))
        def diff(x, y):
            return tuple((s-t) % q for s,t in zip(x,y))
        def times(x, y):
            a, b = x
            c, d = y
            return ((a*c-b*d) % q, (a*d+b*c-b*d) % q)
        def boundary(x):
            return diff(x, sigma(x))
        assert {plus(x, sigma(x)) for x in ring} == {(a,0) for a in range(q)}
        for x, y in product(ring, repeat=2):
            assert boundary(times(x, y)) == plus(times(boundary(x), sigma(y)),
                                                   times(x, boundary(y)))
            pairs += 1
        # A nontrivial unramified mod-2 character restricts to zero
        # after the quadratic extension. Check the actual coboundary.
        if j == 1:
            assert boundary((0,1)) == (1,0)
        assert plus((1,0), sigma((1,0))) == (2 % q, 0)
    print("Frobenius cochains:", pairs, "twisted products over truncated W(F_4)")


def kernel_and_transpose():
    # Cyclic character model: a -> (p^r a, p^(s+1) a). Its kernel
    # is dual to the quotient by the image of the transposed map.
    count = 0
    for p in (2,3):
        for j in range(1, 5):
            q = p**j
            for r, s in product(range(4), repeat=2):
                f, g = p**r, p**(s+1)
                kernel = {a for a in range(q) if (f*a) % q == (g*a) % q == 0}
                image = {(f*a+g*b) % q for a,b in product(range(q), repeat=2)}
                annihilator = {x for x in range(q) if all(a*x % q == 0 for a in kernel)}
                assert image == annihilator and len(kernel)*len(image) == q
                assert len(kernel) == p**min(r, s+1, j)
                count += 1
    print("Kernels and dual quotients:", count, "cyclic character tests")



def scaled_interval():
    # Full finite category of 2T_1 over Z_(2). The first coordinate
    # is 0 at the closed point and 1 at the generic point. The second
    # coordinate is a nonempty bit mask for the two inputs.
    objects = tuple(product(range(2), (1,2,3)))
    def labels(x):
        return range(16) if x == (0,3) else range(1)
    def exits(x):
        for y in objects:
            if x[0] <= y[0] and x[1] & y[1] == x[1]:
                for a in labels(x):
                    if x != y or a:
                        yield (x,y,a)
    def chains(n):
        if n == 0:
            yield from ((x,) for x in objects)
            return
        def extend(x, s):
            if len(s) == n:
                yield s
                return
            for arrow in exits(x):
                yield from extend(arrow[1],s+(arrow,))
        for x in objects:
            yield from extend(x,())
    def faces(s):
        if len(s) == 1:
            yield (s[0][0],)
            yield (s[0][1],)
            return
        yield s[1:]
        yield s[:-1]
        for t in range(1,len(s)):
            x, y, a = s[t-1]
            mid, z, b = s[t]
            assert y == mid
            h = (a ^ b) if x == (0,3) else 0
            if x != z or h:
                yield s[:t-1]+((x,z,h),)+s[t+1:]
    # Binary elimination on the normalized bar boundary. Compose all
    # the actual labelled arrows, including those over specialization.
    dims = []
    ranks = [0]
    for n in range(4):
        current = {s:i for i,s in enumerate(chains(n))}
        dims.append(len(current))
        if n:
            pivots = {}
            for s in current:
                vec = 0
                for t in faces(s):
                    vec ^= 1 << previous[t]
                while vec:
                    h = vec.bit_length()-1
                    if h not in pivots:
                        pivots[h] = vec
                        break
                    vec ^= pivots[h]
            ranks.append(len(pivots))
        previous = current
    betti = [dims[i] - ranks[i] - ranks[i+1] for i in range(3)]
    assert betti == [1,0,4]
    print("Full nerve of 2T_1 over Z_(2):", dims, "chain dimensions, Betti mod 2 =", betti)



def arithmetic_overlap():
    # Integral de Rham of A^1: the derivative of t^n has coefficient n.
    # Check the primary decomposition of each truncated monomial cokernel.
    import math
    for n in range(1, 121):
        x = n
        factors = []
        for p in range(2, n+1):
            a = 1
            while x % p == 0:
                x //= p
                a *= p
            if a > 1:
                factors.append(a)
        assert math.prod(factors) == n
        assert len({tuple(z % q for q in factors) for z in range(n)}) == n
    # Check the two evaluations on the generator and the reduction of
    # the Frobenius lift in (42.4).
    for p in (2,3,5,7,11):
        phi = lambda u: u**p + p - p**(p-1)*u
        assert phi(0) == p == phi(p)
        assert all((phi(u)-u**p) % p == 0 for u in range(-p,p+1))
    # In Z[sqrt(-5)], the generators 2 and 1+sqrt(-5) span the parity
    # sublattice. Multiplication by sqrt(-5) preserves that sublattice.
    lattice = lambda a,b: (a-b) % 2 == 0
    for a,b in product(range(-7,8), repeat=2):
        if lattice(a,b):
            assert lattice(-5*b,a)
            assert (2*((a-b)//2)+b,b) == (a,b)
    assert not any(a*a+5*b*b == 2 for a,b in product(range(-2,3),repeat=2))
    print("Integral square: 120 monomial cokernels, 5 primes and the norm-two ideal")



if __name__ == "__main__":
    semilattices()
    duality()
    monomials()
    lifts()
    frobenius_and_cycles()
    ramified_lifts()
    frobenius_products()
    kernel_and_transpose()
    scaled_interval()
    arithmetic_overlap()
