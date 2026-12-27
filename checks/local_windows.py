"""Exact finite checks for the local coefficient calculations.  Requires Python >= 3.9."""
from fractions import Fraction
from itertools import product
from math import gcd
from functools import lru_cache


def ord_p(z, p):
    if not z:
        raise ValueError("the valuation of zero is not finite")
    z = abs(z)
    ans = 0
    while z % p == 0:
        z //= p
        ans += 1
    return ans


def units(p, m):
    return [i for i in range(1, p**m) if i % p]


def block_tests(p):
    count = 0
    for ell in range(1, 4):
        for m in range(ell + 1, ell + 4):
            d = (p - 1) * p**(m - ell - 1)
            beta = Fraction(p, (p-1) * p**m)
            assert len(units(p, m - ell)) == d
            assert d * beta == Fraction(1, p**ell)
            count += 1
    return count


def average_tests(p):
    count = 0
    for n in range(1, 6):
        labels = units(p, n)
        for a in sorted(set([labels[0], labels[-1], labels[len(labels)//2]])):
            weights = [p**(n-1 if b == a else ord_p(a-b, p)) for b in labels]
            assert Fraction(sum(weights), len(weights)) == n
            count += 1
    return count


def crt_paths(p):
    # Costs in units beta.  A step removes either the first left or first right
    # label, charging the valuation of the difference of the two roots.
    samples = 0
    for n in (1, 2, 3):
        for j in (n, n + 1):
            L = units(p, j)
            if len(L) > 500:
                continue
            for seed in sorted(set([1, L[-1]])):
                left = [a for a in L if (a - seed) % (p**n) == 0]
                right = [a for a in L if (a - seed) % (p**n) != 0]
                for a, b in [(left, right), (left[::-1], right[::-1]),
                             (left, sorted(right, key=lambda x: ord_p(x-seed, p)))]:
                    row = [0]*(len(b)+1)
                    for x in reversed(a):
                        for k in range(len(b)-1, -1, -1):
                            row[k] = p**ord_p(x-b[k], p) + max(row[k], row[k+1])
                    assert row[0] <= n*len(L)
                    samples += 1
    return samples


def chain_tests(p):
    checks = 0
    for m in range(3, 6):
        modulus = p**m
        if p == 2:
            delta, gamma, order = [1, modulus-1], 5, 2**(m-2)
        else:
            delta = [pow(i, p**(m-1), modulus) for i in range(1, p)]
            gamma, order = 1+p, p**(m-1)
        assert len(set(delta)) == len(delta)
        assert all(gcd(d, modulus) == 1 for d in delta)

        def labels(n):
            return {d*pow(gamma, k, modulus) % modulus
                    for k in range(n) for d in delta}

        assert labels(order) == set(units(p, m))
        for n, k in product(range(1, 7), repeat=2):
            comp = {x*y % modulus for x in labels(n) for y in labels(k)}
            assert comp == labels(n+k-1)
            assert comp <= labels(n+k)
            checks += 1
    return checks


def windows(p, a):
    # The ring F_p[z]/z^(2a). Vectors are columns of length 2.
    # P = [[1,1+z],[0,1]], Q = [[1,0],[z,1]].
    b = 2*a
    zero = (0,)*b
    elements = list(product(range(p), repeat=b))

    @lru_cache(None)
    def shift(v, k):
        assert 0 <= k <= b
        return (0,)*k + v[:b-k]

    def add(*terms):
        return tuple(sum(row) % p for row in zip(*terms))

    def neg(v):
        return tuple((-x) % p for x in v)

    tested = 0
    for i, j in product(range(b+1), repeat=2):
        def C(v):
            x, y = v
            r, s = shift(x, i), shift(add(y, shift(x, 1)), j)
            return add(r, s, shift(s, 1)), s

        def H(v):
            x, y = v
            r = shift(add(x, neg(y), neg(shift(y, 1))), b-i)
            s = shift(y, b-j)
            return r, add(s, neg(shift(r, 1)))

        image = {C(v) for v in product(elements, repeat=2)}
        assert len(image) == p**(2*b-i-j)
        for v in product(elements, repeat=2):
            assert (v in image) == (H(v) == (zero, zero))
            assert C(H(v)) == (zero, zero)
            tested += 1
    return tested



@lru_cache(None)
def hom_images(p, n, order, m):
    """Images in Z/p^n of a generator of order p^order killed by a defect
    of order p^(n-m). The values are computed without the min formula."""
    modulus = p**n
    return frozenset(x for x in range(modulus)
                     if (p**order*x) % modulus == 0 and x % (p**(n-m)) == 0)


def character_tests(p):
    # An unramified extension of degree f followed by pi^e=p.
    # In the additive basis pi^i each coordinate has f copies.
    checks = 0
    for e, f, a in product(range(1, 5), (1, 2, 3), range(0, 16)):
        orders = [sum(j < a for j in range(i, a, e)) for i in range(e)]
        assert sum(orders) == a
        for n in range(1, 5):
            for m in range(n+1):
                size = 1
                for r in orders:
                    im = hom_images(p, n, r, m)
                    size *= len(im)**f
                    im2 = hom_images(p, n+1, r, m)
                    assert {p*x for x in im} == im2
                    if m == n:
                        assert im2 <= hom_images(p, n+1, r, m+1)
                assert size == p**(f*min(a,e*m))
                checks += 1
    return checks


def relation_tests(p):
    # Only test the stable-relation step in D_n=Z/p^n[e]/(e^2), phi(e)=0.
    # This example does not meet the Artin-Schreier surjectivity hypothesis.
    count = 0
    for n in (1, 2):
        q = p**n
        for a, b in product(range(q), repeat=2):
            ideal = {(a*x % q, (a*y+b*x) % q) for x,y in product(range(q),repeat=2)}
            step = gcd(a,q)
            horizontal_span = set(product(range(0,q,step), repeat=2))
            assert (ideal == horizontal_span) == (b % step == 0)
            count += 1
    return count


def jordan_tests():
    from itertools import combinations_with_replacement
    count = 0
    for n in range(1, 5):
        for blocks in combinations_with_replacement(range(1,7),n):
            # N lowers the index in each block. Apply N repeatedly to the basis.
            basis = {(i,j) for i,r in enumerate(blocks) for j in range(r)}
            image = basis
            h = {-1:0}
            for i in range(7):
                image = {(b,j-1) for b,j in image if j > 0}
                h[i] = len(basis) - len(image)
            assert [2*h[m-1]-h[m-2]-h[m] for m in range(1,7)] == [
                blocks.count(m) for m in range(1,7)]
            count += 1
    return count


def smith_tests():
    from collections import Counter
    from itertools import combinations_with_replacement
    from math import comb
    count = 0
    for r in range(1,5):
        for exps in combinations_with_replacement(range(4),r):
            if exps[0] != 0:
                continue
            for n in range(1,7):
                distribution = Counter(map(sum,product(exps,repeat=n)))
                # At x=1/2 the full sum of word weights must factor as Z(x)^n.
                partition = sum(Fraction(1,2**a) for a in exps)
                total = sum(Fraction(c,2**a) for a,c in distribution.items())
                assert total == partition**n
                mean = sum(Fraction(a*c,2**a) for a,c in distribution.items()) / total
                assert mean == n*sum(Fraction(a,2**a) for a in exps)/partition
                count += 1
    for n in range(1,96):
        row = [comb(n,k) for k in range(n+1)]
        terms = [Fraction(t,2**k) for k,t in enumerate(row)]
        assert max(terms) == terms[(n+1)//3]
        sums, running, partial, peak = 0,0,0,0
        for k,t in enumerate(row):
            running += t
            sums += terms[k]
            peak = max(peak,terms[k])
            partial = max(partial,Fraction(running,2**k))
            assert peak <= partial <= sums <= (k+1)*peak
            count += 1
        assert sums == Fraction(3,2)**n
    return count



def cup_tests():
    """Check three-term complexes over Z/q and the normalized cyclic cocycle."""
    count = cycles = 0
    for q in (2, 3, 4, 5, 7, 8, 9):
        # C = [R --a--> R --b--> R].  G = C_q, eta(1) = 1 in R.
        # A crossed homomorphism is determined by evaluation at the generator.
        R = range(q)
        vectors = list(product(R, repeat=3))
        def add(x, y):
            return tuple((r+s) % q for r,s in zip(x,y))
        def scale(t, x):
            return tuple(t*r % q for r in x)
        for a,b in product(R,repeat=2):
            if a*b % q:
                continue
            def diff(v):
                return (0, a*v[0] % q, b*v[1] % q)
            def act(t, v):
                return add(v,scale(t,diff(v)))
            invariants = {v for v in vectors if act(1,v)==v}
            boundaries = {add(act(1,v),scale(-1,v)) for v in vectors}
            assert boundaries <= invariants
            for v in vectors:
                assert act(1,act(q-1,v)) == v
                assert act(1,act(1,v)) == act(2 % q,v)
            for z in invariants:
                # eta cup z evaluates to z.  Its norm must vanish.
                assert tuple(sum(act(j,z)[i] for j in R) % q for i in range(3)) == (0,0,0)
            prev = 1
            for i in (2,1,0):
                Zi = {z for z in invariants if not any(z[:i])}
                Bi = boundaries & Zi
                image_size = len(Zi)//len(Bi)
                incoming = (0,a,b)[i]
                outgoing = (a,b,0)[i]
                # H^i has order |ker outgoing| / |im incoming|.
                assert image_size * q == prev * gcd(incoming,q) * gcd(outgoing,q)
                prev = image_size
            count += 1
            cycles += len(invariants)
    return count, cycles


def same_group_tests():
    """Finite group-cohomology version of the filtration, using the cyclic resolution."""
    cases = left_nonzero = right_nonzero = 0
    for p in (3, 5):
        vec = set(product(range(p), repeat=3))
        zero = (0,0,0)
        # All subspaces of F_p^3: origin, lines, planes, whole space.
        planes = {frozenset({zero}), frozenset(vec)}
        for v in vec-{zero}:
            planes.add(frozenset(tuple(a*t % p for a in v) for t in range(p)))
            planes.add(frozenset(u for u in vec if sum(a*b for a,b in zip(u,v)) % p == 0))
        assert len(planes) == 2 + 2*(p*p+p+1)
        def add(v,w):
            return tuple((a+b)%p for a,b in zip(v,w))
        # A generator acts by 1+N. The group norm is N^(p-1).
        for N in (lambda x: zero, lambda x: (x[1],0,0), lambda x: (x[1],x[2],0)):
            def norm(x):
                for _ in range(p-1):
                    x = N(x)
                return x
            stable = [s for s in planes if {N(v) for v in s} <= s]
            for Z in stable:
                NZ = {N(x) for x in Z}
                DZ = {x for x in Z if N(x)==zero}
                R = DZ & NZ
                for B in stable:
                    if not B <= Z:
                        continue
                    NB = {N(x) for x in B}
                    DB = DZ & B
                    # Number of fixed cosets, computed without the filtration.
                    target = sum(N(v) in B for v in Z)//len(B)
                    # Kernel in D(Z) of cup followed by inclusion into H^1(Mhat).
                    # Project coboundaries (g-1)(x,b) with second component zero.
                    cob = {add(N(x),add(b,N(b))) for x in Z for b in B if N(b)==zero}
                    middle = len(DZ)//len(DZ & cob)
                    left = len(R)//len(R & DB)
                    right = len({b for b in B if norm(b)==zero and b in NZ})//len(NB)
                    assert target == left*middle*right
                    cases += 1
                    left_nonzero += int(left>1)
                    right_nonzero += int(right>1)
        # The identity complex of a two-dimensional unipotent representation.
        # On its raw twist L x L, the alternating tensor supports a nonzero class.
        def tensor_N(v):
            a,b,c,d = v
            return ((b+c+d)%p,d,d,0)
        data = set(product(range(p),repeat=4))
        z = (0,1,p-1,0)
        assert tensor_N(z)==(0,0,0,0)
        assert z not in {tensor_N(v) for v in data}
    return cases, left_nonzero, right_nonzero



def finite_prices():
    from math import log
    print('N    d=N/4     d=N/3     unrestricted')
    for n in (24,96,384,1536):
        rank, best, coeff = 0, Fraction(0),1
        report = []
        for k in range(n+1):
            rank += coeff
            best = max(best,Fraction(rank,2**k))
            if k in (n//4,n//3,n):
                report.append((log(best.numerator) - log(best.denominator))/n)
            coeff = coeff*(n-k)//(k+1)
        print(f"{n:4d}", *(f"{v:.7f}" for v in report))
    print("limit", f"{-0.25*log(.25)-.75*log(.75)-.25*log(2):.7f}",
          f"{log(1.5):.7f}",f"{log(1.5):.7f}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O, so that all assertions are active")
    print("p  cyclotomic-blocks  averages  CRT-path-tests  compositions  columns  characters  relations")
    for p in (2, 3, 5, 7):
        print(p, block_tests(p), average_tests(p), crt_paths(p), chain_tests(p),
              windows(p, 2 if p <= 3 else 1), character_tests(p), relation_tests(p))
    print("Jordan block profiles", jordan_tests())
    print("Smith and binomial comparisons", smith_tests())
    print("Three-term complexes and invariant vectors", cup_tests())
    print("Stable flags, nonzero first and last corrections", same_group_tests())
    finite_prices()
    print("All finite checks passed.")

