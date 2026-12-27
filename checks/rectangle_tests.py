#!/usr/bin/env python3
"""Independent finite calculations for the two-rectangle presentation.

The inertia in the examples is cyclic. A degree-one lift acts by conjugation
r -> r**a. This checks the group and cochain formulas on finite test groups.
"""
from itertools import product, permutations
from math import gcd
from geometric_tests import rank_length


def permutation_rules():
    # S3 targets, including noncommuting images.
    group = list(permutations(range(3)))
    def mul(x,y):
        return tuple(x[y[i]] for i in range(3))
    unit = (0,1,2)
    def power(x,m):
        y = unit
        for _ in range(m):
            y = mul(y,x)
        return y
    tests, accepted = 0, 0
    for order, a in ((2,1), (3,1), (3,2), (4,3), (5,2)):
        by_generators = set()
        for r, s in product(group, repeat=2):
            if power(r, order) == unit and mul(s,r) == mul(power(r,a),s):
                by_generators.add(tuple(mul(power(r,i),s) for i in range(order)))
        by_squares = set()
        for values in product(group, repeat=order):
            tests += 1
            table = {}
            for i,j in product(range(order), repeat=2):
                label = (i + a*j) % order
                target = mul(values[i],values[j])
                if table.setdefault(label, target) != target:
                    break
            else:
                by_squares.add(values)
        assert by_generators == by_squares
        accepted += len(by_squares)
    return tests, accepted


def linear_equations():
    """Compare all solutions with cocycles specified on r and sigma."""
    count = 0
    for q in (2,3,4,5,8,9):
        units = [j for j in range(q) if gcd(j,q)==1]
        for order,a in ((2,1),(3,2),(4,3)):
            for r,s in product(units,repeat=2):
                if pow(r,order,q)!=1 or pow(r,a,q)!=r:
                    continue
                def partial(i):
                    return sum(r**j for j in range(i))
                def A(i):
                    return s*pow(r,i,q) % q
                full = set()
                for u,v in product(range(q),repeat=2):
                    if partial(order)*u % q:
                        continue
                    if (v+s*u-partial(a)*u-r**a*v) % q:
                        continue
                    full.add(tuple((partial(i)*u+r**i*v)%q for i in range(order)))
                from_squares = set()
                for b in product(range(q), repeat=order):
                    if all((b[i]+A(i)*b[j] - b[(i+a*j)%order] -
                            A((i+a*j)%order)*b[0])%q == 0
                           for i,j in product(range(order),repeat=2)):
                        from_squares.add(b)
                principal = {tuple((A(i)-1)*x%q for i in range(order)) for x in range(q)}
                assert from_squares == full and principal <= full
                if r==s==1:
                    assert len(principal)==1
                    assert all((x,)*order in full for x in range(q))
                count += 1
    return count


def normalized_nerve(order, a, max_degree):
    # An arrow is (source, target, inertia exponent, residue degree).
    # g*h has label r^(i+a^degree(g) j) sigma^(degree(g)+degree(h)).
    arrows = [(v, v, i, 0) for v in range(2) for i in range(1, order)]
    arrows += [(1,0,i,d) for i,d in product(range(order),range(2))]
    strings = [[(0,), (1,)], [(g,) for g in arrows]]
    for _ in range(2,max_degree+1):
        strings.append([path+(h,) for path in strings[-1] for h in arrows
                        if path[-1][0]==h[1]])

    def boundary_matrix(degree, eigenvalue):
        idx = {s:i for i,s in enumerate(strings[degree])}
        out = []
        for path in strings[degree+1]:
            row = [0]*len(idx)
            if degree==0:
                g = path[0]
                row[idx[(g[0],)]] += eigenvalue**g[3]
                row[idx[(g[1],)]] -= 1
            else:
                row[idx[path[1:]]] += eigenvalue**path[0][3]
                row[idx[path[:-1]]] += (-1)**(degree+1)
                for pos in range(degree):
                    g,h = path[pos:pos+2]
                    composite = (h[0],g[1],(g[2]+a**g[3]*h[2])%order,g[3]+h[3])
                    term = path[:pos]+(composite,)+path[pos+2:]
                    if term in idx:
                        row[idx[term]] += (-1)**(pos+1)
                    else:
                        assert composite[0]==composite[1] and not any(composite[2:])
            out.append(row)
        return out
    return strings,boundary_matrix


def cohomology_tests():
    """Use normalized cochains directly, then check the invariant/coinvariant formula."""
    count = 0
    for order,a in ((2,1),(3,1),(3,2)):
        strings, differential = normalized_nerve(order,a,4)
        matrices = {u:[differential(i,u) for i in range(4)] for u in (1,-1)}
        for p in (2,3,5):
            for sign in ((1,) if p==2 else (1,-1)):
                delta = matrices[sign]
                for i in range(1,4):
                    for row in delta[i]:
                        nonzero = [(j,x) for j,x in enumerate(row) if x]
                        for k in range(len(strings[i-1])):
                            assert sum(x*delta[i-1][j][k] for j,x in nonzero)==0
                ranks = [0]+[rank_length(m,p,1) for m in delta]
                actual = [len(strings[i])-ranks[i]-ranks[i+1] for i in range(4)]
                # Cyclic cohomology in degrees 1,2 has conjugation weight a^(-1).
                # Degree 3 has weight a^(-2). For the prime-to-p case there
                # are no positive inertia groups.
                inv = [int(sign % p==1)]
                for i in range(1,4):
                    inv.append(int(p==order and (sign - a**((i+1)//2))%p==0))
                expected = [inv[0]]+[inv[i]+inv[i-1] for i in range(1,4)]
                assert actual==expected, (order,a,p,sign,actual,expected)
                count += 1
    return count


def invariant_count_tests():
    """All groups killed by 4 of order at most 4, acted on by a group of order 2."""
    modules = []
    for factors in ((), (2,), (4,), (2,2)):
        elems = list(product(*(range(n) for n in factors)))
        add = [[elems.index(tuple((x+y)%d for x,y,d in zip(v,w,factors)))
                for w in elems] for v in elems]
        for aut in permutations(range(len(elems))):
            if all(aut[aut[i]]==i and aut[add[i][j]]==add[aut[i]][aut[j]]
                   for i,j in product(range(len(elems)),repeat=2)):
                modules.append((add,aut))
    def tests(src,dst):
        add,a=src
        plus,b=dst
        size, iso = 0,False
        for f in product(range(len(b)), repeat=len(a)):
            if all(f[a[i]]==b[f[i]] and f[add[i][j]]==plus[f[i]][f[j]]
                   for i,j in product(range(len(a)),repeat=2)):
                size += 1
                iso |= len(set(f))==len(a)==len(b)
        return size,iso
    hom = [[tests(M,N) for N in modules] for M in modules]
    data = [tuple(row[i][0] for row in hom) for i in range(len(modules))]
    for i,j in product(range(len(modules)),repeat=2):
        assert (data[i]==data[j]) == hom[i][j][1]
    return len(hom)**2,len(set(data))


def finite_difference():
    """Effacement on the residue direction, including p dividing the period."""
    count = 0
    for q in (2,3,4,5,8):
        for r in range(1,5):
            for f in product(range(q),repeat=r):
                primitive = [0]
                for x in f*q:
                    primitive.append((primitive[-1]+x)%q)
                assert primitive[-1] == 0
                assert all((primitive[i+1]-primitive[i])%q == f[i%r] for i in range(q*r))
                count += 1
    return count


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    print("Frobenius coset functions checked and accepted", *permutation_rules())
    print("Linearized square systems", linear_equations())
    print("Normalized complexes through degree 3", cohomology_tests())
    print("Hom tests and isomorphism classes", *invariant_count_tests())
    print("Periodic primitives", finite_difference())
