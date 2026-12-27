#!/usr/bin/env python3
"""Trace splitting, conjugate orbits and polynomial comparisons in Part III.
Finite group actions and formal lists test the moment calculations."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, factorial, prod
import json

if not __debug__:
    raise RuntimeError('Run Python without -O so the assertions are checked.')


def cubic_blocks():
    # L=Q(a), a^3=2.  Work in A=L[t]/(t^3-2), monomials indexed by (a,t).
    def mono(i=0, j=0, coeff=1):
        return {(i % 3, j % 3): F(coeff) * 2**(i//3+j//3)}

    def add(*entries):
        result = {}
        for z in entries:
            for key, c in z.items():
                result[key] = result.get(key, 0) + c
        return {k: c for k, c in result.items() if c}

    def mul(x, y):
        return add(*(mono(i+k, j+l, b*c) for (i,j), b in x.items()
                     for (k,l), c in y.items()))

    def times(*args):
        result = mono()
        for z in args:
            result = mul(result, z)
        return result

    def tr(z):
        return add(*(mono(i, 0, 3*c) for (i, j), c in z.items() if j == 0))

    def m(z):
        return add(*(mono(i+j, 0, c) for (i, j), c in z.items()))

    unit = mono()
    t = mono(0, 1)
    e0 = add(mono(0, 0, F(1, 3)), mono(2, 1, F(1, 6)), mono(1, 2, F(1, 6)))
    e1 = add(unit, mul(mono(coeff=-1), e0))
    assert mul(e0, e0) == e0 and mul(e1, e1) == e1 and not mul(e0, e1)
    assert m(e0) == tr(e0) == unit and not m(e1)
    assert mul(t, e0) == mul(mono(1), e0)
    assert not mul(e1, add(mono(0, 2), mono(1, 1), mono(2)))
    basis = [e0, e1, mul(t, e1)]

    def part(q, j):
        return add(*(mono(i, 0, c) for (i,k), c in q.items() if j == k))

    det = {}
    for perm in permutations(range(3)):
        sign = (-1)**sum(perm[i] > perm[j] for i in range(3) for j in range(i+1, 3))
        det = add(det, times(mono(coeff=sign), *(part(q, j) for q,j in zip(basis, perm))))
    assert det  # invertibility over L, not just a check of two idempotents
    tests = mixed = 0
    for legs in range(2, 7):
        for tags in product(range(3), repeat=legs):
            factor = times(*(basis[c] for c in tags))
            for k in range(3):
                q = tr(mul(factor, mono(0, k)))
                if all(c == 0 for c in tags):
                    assert q == mono(k)
                elif 0 in tags:
                    mixed += 1
                    assert q == {}
                else:
                    degree = k + tags.count(2)
                    assert q == mono(degree, coeff=2 if degree % 3 == 0 else -1)
                tests += 1
    return dict(tags_checked=tests, mixed_zero=mixed, legs=[2, 6],
                determinant={str(k[0]): str(v) for k,v in det.items()})


def separable_char_two():
    # F4=F2[a]/(a^2+a+1), powers encoded as bit pairs. A=F4[t]/(t^2+t+1).
    def k(x,y):
        z = ((x & 1)*y) ^ ((x >> 1)*(y << 1))
        return z ^ 7 if z & 4 else z

    def mul(x,y):
        a,b=x
        c,d=y
        return (k(a,c)^k(b,d), k(a,d)^k(b,c)^k(b,d))

    basis = [(3, 1), (2, 1)]   # t+a^2, t+a
    assert mul(basis[0], basis[1]) == (0,0)
    assert all(mul(e,e) == e for e in basis)
    count = 0
    for legs in range(2, 7):
        for tags in product(range(2), repeat=legs):
            for z in range(4):
                b = (z & 1, z >> 1)
                for i in tags:
                    b = mul(b, basis[i])
                # tr(1)=0, tr(t)=1, but the identity block still has coefficient z.
                assert b[1] == (z if not any(tags) else k(z,z) if all(tags) else 0)
                count += 1
    return dict(tags_checked=count, characteristic=2, degree=2, trace_of_one=0)


def radicial():
    # F2(t) ⊂ F2(u), u^2=t. No division is required for these polynomial tests.
    # Polynomials in u over F2 use bit sets, and tags use L[epsilon]/epsilon^2.
    def pmul(x,y):
        r = 0
        while x:
            if x & 1:
                r ^= y
            x >>= 1
            y <<= 1
        return r

    def mul(x,y):
        a,b=x
        c,d=y
        return pmul(a,c), pmul(a,d)^pmul(b,c)

    def power(x,n):
        acc=(1,0)
        for _ in range(n):
            acc=mul(acc,x)
        return acc

    eps = (0,1)
    assert mul(eps,eps) == (0,0)
    tests = 0
    for n in range(1,15):
        # Entries of a power of the form with coefficients 1,u in all words.
        for bits in product([0,1],repeat=n):
            k=sum(bits)
            v=(1,0)
            for bit in bits:
                v=mul(v,(2,1) if bit else (1,0))  # 1⊗u = u + epsilon
            assert v == (1 << k, (1 << (k-1)) if k % 2 else 0)
            assert mul(v,eps)[1] == 1 << k
            tests+=1
    for a,b in product(range(8),repeat=2):
        for n in range(1,10):
            assert power((a,b),n) == (power((a,0),n)[0],
                 pmul(power((a,0),n-1)[0],b) if n%2 else 0)
            tests+=1
    return dict(words_and_polynomial_identities=tests, nilpotence_index=2)


def newton():
    # Use formal evaluation lists to compare joint moments.
    def mul(p,q):
        a,b=p
        c,d=q
        return a*c+b*d,a*d+b*c

    def test(pairs):
        gaps=[y-x for x,y in pairs]
        n=len(gaps)
        P=[None]
        D=[(1,0)]
        for j in range(1,n+1):
            both=[0,0]
            for a in range(j+1):
                both[a%2]+=comb(j,a)*sum(x**a*y**(j-a) for x,y in pairs)
            assert both[0]-both[1] == sum(z**j for z in gaps)
            P.append(both)
            value=[0,0]
            for i in range(1,j+1):
                scale=factorial(j-1)//factorial(j-i)
                u,v=mul(D[j-i],P[i])
                value[(i-1)%2]+=scale*u
                value[i%2]+=scale*v
            expected=factorial(j)*sum(prod(zs) for zs in combinations(gaps,j))
            assert value[0]-value[1]==expected
            D.append(value)
        ok=all(a>=b for a,b in D)
        assert ok == all(z>=0 for z in gaps)
        return ok

    sizes = {}
    total = 0
    for degree in range(1,6):
        good=bad=0
        for pairs in product(tuple(product(range(1,4), repeat=2)),repeat=degree):
            if test(pairs):
                good+=1
            else:
                bad+=1
        for x,y in [(0,0),(1,0),(0,1)]:
            assert test([(x,y)]*degree)==(x<=y)
        total+=good+bad+3
        sizes[degree]=dict(positive_lists_passing=good,positive_lists_failing=bad,
                           zero_cases=3)
    assert test([(1,1),(2,2)]) and not test([(1,2),(2,1)])
    dims=0
    for degree in range(1,13):
        for m in range(1,8):
            c=[1]
            for j in range(1,degree+1):
                c.append(sum(factorial(j-1)//factorial(j-i)*c[j-i]*degree*m**i
                             for i in range(1,j+1)))
                assert c[j]==prod(range(degree,degree+j))*m**j
                assert comb(degree,j)*m**j <= c[j]
                dims+=1
    return dict(lists=total,by_degree=sizes, pairing_counterexample=True,dimension_tests=dims)


def group_counts():
    G=list(permutations(range(3)))

    def mul(g,h):
        return tuple(g[i] for i in h)

    def inv(g):
        return tuple(g.index(i) for i in range(3))

    def times(A,B):
        return frozenset(mul(a,b) for a in A for b in B)

    subgroups=[]
    for size in range(1,7):
        for H in combinations(G,size):
            if times(H,H)==frozenset(H):
                subgroups.append(frozenset(H))
    assert len(subgroups)==6
    cases=checks=0
    for B,D in product(subgroups,repeat=2):
        cosets={times([g],D) for g in G}
        orbits={times(B,c) for c in cosets}
        assert sum(len(o) for o in orbits)==len(G)
        for orbit in orbits:
            g=next(iter(orbit))
            common=B.intersection(times(times([g],D),[inv(g)]))
            multiplicity=len(B)//len(common)
            assert multiplicity==sum(c.issubset(orbit) for c in cosets)
            checks+=1
        cases+=1
        if len(B)==len(D)==2:
            assert sorted(len(o)//len(D) for o in orbits)==[1,2]
    return dict(subgroup_pairs=cases,double_cosets=checks,example_weights=['1/3','2/3'],
                scope='Finite group action on cosets.')


def matrices():
    # Exact calculation of the two quadratic tests in Example 16.2.
    def mul(x,y):
        a,b=x
        c,d=y
        return a*c-b*d,a*d+b*c

    def kron(X,Y,op):
        return [[op(x,y) for x in row for y in col] for row in X for col in Y]

    def plus(*blocks):
        size=sum(len(B) for B in blocks)
        rows=[]
        for B in blocks:
            n=len(rows)
            rows.extend([[0]*n+row+[0]*(size-n-len(row)) for row in B])
        return rows

    def tr(X):
        return kron(X,[[(1,0),(0,1)],[(0,1),(-1,0)]],lambda x,y: 2*mul(x,y)[0])

    def rank(M):
        # row elimination over Q
        a=[list(map(F,row)) for row in M]
        n=0
        for j in range(len(a[0])):
            i=next((k for k in range(n,len(a)) if a[k][j]),None)
            if i is None:
                continue
            a[n],a[i]=a[i],a[n]
            for k in range(n+1,len(a)):
                if a[k][j]:
                    ratio=a[k][j]/a[n][j]
                    a[k]=[x-ratio*y for x,y in zip(a[k],a[n])]
            n+=1
        return n

    zero=(0,0)
    one=(1,0)
    i=(0,1)
    X=[[i,one,zero],[zero,zero,one],[zero,zero,zero]]
    Y=[[i,zero,zero],[zero,one,zero],[zero,zero,one]]
    U,V=tr(X),tr(Y)
    u2,v2,uv=[kron(a,b,lambda x,y:x*y) for a,b in [(U,U),(V,V),(U,V)]]
    tx2,ty2,txy=[tr(kron(a,b,mul)) for a,b in [(X,X),(Y,Y),(X,Y)]]
    a=plus(uv,uv,tx2,ty2)
    b=plus(u2,v2,txy,txy)
    tests=[[rank(U),rank(V)],[rank(a),rank(b)]]
    assert tests==[[4,6],[74,76]]
    assert len(a)==len(b)==108
    Z=[[one,i],[i,(-1,0)]]
    assert mul(one,(-1,0))==mul(i,i) and rank(tr(Z))==2
    pointwise=[[r+2*s for r,s in row] for row in Z]
    assert rank(pointwise)==2 and rank([[1,2],[2,4]])==1
    return dict(trace_pair_ranks=tests,second_pair_input_sizes=[len(a),len(b)],
                weighted_entrywise_projection=pointwise,projection_rank=2)


if __name__ == '__main__':
    result = {task.__name__:task() for task in [
        cubic_blocks, separable_char_two, radicial, newton, group_counts, matrices]}
    print(json.dumps(result,indent=2,sort_keys=True,ensure_ascii=False))
