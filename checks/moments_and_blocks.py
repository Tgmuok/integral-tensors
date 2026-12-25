#!/usr/bin/env python3
"""Regular actions, moment matrices, symbolic error ideals and block grouping.
Moment matrices use formal lists of real gaps. The sparse-error calculation
uses scalars and the polynomial calculations compare coefficients."""
import json
from fractions import Fraction as F
from itertools import combinations_with_replacement, product, permutations
from math import comb, factorial, prod

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")


def pair_add(u, v):
    return (u[0] + v[0], u[1] + v[1])


def pair_mul(u, v):
    return (u[0]*v[0] + u[1]*v[1], u[0]*v[1] + u[1]*v[0])


def neg_if(b, pair):
    return pair[::-1] if b else pair


def determinant_coefficients(h):
    """det(t I + h), by signed permutations grouped by occupied columns."""
    r = len(h)
    prev = {0: [1]}
    for row in range(r):
        cur = {}
        for mask, p in prev.items():
            for col in range(r):
                if (mask >> col) & 1:
                    continue
                sgn = (-1) ** bin(mask >> (col+1)).count('1')
                out = cur.setdefault(mask | (1 << col), [0]*(row+2))
                for j, val in enumerate(p):
                    out[j] += sgn * h[row][col] * val
                    if col == row:
                        out[j+1] += sgn * val
        prev = cur
    return prev[(1 << r)-1]


def trace_tests():
    count = 0
    charpolys = 0
    singular = 0
    suppressed = 0
    nonnegative_total = 0
    max_size = 7
    for d in range(1, max_size+1):
        for u in combinations_with_replacement(range(-3, 4), d):
            count += 1
            x = tuple(4+i for i in range(d))
            y = tuple(a+z for a, z in zip(x, u))
            e = [1]
            for z in u:
                e.append(0)
                for i in range(len(e)-1, 0, -1):
                    e[i] += z*e[i-1]
            P = [(0, 0)]
            D = [(1, 0)]
            for i in range(1, d+1):
                p = (0, 0)
                for k in range(i+1):
                    mag = comb(i, k)*sum(a**k*b**(i-k) for a, b in zip(x, y))
                    p = pair_add(p, neg_if(k % 2, (mag, 0)))
                assert p[0]-p[1] == sum(t**i for t in u)
                P.append(p)
                z = (0, 0)
                for k in range(1, i+1):
                    m = factorial(i-1)//factorial(i-k)
                    term = pair_mul((m, 0), pair_mul(D[i-k], P[k]))
                    z = pair_add(z, neg_if(k % 2 == 0, term))
                D.append(z)
                assert z[0]-z[1] == factorial(i)*e[i]
            want = min(u) >= 0
            assert all(a >= b for a, b in D) == want
            if sum(u) >= 0 and not want:
                nonnegative_total += 1
            for p in (2, 3):
                # A false positive from reducing integer multiplicities mod p.
                if not want and all((a-b) % p == 0 for a, b in D[1:]):
                    suppressed += 1
            moments = [p[0]-p[1] for p in P]
            for i in range(d+1, 2*d):
                v = sum((-1)**(j-1)*F(D[j][0]-D[j][1], factorial(j))*moments[i-j]
                        for j in range(1, d+1))
                assert v.denominator == 1 and v == sum(a**i for a in u)
                moments.append(int(v))
            for r in set((len(set(u)), d)):
                h = [[moments[i+j+1] for j in range(r)] for i in range(r)]
                p = determinant_coefficients(h)
                assert p[-1] == 1 and (min(p) >= 0) == want
                charpolys += 1
                singular += (p[0] == 0)
    # Distinct marginals do not substitute for joint moments.
    assert sorted([1, 2]) == sorted([2, 1])
    assert 1*1+2*2 != 1*2+2*1
    return dict(formal_gap_multisets=count, maximum_degree=max_size,
                shifted_characteristic_polynomials=charpolys,
                singular_shifted_matrices=singular,
                nonnegative_trace_with_negative_gap=nonnegative_total,
                false_positives_if_integer_counts_reduced_mod_2_or_3=suppressed)


def nilpotent_checks():
    """K=F_p(u_i^q_i), L=F_p(u_i), with independent indeterminates u_i.

    Represent (1 tensor u_i)^e as (u_i + eps_i)^e in the truncated
    algebra. For a basis word u^a the coefficient of eps^b is an
    integer mod p times the symbolic monomial u^(a-b). The independent
    computation reduces powers of the right generators first in K.
    """
    tallies = []
    for p, qs in [(2,(2,)), (3,(3,)), (2,(4,)), (2,(2,2)), (3,(3,3))]:
        mon = list(product(*(range(q) for q in qs)))
        zero = tuple(0 for q in qs)
        top = tuple(q-1 for q in qs)
        N = sum(top)+1
        # The socle has nonzero image under every basis coefficient
        # functional on L/K. Its value is u^(top-a) for the a-th one.
        socle = [prod(comb(k, j)*(-1)**(k-j) for k, j in zip(top, a)) % p
                  for a in mon]
        assert all(c == 1 for c in socle)
        # Multiplication by the socle after normalization implements m.
        word_tests = 0
        coefficient_tests = 0
        for a in mon:
            for b in mon:
                # The shifted upper basis is nilpotent of the stated length.
                if sum(a)+sum(b) >= N:
                    assert any(x+y >= z for x,y,z in zip(a,b,qs))
        def coeff(a, b):
            return prod(comb(x,y) for x,y in zip(a,b)) % p
        expansions = {a: [(b, coeff(a,b)) for b in mon if coeff(a,b)] for a in mon}
        # Add a single tag per site and vary all monomials as data.
        for size in range(1, 5 if len(mon) <= 4 else 4):
            for w in product(mon, repeat=size):
                components = {zero: 1}
                for a in w:
                    updated = {}
                    for b,t in components.items():
                        for c,z in expansions[a]:
                            v = tuple(x+y for x,y in zip(b,c))
                            if any(n >= q for n,q in zip(v,qs)):
                                continue
                            updated[v] = (updated.get(v,0)+t*z) % p
                    components = {k:t for k,t in updated.items() if t}
                exponents = tuple(map(sum, zip(*w)))
                rem = tuple(x % q for x,q in zip(exponents,qs))
                assert sorted(components.items()) == sorted(expansions[rem])
                assert components[zero] == 1
                word_tests += 1
                # Return from eps powers to the right-generator basis.
                # All terms contributing at slot a have the same symbolic
                # u power, so integer coefficient comparison is exact.
                for a in mon:
                    value = sum(t*coeff(b,a)*(-1)**(sum(b)-sum(a))
                                for b,t in components.items() if sum(b) >= sum(a))
                    assert value % p == int(a == rem)
                    coefficient_tests += 1
        # Independently count allowed words, then use graded polynomial.
        U = [sum(sum(a) == h for a in mon) for h in range(N)]
        checks = 0
        for R in (1,2,5):
            c = [1] + [0]*(N-1)
            for n in range(1,6):
                c = [c[h]+R*sum(U[j]*c[h-j] for j in range(1,h+1)) for h in range(N)]
                actual = sum(R**sum(x != zero for x in w) for w in product(mon,repeat=n)
                             if sum(sum(x) for x in w) < N)
                crude = sum(comb(n,k)*((len(mon)-1)*R)**k for k in range(N))
                assert sum(c) == actual <= crude
                if qs == (3,):
                    assert actual == 1+2*n*R+comb(n,2)*R**2
                checks += 1
        tallies.append(dict(p=p, degree_product=qs, nilpotence_index=N,
                            monomial_products=word_tests, linear_coefficients=coefficient_tests,
                            graded_budget_checks=checks))
    return tallies


def add(a,b):
    return (a[0]+b[0],a[1]+b[1])


def sub(a,b):
    return (a[0]-b[0],a[1]-b[1])


def mul(a,b,D=-1):
    return a[0]*b[0]+D*a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def div(a,b,D=-1):
    n = b[0]**2-D*b[1]**2
    x,y = mul(a,(b[0],-b[1]),D)
    return F(x,n), F(y,n)


def pencil():
    # Homogeneous points infinity, 0, 1, sqrt(2) over Q(sqrt(2)).
    one=(1,0)
    root=(0,1)
    zero=(0,0)
    v = [(one,zero),(zero,one),(one,one),(root,one)]
    def det(a,b):
        return sub(mul(a[0],b[1],2),mul(a[1],b[0],2))
    ratios = set()
    for a,b,c,d in permutations(v):
        ratios.add(div(mul(det(a,c),det(b,d),2),mul(det(a,d),det(b,c),2),2))
    assert len(ratios)==6 and root in ratios and (0,-1) not in ratios
    # Trace transfer of the entire pencil. Conjugation on each tag is
    # diag(1,-1), and on the two coefficient alphabets it fixes the data.
    terms = 0
    for first,i,j in product(range(2), range(4), range(4)):
        rows = [[one,zero,one,one],[zero,one,(-1,0),(0,-1)]]
        z = rows[first][i] if i == j else zero
        for tags in product([0,1],repeat=3):
            x,y = z,(z[0],-z[1])
            for flag in tags:
                if flag:
                    x=mul(x,root,2)
                    y=mul(y,(0,-1),2)
            assert 2*x[0]==2*y[0]
            terms += 1
    return dict(ordered_cross_ratio_tests=24,distinct_ratios=len(ratios),
                conjugate_in_orbit=False, trace_entries=terms)


def signed_digits():
    # Entire rows of dyadic matrices over Q(i), then tensor before
    # extracting a rational coordinate. Two sites, one arbitrary output.
    values = [(0,0),(-19,13),(14,-21),(1,-1),(32,0),(-6,7),(3,2)]
    def layers(row, denom):
        out = []
        for k in range(2):
            for bit in range(6):
                word = [((abs(a[k])>>bit)&1)*(1 if a[k]>=0 else -1) for a in row]
                if any(word):
                    D = F(2**bit,2**denom)
                    out.append(((D,0) if k==0 else (0,D),word))
        return out
    y = [[(3,1), (-1,4)],[(0,-1),(2,2)]]
    rows = [(values[i], values[(2*i+1)%len(values)]) for i in range(len(values))]
    pairrows = 0
    digitproducts = 0
    for a,b,l,r in product(range(5),range(5),rows,rows):
        A,B = layers(l,a),layers(r,b)
        target=(0,0)
        for i,j in product(range(2),repeat=2):
            target = add(target,mul(mul(l[i],r[j]),y[i][j]))
        target = div(target,(2**(a+b),0))
        obtained=(0,0)
        for (c,u),(d,v) in product(A,B):
            z=(0,0)
            for i,j in product(range(2),repeat=2):
                z=add(z,(u[i]*v[j]*y[i][j][0],u[i]*v[j]*y[i][j][1]))
            obtained=add(obtained,mul(mul(c,d),z))
            digitproducts += 1
        assert obtained==target
        # If instead y has rational entries, the transfer to the rational
        # coordinate must be applied to products of matrix entries.
        proj = sum((l[i][0]*r[j][0]-l[i][1]*r[j][1])*y[i][j][0]
                   for i,j in product(range(2),repeat=2))
        back = sum(mul(c,d)[0]*sum(u[i]*v[j]*y[i][j][0] for i,j in
                                   product(range(2),repeat=2))
                   for (c,u),(d,v) in product(A,B))
        assert back==F(proj,2**(a+b))
        pairrows+=1
    return dict(dyadic_row_pairs=pairrows, signed_row_products=digitproducts)


def sparse_errors():
    # Model independent cutoffs, exact equality, final scalar rounding.
    # For each block length l, S_l + H_l + L_l = 3^l with H_l very large.
    # A bound on the absolute value of every discarded word would fail.
    delta=F(1,4)
    a,J,bp,p=24,28,128,2
    cases=words=low_cancellation=0
    for m in range(1,6):
        for lengths in product((2,3,5),repeat=m):
            n=sum(lengths)
            high=low=retained=F(0)
            low_abs=F(0)
            c = [((3**l-2**(bp*l))-F(1,2**(a*l)),2**(bp*l),F(1,2**(a*l)))
                 for l in lengths]
            for pattern in product(range(3),repeat=m):
                words+=1
                term=prod(r[t] for r,t in zip(c,pattern))
                lo=sum(l for l,k in zip(lengths,pattern) if k==2)
                hi=sum(l for l,k in zip(lengths,pattern) if k==1)
                if lo > delta*n:
                    low+=term
                    low_abs+=abs(term)
                elif hi > delta*n:
                    assert bp*hi-J*(n-hi) > p*n
                    assert term % 2**(p*n)==0
                    high+=term
                else:
                    retained+=term
            assert abs(low)<=F(1,2**(p*n)) and high % 2**(p*n)==0
            assert low+high+retained==3**n
            low_cancellation += (low_abs>1)
            # A non-dyadic coefficient obtained by selecting the source 5^n.
            den=2**(9*n)
            exact=retained/5**n
            rounded=F(round(exact*den),den)
            new_low=low+(exact-rounded)*5**n
            assert abs(new_low)<=F(1,2**n)
            assert rounded*5**n+high+new_low==3**n
            cases+=1
    return dict(prescribed_length_lists=cases, patterns=words,
                low_tails_with_sum_of_absolute_values_above_one=low_cancellation)


def seeds():
    # Use genuinely interleaved seeds on the original positions.
    from random import Random
    rng = Random(142371)
    count=0
    for b,q0 in product(range(1,10),range(1,13)):
        q=max(b,q0)
        for n in range(q,6*q+1):
            positions=list(range(n))
            rng.shuffle(positions)
            parts=[]
            while positions:
                k=rng.randint(1,b)
                parts.append(set(positions[:k]))
                positions=positions[k:]
            blocks=[]
            buf=set()
            for a in parts:
                buf.update(a)
                if len(buf)>=q:
                    blocks.append(buf)
                    buf=set()
            blocks[-1].update(buf)
            assert sum(len(h) for h in blocks)==n
            assert all(q0<=len(h)<=3*q for h in blocks)
            assert all(sum(a<=h for h in blocks)==1 for a in parts)
            # Also reverse the order of the J-batching in Appendix B.
            J=5
            left=set()
            restored=[]
            for k in range(1,b+1):
                matching=[sorted(a) for a in parts if len(a)==k]
                while len(matching)>=J:
                    batch=matching[:J]
                    matching=matching[J:]
                    newseed=list(zip(*batch))
                    assert len(newseed)==k
                    restored.append({j for unit in newseed for j in unit})
                for a in matching:
                    left.update(a)
            assert len(left)<=(J-1)*b*(b+1)//2
            assert all(sum(a<=h for h in restored+[left])==1 for a in parts)
            count+=1
    return dict(seed_and_remainder_regroupings=count)


def regular_covers():
    # For a cyclic group of order m, integral H^2 is invariants modulo
    # the norm image. In a transitive permutation module, each basis
    # vector maps to |stabilizer| times the all-ones generator.
    tests=0
    for m in range(2,35):
        for d in (1,m):
            for i in range(d):
                e=[int(j==i) for j in range(d)]
                norm=[sum(e[(j-g)%d] for g in range(m)) for j in range(d)]
                assert norm==[m//d]*d
            index=norm[0]
            assert index==(m if d==1 else 1)
            tests+=1
    return dict(cyclic_permutation_modules=tests)


if __name__ == '__main__':
    print(json.dumps({f.__name__: f() for f in (
        trace_tests, nilpotent_checks, pencil, signed_digits, sparse_errors,
        seeds, regular_covers)}, indent=2, sort_keys=True))
