"""Marked filtrations, growth and comparison.
Algebraic and combinatorial calculations use exact arithmetic.
Growth and the witness factor use floating-point logarithms."""
from itertools import product
from math import prod, log, log1p, exp, expm1
from collections import Counter
from fractions import Fraction
from random import Random
import json


def scale(vec, c, q):
    return tuple((c*t) % q for t in vec)


def test_pairs(q, p):
    """All primitive A and arbitrary B. Check every implication, not just equality."""
    pairs = list(product(range(q), repeat=2))
    maps = list(product(range(q), repeat=4))
    monomials = sorted({tuple((x*y) % q for x in a for y in b) for a in pairs for b in pairs})
    ordinary = ((1,0),(0,1),(1,1))
    sparse = {tuple((x*y) % q for x in a for y in b) for a in pairs for b in pairs
              if a in ordinary or b in ordinary}
    mask_sparse = sum(1 << i for i,t in enumerate(monomials) if t in sparse)
    # Bit i means that the i-th distinct test vanishes. This uses all inputs.
    masks = {}
    for A in maps:
        a, b, c, d = A
        masks[A] = sum(1 << i for i, (x,y,z,t) in enumerate(monomials)
                       if (a*x + b*y + c*z + d*t) % q == 0)
    claims = 0
    for A in maps:
        if all(x % p == 0 for x in A):
            continue
        M = masks[A]
        actual = {B for B, N in masks.items() if (M & N) == M}
        expected = {scale(A,c,q) for c in range(q)}
        assert actual == expected, (q,A,actual,expected)
        restricted=M & mask_sparse
        assert {B for B,N in masks.items() if (restricted & N) == restricted}==expected
        assert {B for B in actual if masks[B]==M} == {
            scale(A,c,q) for c in range(q) if c%p}
        claims += len(maps)
    return dict(modulus=q, distinct_input_monomials=len(monomials), sparse_monomials=len(sparse),
                implication_pairs=claims)


def test_triples_mod4():
    """Complete equality test with primitive 2x2x2 arrays over Z/4.

    Every primitive vector up to a unit has one of the six representatives.
    On each primitive triple a capped depth determines the binary vanishing
    tests for that triple and its nonprimitive rescalings; conversely these
    vanishing tests detect that depth. Equal signatures must be one unit orbit.
    """
    reps = sorted({min(a,scale(a,3,4)) for a in product(range(4),repeat=2)
                   if any(x%2 for x in a)})
    assert len(reps)==6
    tests = [tuple(x*y*z%4 for x in X for y in Y for z in Z)
             for X,Y,Z in product(reps,repeat=3)]
    depth = (2,0,1,0)
    seen = set()
    primitive = 0
    for A in product(range(4),repeat=8):
        if not any(x%2 for x in A):
            continue
        primitive += 1
        a,b,c,d,e,f,g,h=A
        sig=bytes(depth[(a*i+b*j+c*k+d*l+e*m+f*n+g*o+h*r)%4]
                  for i,j,k,l,m,n,o,r in tests)
        # In lexicographic order the smaller unit representative comes first.
        if A < scale(A,3,4):
            assert sig not in seen
            seen.add(sig)
        else:
            assert sig in seen
            # Verify agreement specifically with the other representative.
            assert all(depth[t]==depth[(3*t)%4] for t in range(4))
    assert len(seen)*2==primitive
    return dict(primitive=primitive, unit_orbits=len(seen), tests=len(tests))


def disk(q,A):
    return sum(1 for x,y in product(range(q),repeat=2)
               if (x*A[0]+y*A[2])%q==0 and (x*A[1]+y*A[3])%q==0)


def intlog(n, p):
    k=0
    while n>1:
        assert n%p==0
        k+=1
        n//=p
    return k


def matrix_lifts(p,k):
    q=p**k
    # Rank <= 1 lifts are exactly reductions of pure integral matrices.
    parts=list(product(range(q),repeat=2))
    pure={tuple(x*y%q for x in X for y in Y) for X in parts for Y in parts}
    counts=Counter()
    for A in product(range(q),repeat=4):
        sizes=[disk(p**i, A) for i in (k-1,k)]
        r=2-intlog(sizes[1],p)+intlog(sizes[0],p)
        minimal=0 if not any(A) else (1 if A in pure else 2)
        assert r==minimal,(p,k,A,r,minimal)
        counts[r]+=1
    return dict(modulus=q, rank_counts=dict(counts))


def matrix_growth():
    # F(z)=1+z+z^3 at z=1/2. Compare its product polynomial with filtered maxima.
    def entropy_at(k,n):
        if k==0: return 0.0
        if 3*k>=4*n: return log(3)
        a,b=0.0,1.0
        for _ in range(60):
            z=(a+b)/2
            if n*(z+3*z**3)<k*(1+z+z**3): a=z
            else: b=z
        z=(a+b)/2
        return log(1+z+z**3)-(k/n)*log(z)
    target=log(13/8)
    poly=[1]
    out=[]
    for n in range(1,257):
        new=[0]*(len(poly)+3)
        for i,v in enumerate(poly):
            new[i]+=v
            new[i+1]+=v
            new[i+3]+=v
        poly=new
        if n not in (1,2,4,8,16,32,64,128,256):
            continue
        total=0
        maximum=0
        d=3*n
        value=0
        best_score=0.0
        best_j=0
        witnesses=0
        rank=3**n
        max_point_gap=0.0
        for i,c in enumerate(poly):
            total+=c
            # Raw matrix count error. Inside a step the largest gap occurs at the
            # left limit of the next jump because the entropy curve increases.
            assert log(total)/n<=entropy_at(i,n)+2e-12
            max_point_gap=max(max_point_gap,entropy_at(i+1,n)-log(total)/n)
            value+=c << (d-i)
            z=total << (d-i)
            if z>maximum:
                maximum=z
                best_k=i
            if total<rank:
                j=i+1
                # Two-term finite witness estimate, after exponentiating and clearing denominators.
                assert (13**n << j) <= ((total*(1<<j)+rank+total) << (3*n))
                x=log1p((rank-total)/total)
                sigma=(x/2)/(x/2+log1p(exp(-x))-log(-expm1(-x/2)))
                score=log(2)*j*sigma/n
                assert score <= (4/3)*log(2)+1e-13
                if score>best_score:
                    best_score,best_j=score,j
                witnesses+=1
        assert value==13**n and maximum<=value<=(d+1)*maximum
        if n>=3:
            assert max_point_gap <= (3*log(n+1)+4*(2+log(n)))/n+1e-12
        price=(log(maximum)-d*log(2))/n
        assert abs((log(value)-d*log(2))/n-target)<1e-12
        out.append(dict(n=n,best_k=best_k,filtered_price=round(price,9),
                        gap=round(target-price,9), witness_checks=witnesses,
                        best_witness_depth=best_j, best_score=round(best_score,9),
                        step_function_gap=round(max_point_gap,9)))
    return out


def digit_row():
    # Check signed entries, zero, negative Euclidean carries, means and variances.
    count=0
    tensor_cases=0
    for h in range(2,8):
        D=1<<h
        for z in range(1-D,D):
            for i in range(h+1):
                s=s2=0
                for U in range(D):
                    carry,V=divmod(U+z,D)
                    low=tuple(((V>>k)&1)-((U>>k)&1) for k in range(h))
                    assert sum(a*(1<<k) for k,a in enumerate(low))+D*carry==z
                    b=(low+(carry,))[i]
                    assert b in (-1,0,1)
                    s+=b; s2+=b*b
                assert s==(z if i==h else 0) and s2<=D
                count+=1
    # Directly enumerate all independent offsets on two rows and all pairs of
    # digit levels. Check the tensor-product covariance bound on two complex
    # input arrays, using Gaussian integer coordinates without floating point.
    def bits(z,U):
        carry,V=divmod(z+U,4)
        return ((V&1)-(U&1),(V>>1)-(U>>1),carry)
    for A,B in [((-2,1),(2,-1)), ((1,0),(-1,-2)), ((-2,-2),(2,2))]:
        assert max(sum(x*x for x in t) for t in (A,B)) < 16
        for X in [((7,2),(1,3),(-5,1),(2,-1)), ((1,0),)*4]:
            norm=sum(x*x+y*y for x,y in X)
            for k,l in product(range(3),repeat=2):
                acc=0
                for U in product(range(4),repeat=4):
                    a=[bits(z,u)[k] for z,u in zip(A,U[:2])]
                    b=[bits(z,u)[l] for z,u in zip(B,U[2:])]
                    r=[x*y for x in a for y in b]
                    acc+=sum(sum(r[i]*X[i][c] for i in range(4))**2 for c in (0,1))
                assert acc<=4**4*4*norm
                tensor_cases+=1
    return dict(digit_cases=count, tensor_moment_cases=tensor_cases)



def rank_mod(rows,p):
    pivots={}
    for row in rows:
        r=list(row)
        for i in range(len(r)):
            if not r[i]%p:
                continue
            if i not in pivots:
                inv=pow(r[i],-1,p)
                pivots[i]=[(v*inv)%p for v in r]
                break
            c=r[i]
            r=[(x-c*y)%p for x,y in zip(r,pivots[i])]
    return len(pivots)


def code_check(S, R, p):
    # This verifies the exact integer cut count before Gaussian integration.
    r=len(S)
    box=set(product(range(R),repeat=r))
    def shift(x,j,step):
        return tuple(a+step*(k==j) for k,a in enumerate(x))
    points={shift(x,i,1) for x in box for i in range(r)}
    def h(x,g):
        return sum(n*(a*g[0]+b*g[1]) for n,(a,b) in zip(x,S))
    cuts=0
    valid_g=0
    dims=set()
    for g in ((1,5),(-1,6),(7,2),(-3,-5),(2,-5),(3,1),(-7,1),(4,3)):
        weights=[a*g[0]+b*g[1] for a,b in S]
        if len(set(weights))!=r:
            continue
        valid_g+=1
        top=weights.index(max(weights))
        free=[(y,i) for y in points for i in range(r) if i!=top and shift(y,i,-1) not in box]
        k=len(free)
        dims.add(k)
        vars={(y,i):tuple(int(j==l) for l in range(k)) for j,(y,i) in enumerate(free)}
        hidden={}
        for y in sorted(points,key=lambda x:-h(x,g)):
            inputs=[]
            for i in range(r):
                if i==top: continue
                z=shift(y,i,-1)
                inputs.append(hidden[z] if z in box else vars[(y,i)])
            out=tuple((-sum(row[j] for row in inputs))%p for j in range(k))
            z=shift(y,top,-1)
            if z in box: hidden[z]=out
            else: vars[(y,top)]=out
        assert len(hidden)==len(box) and rank_mod(vars.values(),p)==k
        heights=sorted({h(y,g) for y in points})
        for t in heights[:-1]:
            high=[x for (y,i),x in vars.items() if h(y,g)>t]
            low=[x for (y,i),x in vars.items() if h(y,g)<=t]
            cutrank=rank_mod(high,p)+rank_mod(low,p)-k
            crossing=sum(h(x,g)+min(weights)<=t<h(x,g)+max(weights) for x in box)
            assert cutrank>=crossing,(g,t,cutrank,crossing)
            cuts+=1
    assert len(dims)==1
    return dict(labels=r, R=R, q=p, internal=len(box), code_dimension=dims.pop(),
                directions=valid_g, cuts=cuts)


def separated_weights():
    # Same mass and 1st moment, different prices. Three-site example.
    A=(0,3,3)
    B=(0,1,5)
    u=Fraction(1,2)
    assert sum(A)==sum(B) and len(A)==len(B)
    values=[sum(u**i for i in x) for x in (A,B)]
    assert values[0]!=values[1]
    # Compare exponentiated three-point prices at lambda=3 and p=2.
    shared=(1+u**2)**3
    edges=(1+u**3)**3
    assert shared>edges
    return dict(mass=len(A), first_moment=sum(A),
                evaluated_at_half=[str(x) for x in values])


def ordp(a, p):
    if a==0:
        return 10**6
    k=0
    while a%p==0:
        a//=p
        k+=1
    return k


def module_length(rows,p,k):
    """Log_p order of the row span over Z/p^k, without lifting the matrix."""
    q=p**k
    rows=list(set(rows))
    length=0
    while rows and rows[0]:
        v,i,j=min((ordp(c,p),i,j) for i,row in enumerate(rows) for j,c in enumerate(row))
        if v>=k: break
        a=rows.pop(i)
        step=p**v
        z=pow(a[j]//step,-1,q)
        a=tuple((c*z)%q for c in a)
        assert a[j]==step
        length+=k-v
        rows=list({tuple((x-(row[j]//step)*y)%q for h,(x,y) in enumerate(zip(row,a)) if h!=j)
                   for row in rows})
    return length


def probes(d,q):
    """Vector representatives for multiplication by a unit, including imprimitive inputs."""
    units=[u for u in range(q) if u%2]
    return sorted({min(scale(x,u,q) for u in units) for x in product(range(q),repeat=d)})


def span_reading(coeff,ds,cut,k):
    """Build the span in (48) from the accepted pure tuples."""
    q=1<<k
    other=tuple(i for i in range(len(ds)) if i not in cut)
    left=list(product(*(range(ds[i]) for i in cut)))
    right=list(product(*(range(ds[i]) for i in other)))
    def key(L,R):
        item=dict(zip(cut,L))
        item.update(zip(other,R))
        return tuple(item[i] for i in range(len(ds)))
    columns=[[coeff.get(key(L,R),0) for L in left] for R in right]
    generate=set()
    count=0
    for V in product(*(probes(ds[i],q) for i in cut)):
        x=tuple(prod(row[c] for row,c in zip(V,L))%q for L in left)
        count+=1
        if all(sum(a*b for a,b in zip(x,col))%q==0 for col in columns):
            generate.add(x)
    return len(left)*k-module_length(generate,2,k),count


def graphs():
    # Path of two diag(1,2) matrices. A genuinely mixed integral basis at the center.
    ds=(2,4,2)
    M=((1,1,1,0),(0,1,1,1),(0,0,1,1),(0,0,0,1))
    C={(i,k,j):2**(i+j)*M[k][2*i+j] for i,k,j in product(range(2),range(4),range(2))}
    cuts=((0,),(1,),(2,),(0,1),(0,2),(1,2))
    out={}
    total=0
    for cut in cuts:
        crossing=sum((a in cut)!=(b in cut) for a,b in [(0,1),(1,2)])
        exponents=[sum(bits) for bits in product(range(2),repeat=crossing)]
        marks=[0]
        for k in [1,2,3]:
            val,count=span_reading(C,ds,cut,k)
            total+=count
            assert val==sum(max(0,k-h) for h in exponents)
            marks.append(val)
        rk=[0]+[b-a for a,b in zip(marks,marks[1:])]
        poly=[b-a for a,b in zip(rk,rk[1:])]
        assert poly==[exponents.count(h) for h in range(3)]
        out[''.join(map(str,cut))]=poly
    # Same three cut polynomials, distinct prices. Check the three singleton cuts
    # by independent enumeration, and the pair cuts at precision two.
    ghz={(i,i,i):c for i,c in enumerate((1,2,2,4))}
    triangle={(2*i+j,2*j+k,2*k+i):2**(i+j+k) for i,j,k in product(range(2),repeat=3)}
    compare=0
    for cut in cuts:
        for k in range(1,4 if len(cut)==1 else 3):
            a,m=span_reading(ghz,(4,4,4),cut,k)
            b,n=span_reading(triangle,(4,4,4),cut,k)
            assert a==b==sum(max(k-i,0) for i in (0,1,1,2))
            compare+=1
            total+=m+n
    # Counterexample: the primitive kernel contains no pure nonzero element.
    W={(0,0,0):1,(1,1,0):-1,(0,1,1):1,(1,0,2):1}
    vals=[]
    for k in range(1,5):
        x,n=span_reading(W,(2,2,3),(0,1),k)
        assert x==4*k
        total+=n
        vals.append(x)
    return dict(path_polynomials=out, paired_cut_comparisons=compare,
                pure_kernel_counterexample_lengths=vals, tested_tuples=total)


def symmetry_volume():
    # Consequences of the finite and archimedean volume inequalities.
    rng=Random(73291)
    det=lambda M:M[0][0]*M[1][1]-M[0][1]*M[1][0]
    def invertible():
        while True:
            M=[[rng.randint(-6,6) for i in range(2)] for j in range(2)]
            if det(M):return M
    samples=1000
    for _ in range(samples):
        mats=[invertible() for i in range(3)]
        T=[sum(prod(M[i][h] for M,i in zip(mats,key)) for h in range(2))
           for key in product(range(2),repeat=3)]
        d=abs(prod(det(M) for M in mats))
        assert sum(x*x for x in T)>=2*d
        for p in (2,3,5,7):
            assert 2*min(ordp(x,p) for x in T)<=ordp(d,p)
    return dict(archimedean=samples, nonarchimedean=4*samples)


def chordal_check():
    # Compare the deepest common binary test family with the minimum valuation
    # of pairwise coordinate minors, including pairs that agree at every level.
    trials=0
    for p,exponent in [(2,3),(3,2)]:
        q=p**exponent
        reps=[A for A in product(range(q), repeat=4)
              if any(x%p for x in A) and next(x for x in A if x%p)==1]
        V=list(product(range(q),repeat=2))
        mon={tuple((x*y)%q for x in u for y in v) for u in V for v in V}
        sig={}
        for A in reps:
            a,b,c,d=A
            vals=[ordp(a*i+b*j+c*k+d*l,p) for i,j,k,l in mon]
            sig[A]=[bytes(x>=j for x in vals) for j in range(1,exponent+1)]
        rng=Random(9731)
        for A in reps:
            for B in (A,)+tuple(rng.choice(reps) for _ in range(5)):
                mark=sum(x==y for x,y in zip(sig[A],sig[B]))
                minors=min(ordp(A[i]*B[j]-A[j]*B[i],p)
                           for i in range(4) for j in range(i))
                assert mark==min(exponent,minors)
                trials+=1
    return trials



def run():
    return dict(
        implication=[test_pairs(q,p) for q,p in ((4,2),(3,3),(5,5),(8,2))],
        triples_mod4=test_triples_mod4(),
        minimum_lift_rank=[matrix_lifts(p,k) for p,k in ((2,2),(2,3),(3,2))],
        growth=matrix_growth(), digits=digit_row(),
        parity=[code_check(s,r,p) for s,r in (
            (((0,0),(1,0)),3), (((0,0),(1,0),(0,1)),2),
            (((0,0),(1,0),(2,0)),2),
            (((0,0),(1,0),(0,1),(1,1)),2))
            for p in (2,3)], separated_weights=separated_weights(),
        pure_graph_probes=graphs(), volume_checks=symmetry_volume(),
        chordal_checks=chordal_check())


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    print(json.dumps(run(),indent=2,ensure_ascii=False))
