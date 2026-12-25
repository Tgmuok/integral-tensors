#!/usr/bin/env python3
"""Field extensions, height and the fixed-prime criterion."""
from itertools import product, combinations
from collections import Counter
from fractions import Fraction
import json, random
if not __debug__:
    raise RuntimeError("Run Python without -O to keep all assertions enabled.")

# Exact arithmetic in the Gaussian integers.
Z=(0,0)
ONE=(1,0)
def add(z,w):
    return (z[0]+w[0],z[1]+w[1])
def neg(z):
    return (-z[0],-z[1])
def sub(z,w):
    return add(z,neg(w))
def mul(z,w):
    return (z[0]*w[0]-z[1]*w[1],z[0]*w[1]+z[1]*w[0])
def norm(z):
    return z[0]**2+z[1]**2
def divide_exact(z,w):
    q=mul(z,(w[0],-w[1]))
    m=norm(w)
    return None if (q[0]%m or q[1]%m) else (q[0]//m,q[1]//m)
def order(z,w):
    assert z!=Z
    a=0
    while True:
        x=divide_exact(z,w)
        if x is None:
            return a
        a+=1
        z=x
def power(z,n):
    a=ONE
    for _ in range(n):
        a=mul(a,z)
    return a

def residue_test(p,pi,f,j):
    """Original-domain tests, extension-domain candidates, incl. e=2 and f=2."""
    e=order((p,0),pi)
    mod=power(pi,j)
    q=norm(pi); assert q==p**f
    digits=[(i,h) for i in range(p) for h in range(p if f==2 else 1)]
    assert len(digits)==q
    def digit_rep(z):
        l=0
        for k in range(j):
            for a,d in enumerate(digits):
                tail=divide_exact(sub(z,d),pi)
                if tail is not None:
                    l+=a*q**k
                    z=tail
                    break
            else:
                raise AssertionError((z,pi))
        return l
    reps=[Z]
    for k in range(j):
        reps=[add(mul(x,pi),d) for x in reps for d in digits]
    N=len(reps)
    assert N==q**j and list(map(digit_rep,reps))==list(range(N))
    grid=[[digit_rep(mul(a,b)) for b in reps] for a in reps]
    plus=[[digit_rep(add(a,b)) for b in reps] for a in reps]
    local_order=p**((j+e-1)//e)
    orig=[digit_rep((i,0)) for i in range(local_order)]
    assert len(set(orig))==local_order
    assert all((digit_rep((i,0))==0)==(i%local_order==0) for i in range(4*local_order))
    # All bilinear zero tests on the original ring.
    tests=sorted(set(tuple(grid[a][b] for a in x for b in y)
                     for x in product(orig, repeat=2) for y in product(orig, repeat=2)))
    all_B=list(product(range(N),repeat=4))
    def zero_mask(A):
        a,b,c,d=(grid[i] for i in A)
        mask=0
        for bit,(i,h,k,l) in enumerate(tests):
            if plus[plus[a[i]][b[h]]][plus[c[k]][d[l]]]==0:
                mask|=1<<bit
        return mask
    b_masks=[zero_mask(B) for B in all_B]
    checks=0
    for A in product(orig,repeat=4):
        if not any(i%q for i in A):
            continue
        am=zero_mask(A)
        predicted={tuple(grid[u][i] for i in A) for u in range(N)}
        actual={B for B,bm in zip(all_B,b_masks) if am & bm == am}
        assert len(actual)==N and predicted==actual, (p,j,A)
        checks+=len(all_B)
    return dict(p=p,e=e,f=f,j=j,old_modulus=local_order,ring_order=N,unique_tests=len(tests),
                primitive_A_all_B=checks)

def stalk_and_primitive():
    # 3 is inert in Q(i). The additive group of the extension quotient is (Z/3)^2.
    r=residue_test(3,(3,0),2,1)
    cardinal=norm((3,0))
    assert cardinal==9
    characters={tuple((a*x+b*y)%3 for x in range(3) for y in range(3))
                for a in range(3) for b in range(3)}
    assert len(characters)==cardinal
    # At p=2, pi=1+i, j=2, A(x,y)=xy and B=pi*A agree on all OLD zero tests.
    pi=(1,1)
    assert order((2,0),pi)==2 and order(pi,pi)==1
    for x,y in product(range(8),repeat=2):
        z=(x*y,0)
        assert (divide_exact(z,(2,0)) is not None)==(divide_exact(mul(pi,z),(2,0)) is not None)
    assert divide_exact(pi,(2,0)) is None and divide_exact(mul(pi,pi),(2,0)) is not None
    return dict(inert_test=r, scalar_extension_stalk_size=cardinal,
                rebuilt_stalk_size=cardinal**2, ramified_old_input_pairs=64,
                distinguishing_new_input="x=1+i, y=1")

def weighted_projection():
    # Tr_{Q(i)/Q}((1-ri)z/2)=a+rb on z=a+bi.  At the split prime v over 5
    # with i=2 (mod 5), Hensel lifts choose r. A cheap rank-one Z can project to rank two.
    r=2
    rows=[]
    for j in range(1,31):
        m=5**j
        if j>1:
            lifts=[r+d*(m//5) for d in range(5) if ((r+d*(m//5))**2+1)%m==0]
            assert len(lifts)==1
            r=lifts[0]
        assert (r*r+1)%m==0
        assert order((-r,1),(2,-1))>=j
        z=[ONE,(0,1),(0,1),(-1,0)]
        assert mul(z[0],z[3])==mul(z[1],z[2])
        projected=[a+r*b for a,b in z]
        target=[1,r,r,r*r]
        assert all((x-y)%m==0 for x,y in zip(projected,target))
        assert target[0]*target[3]==target[1]*target[2]
        det=projected[0]*projected[3]-projected[1]*projected[2]
        assert det!=0 and det%m==0
        if j<=3: rows.append(dict(depth=j,r=r,projected_determinant=det))
    return dict(depths=30,examples=rows,projected_rank=2,source_rank=1,optimal_lift_rank=1)

def chunk_projection():
    # In the order Z[i,theta] with theta^2=theta+1, over Z[i], project to 1.
    # Numerators suffice: the common powers of 2 in denominators are unchanged.
    def ringmul(x,y):
        a,b=x; c,d=y
        return add(mul(a,c),mul(b,d)), add(add(mul(b,d),mul(a,d)),mul(b,c))
    def fold(seq):
        z=(ONE,Z)
        for a in seq: z=ringmul(z,a)
        return z
    T=(Z,ONE)
    assert ringmul(T,T)[0]==ONE and T[0]==Z
    rng=random.Random(238191)
    def gaussian():
        return tuple(rng.randrange(-3,4) for _ in range(2))
    cases=0; terms=0
    for chunks,parties in [(2,1),(2,2),(2,3),(3,2),(4,2)]:
        for _ in range(45):
            scalar=(gaussian(),gaussian())
            blocks=[[[(gaussian(),gaussian()) for _ in range(parties)]
                     for _ in range(rng.randrange(1,4))] for _ in range(chunks)]
            target=fold([scalar]+[x for b in blocks for row in b for x in row])[0]
            matrices=[fold([row[q] for row in b]) for b in blocks for q in range(parties)]
            weights=[fold([scalar]+[T]*j)[0] for j in range(len(matrices)+1)]
            y=Z
            for choices in product(range(2),repeat=len(matrices)):
                t=weights[sum(choices)]
                for m,i in zip(matrices,choices):
                    t=mul(t,m[i])
                y=add(y,t); terms+=1
            assert y==target
            for a in (1,5,18):
                factor=((2**a,0),Z)
                assert ringmul(factor,fold([scalar]+matrices))[0]==mul(factor[0],target)
            cases+=1
    return dict(block_schedules=cases,expanded_terms=terms)

def degrees_and_slopes():
    # For 2-by-2 matrices, compare local contributions above each prime.
    # Check product formula exponents for all possible nonzero determinants, and the
    # squared archimedean bound 4*Norm(det A) <= (Frobenius norm squared)^2.
    vals=list(product(range(-2,3),repeat=2))
    dets=set()
    squares={a:norm(a) for a in vals}
    nonsing=0
    tight=0
    for a,b,c,d in product(vals,repeat=4):
        delta=sub(mul(a,d),mul(b,c))
        if delta==Z: continue
        nonsing+=1
        dets.add(delta)
        gap=(squares[a]+squares[b]+squares[c]+squares[d])**2-4*norm(delta)
        assert gap>=0
        tight+=gap==0
    table={}
    def vp(m,p):
        assert m>0
        j=0
        while m%p==0: j+=1; m//=p
        return j
    for p in range(2,max(map(norm,dets))+1):
        if any(p%r==0 for r in range(2,p)): continue
        if p==2:
            places=[((1,1),2,1)]
        elif p%4==3:
            places=[((p,0),1,2)]
        else:
            a,b=next((a,b) for a in range(1,p) for b in range(1,p) if a*a+b*b==p)
            places=[((a,b),1,1),((a,-b),1,1)]
        assert sum(Fraction(e*f,2) for w,e,f in places)==1
        for w,e,f in places:
            assert order((p,0),w)==e and norm(w)==p**f
        table[p]=places
    for z in dets:
        m=norm(z)
        back=1
        for p,places in table.items():
            # weighted first derivative of loss divided by log p (rank=2).
            lhs=sum(Fraction(e*f,2)*Fraction(order(z,w),2*e) for w,e,f in places)
            assert lhs==Fraction(vp(m,p),4)
            back*=p**int(4*lhs)
        assert back==m
    return dict(nonsingular=nonsing, distinct_determinants=len(dets),
                prime_weight_checks=len(table)*len(dets),archimedean_equalities=tight)

def five_legs():
    """Independently read valuations from every nonzero minor of a cut.
    Use the eight nonzero entries of each matching in Proposition 8.3.
    """
    from functools import lru_cache
    @lru_cache(maxsize=None)
    def det(rows):
        if len(rows)==1: return rows[0][0]
        return sum((-1)**c*a*det(tuple(r[:c]+r[c+1:] for r in rows[1:]))
                   for c,a in enumerate(rows[0]) if a)
    def exponents(matrix,p):
        h,w=len(matrix),len(matrix[0]); vmin=[0]
        for r in range(1,min(h,w)+1):
            best=None
            for rows in combinations(matrix,r):
                for cols in combinations(range(w),r):
                    d=det(tuple(tuple(row[c] for c in cols) for row in rows))
                    if not d: continue
                    v=0
                    while d%p==0: d//=p; v+=1
                    best=v if best is None else min(v,best)
            if best is None: break
            vmin.append(best)
        return [b-a for a,b in zip(vmin,vmin[1:])]
    records=[]; total=0
    for match in [((1,2),(3,4)),((1,3),(2,4))]:
        entries={}
        for h,x,y in product(range(2),repeat=3):
            key=[h]+[None]*4
            for (i,j),r in zip(match,(x,y)): key[i]=key[j]=2*h+r
            entries[tuple(key)]=2**(h+x+y)
        assert entries.get((0,0,0,1,1),0)==(2 if match[0]==(1,2) else 0)
        counts=Counter()
        for bit in range(1,31):
            U={i for i in range(5) if bit>>i&1}
            k=sum((a in U)!=(b in U) for a,b in match)
            split={(tuple(x for i,x in enumerate(v) if i in U),
                    tuple(x for i,x in enumerate(v) if i not in U)):z for v,z in entries.items()}
            rows=sorted({t[0] for t in split}); cols=sorted({t[1] for t in split})
            mat=tuple(tuple(split.get((a,b),0) for b in cols) for a in rows)
            for p in [2,3]:
                lhs=exponents(mat,p)
                rhs=sorted(sum(t) for t in product([0,1],repeat=k+1)) if p==2 else [0]*2**(k+1)
                assert lhs==rhs, (match,bit,p,lhs,rhs)
                total+=1
            counts[k]+=1
        records.append(dict(match=match,cut_counts=dict(counts),H_over_log2=4+sum(b-a for a,b in match)))
    assert [q['H_over_log2'] for q in records]==[6,8]
    return dict(cut_prime_checks=total,by_matching=records)

def fixed_marginal():
    # Binary tree with fair cylinder masses. At level J the reading is 1 except
    # over the all-zero prefix. The limit gives reading 1 on the whole support,
    # while every prefix of the zero path gives zero.
    tested=0
    for J in range(1,14):
        for m in range(1,J+1):
            E_m=Fraction(2**m-1,2**m)
            E_J=Fraction(2**J-1,2**J)
            actual=Fraction(sum(0<word<2**(J-m) for word in range(2**J)),2**J)
            assert actual==E_J-E_m and actual<=1-E_m
            tested+=1
    return dict(inequalities_checked=tested, exceptional_path="000...", limiting_mass=0)

def trace_forms():
    """Split Q(i)/Q after restricting every input.  Test the two coefficient
    basis elements.  Multiplying by 2**r clears idempotent denominators."""
    I=(0,1)
    tested=0
    for r in range(2,7):
        bits=list(product((0,1),repeat=r))
        for z in (ONE,I):
            values=[2*mul(z,power(I,sum(b)))[0] for b in bits]
            for signs in product((-1,1),repeat=r):
                u=Z
                for b,a in zip(bits,values):
                    v=(a,0)
                    for j,flag in enumerate(b):
                        if flag:
                            v=mul(v,(0,-signs[j]))
                    u=add(u,v)
                expected=(mul((2**r,0),(z[0],signs[0]*z[1]))
                          if len(set(signs))==1 else Z)
                assert u==expected
                tested+=1
    return dict(gaussian_idempotent_components=tested)

def orbit_exposure():
    """Finite vector model of the separating monomial in Section 17.
    D is the nonnormal subgroup generated by the swap of 1 and 2 in S3."""
    from itertools import permutations,combinations_with_replacement
    def subgroup(x):
        return {x,(x[1],x[0],x[2])}
    def dot(a,b):
        return sum(i*j for i,j in zip(a,b))
    checks=separated=0
    for a in combinations_with_replacement(range(5),3):
        vectors=set(permutations(a))
        for u,v in product(vectors,repeat=2):
            # For u the smaller putative point, take its row itself as exponents.
            left=max(dot(u,t) for t in subgroup(u))
            right=max(dot(u,t) for t in subgroup(v))
            assert left==dot(u,u)
            assert (left<=right)==(u in subgroup(v))
            separated+=int(left>right)
            checks+=1
    return dict(ordered_pairs=checks,separated=separated)

def fixed_prime_arithmetic():
    """Matrix variant of Rodgers, Proposition 2.6, using integer comparisons.
    The last loop checks the rounding identity."""
    from math import comb
    tested=bounds=rescales=0
    for r in range(2,13):
        for t in range(1,10):
            m=2**t
            j=r*t
            Q=2**j
            Y=[[m**(r-1+i-h) for h in range(r)] for i in range(r)]
            X=[[Y[i][h] if i<=h else 0 for h in range(r)] for i in range(r)]
            assert all((X[i][h]-Y[i][h])%Q==0 for i,h in product(range(r),repeat=2))
            assert all(Y[i][h]==Y[i][r-1]*Y[0][h] for i,h in product(range(r),repeat=2))
            assert X[0][-1]==1
            # Multiplying by m I - J_r(0) gives Q I. X is triangular.
            assert all(m*X[i][h]-(X[i+1][h] if i+1<r else 0)==Q*(i==h)
                       for i,h in product(range(r),repeat=2))
            det=1
            for i in range(r):det*=X[i][i]
            assert det==Q**(r-1)
            normsq=sum(a*a for row in X for a in row)
            assert normsq==sum((u+1)*m**(2*u) for u in range(r))
            if normsq>=Q*Q:
                continue
            tested+=1
            for b in (1,2,3,5,7):
                z=2**b
                assert Q**(2*b)*r**(2*j)<=normsq**b*(r+1+z)**(2*j)
                bounds+=1
            # Restoring a power of 2 only reduces the exponent delta.
            for a in (0,1,2,4,9):
                scaled=normsq*2**(2*a)
                assert scaled < 2**(2*(j+a))
                assert normsq**(j+a)<=scaled**j
                rescales+=1
    rounding=0
    # For a single coordinate, the expansion is checked including negative signs.
    # rho = 1/3, threshold floor(k/3)+1; the modulus is N**ceil(2k/3).
    for N in range(2,27):
        for B in (-45,-8,-1,0,1,7,31):
            for v in (-3,-1,1,2,4):
                X=B+N*v
                for k in range(1,11):
                    ell=k-k//3
                    mk=N**ell
                    Bk=sum(comb(k,i)*B**i*(X-B)**(k-i) for i in range(k//3+1,k+1))
                    assert (X**k-Bk)%mk==0
                    vk=(X**k-Bk)//mk
                    for p in (2,3,5):
                        q=p**(6*k+1)
                        rk=q//mk
                        X1=q*vk+rk*Bk
                        assert (X1-rk*Bk)%q==0
                        assert X1*mk==q*X**k+(rk*mk-q)*Bk
                        assert abs(X1*mk-q*X**k)<=mk*abs(Bk)
                        rounding+=1
    return dict(accepted_matrices=tested,parameter_bounds=bounds,scale_checks=rescales,
                change_of_modulus_identities=rounding)

def run():
    obj=stalk_and_primitive()
    checks=[obj['inert_test'],residue_test(2,(1,1),1,2),residue_test(2,(1,1),1,3),
            residue_test(5,(2,-1),1,1)]
    return dict(scope="Exact arithmetic over finite sets of test cases.",
        fixed_prime=fixed_prime_arithmetic(),trace_forms=trace_forms(),orbit_exposure=orbit_exposure(),
        old_grid_checks=checks,total_pairs=sum(z['primitive_A_all_B'] for z in checks),
        errors_caught_by_examples={a:b for a,b in obj.items() if a!='inert_test'},
        weighted_projection=weighted_projection(),chunk_projection=chunk_projection(),
        gaussian_height=degrees_and_slopes(),original_example=five_legs(),fixed_marginal=fixed_marginal())
if __name__=="__main__":
    print(json.dumps(run(),ensure_ascii=False,indent=2,sort_keys=True))
