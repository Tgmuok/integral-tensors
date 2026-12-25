#!/usr/bin/env python3
"""Checks for the norm, common denominators and the power mean in §§15, 17 and 19."""
from itertools import combinations_with_replacement, product
from math import comb, prod
from functools import lru_cache
import json

if not __debug__:
    raise RuntimeError("Use a Python interpreter without -O.")

# Z[a,z] with a^3=2 and z^2+z+1=0. First the 1 row, then the z row.
def term(i=0,j=0,c=1):
    t=[0]*6
    k=i%3
    m=c*2**(i//3)
    if j%3==2:
        t[k]=t[k+3]=-m
    else:
        t[k+3*(j%3)]=m
    return tuple(t)


one=term()
zero=(0,)*6


def add(*xs):
    return tuple(map(sum, zip(*xs))) if xs else zero


@lru_cache(maxsize=65536)
def mul(x,y):
    return add(*(term(i%3+j%3,i//3+j//3,s*t) for i,s in enumerate(x) if s
                 for j,t in enumerate(y) if t))


def times(*xs):
    a=one
    for x in xs:
        a=mul(a,x)
    return a


def auto(x,r=0,sign=1):
    # a -> z^r a, z -> z^sign.
    return add(*(term(i%3, r*(i%3)+sign*(i//3), a)
                 for i,a in enumerate(x) if a))


def rank_mod31(basis):
    # A nonzero determinant at a=4,z=5 mod 31 certifies independence in M.
    assert (4**3-2)%31==0 and (5**2+5+1)%31==0
    n=len(basis)
    rows=sorted({x for b in basis for x in b})
    assert len(rows)==n
    mat=[[sum(c*4**(i%3)*5**(i//3) for i,c in enumerate(b.get(x,zero)))%31
          for b in basis] for x in rows]
    for j in range(n):
        p=next(i for i in range(j,n) if mat[i][j])
        mat[j],mat[p]=mat[p],mat[j]
        inv=pow(mat[j][j],-1,31)
        for i in range(j+1,n):
            v=mat[i][j]*inv%31
            mat[i]=[(t-v*s)%31 for s,t in zip(mat[j],mat[i])]
    return n


def cubic():
    # A nonnormal cubic. The three embeddings are numbered 0,1,2.
    # Stabilizer of embedding 0 exchanges positions 1 and 2.
    co=[{(i,i):one} for i in range(2)]
    co.extend([{(0,1):one,(1,0):one},{(0,1):term(0,1),(1,0):term(0,2)}])
    norm=[{(i,i,i):one} for i in range(2)]
    for v,t in product(range(2),range(3)):
        norm.append({tuple(v if i!=j else 1-v for i in range(3)):term(t,t*j)
                     for j in range(3)})
    assert rank_mod31(co)==4 and rank_mod31(norm)==8
    bchecks=0
    for r,sign in product(range(3),(1,-1)):
        for basis,coords in [(norm,[0,1,2])]+([(co,[1,2])] if not r else []):
            for b in basis:
                for key,c in b.items():
                    image=[0]*len(coords)
                    for i,t in enumerate(coords):
                        image[coords.index((r+sign*t)%3)]=key[i]
                    assert b[tuple(image)]==auto(c,r,sign)
                    bchecks+=1
    # Y is a trilinear form over Q(a).
    y={idx:(i-2,i%3-1,i%4-2,0,0,0)
       for i,idx in enumerate(product(range(2),repeat=3))}
    def val(cols,embeddings):
        def summand(entries):
            kk,cc=zip(*entries)
            return times(*cc,*(auto(y[tuple(x)],r) for r,x in zip(embeddings,zip(*kk))))
        return add(*(summand(entries) for entries in product(*(x.items() for x in cols))))
    coentries={ii:val([co[i] for i in ii],[1,2]) for ii in product(range(4),repeat=3)}
    assert all(x[3:]==(0,)*3 for x in coentries.values())
    # Write each norm basis element in the 1 x cofactor basis using L-coordinates.
    # For a mixed pair solve s+t*z=c01 and s+t*z^2=c10.
    def split(b):
        out={}
        for j in (0,1):
            c=b.get((j,0,1),zero)
            a=c[:3]+(0,)*3
            t=c[3:]+(0,)*3
            for h,x in enumerate([b.get((j,0,0),zero),b.get((j,1,1),zero),a,t]):
                assert x[3:]==(0,)*3
                if x!=zero: out[j,h]=x
            assert add(a,mul(t,term(0,2)))==b.get((j,1,0),zero)
        return out
    change=[split(b) for b in norm]
    assert rank_mod31(change)==8
    direct=[]
    for ii in product(range(8),repeat=3):
        n=val([norm[i] for i in ii],[0,1,2])
        assert n[1:]==(0,)*5
        terms=[]
        for t in product(*(change[i].items() for i in ii)):
            coords,coef=zip(*t)
            l,h=zip(*coords)
            terms.append(times(*coef,y[l],coentries[h]))
        assert n==add(*terms)
        direct.append(n[0])
    assert any(direct)
    return dict(field='Q(a), a^3=2',galois_group='S3',basis_checks=bchecks,
                cofactor_entries_in_cubic=len(coentries),norm_entries_rational=len(direct),
                norm_factorization_entries=len(direct),ranks_mod_31=[4,8,8])


def means():
    lists=moments=sign_fail=0
    for d in range(1,8):
        for pairs in combinations_with_replacement(product(range(3),[1,2,3]),d):
            c=prod(y for x,y in pairs)
            v=[x*(c//y) for x,y in pairs]
            a=[sum(t**n for t in v) for n in range(d+2)]
            assert a[0]==d
            coeff=[1]
            for w in v:
                h=c-w
                coeff=[x+h*y for x,y in zip(coeff+[0],[0]+coeff)]
            q=[d]
            for n in range(1,d+2):
                m=sum((-1)**i*comb(n,i)*c**(n-i)*a[i] for i in range(n+1))
                assert m==sum((c-t)**n for t in v)
                q.append(m)
                assert max(v)**n<=a[n]<=d*max(v)**n
                if n>1:
                    assert d*a[n]**(n-1)>=a[n-1]**n
                if n<=d:
                    assert n*coeff[n]==sum((-1)**(i-1)*q[i]*coeff[n-i]
                                                for i in range(1,n+1))
                moments+=1
            ok=all(x<=y for x,y in pairs)
            assert ok==all(x>=0 for x in coeff)
            if not ok and a[1]<=d*c: sign_fail+=1
            lists+=1
    return dict(formal_lists=lists, exact_moments=moments,
                first_mean_insufficient=sign_fail)


if __name__=='__main__':
    print(json.dumps(dict(cubic=cubic(),ratios=means()),indent=2,sort_keys=True))
