#!/usr/bin/env python3
"""Tests for §§22, 27, 30 and 31. Algebraic checks use integers and fractions."""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import gcd, log, comb, exp
import json

if not __debug__:
    raise RuntimeError("Use Python without -O.")


# Z[u], u^2=-5. The index is the gcd of the 2-rowed minors.
def times(x,y):
    a,b=x
    c,d=y
    return (a*c-5*b*d, a*d+b*c)


def index(*generators):
    rows=list(generators)+[times(x,(0,1)) for x in generators]
    return gcd(*(abs(a*d-b*c) for (a,b),(c,d) in combinations(rows,2)))


def quadratic():
    x=(2,0); y=(1,1); xy=times(x,y)
    assert index(x,y)==2
    square=[times(u,v) for u,v in product((x,y),repeat=2)]
    assert all(a%2==b%2==0 for a,b in square)
    assert index(*square)==index(x)==4
    assert index(xy)==24 and index(y)==6 and index(xy)//index(*square)==6
    # For the ideals above 3, u=+1 and u=-1 have distinct residues.
    assert (y[0]-y[1])%3==0 and (y[0]+y[1])%3!=0
    assert all(a*a+5*b*b!=2 for a,b in product(range(-2,3),repeat=2))
    tests=0
    for a,b in product(range(-4,5),repeat=2):
        if (a,b)==(0,0):continue
        c=(a,b); cx=times(c,x);cy=times(c,y)
        assert index(times(cx,cy))==6*index(cx,cy)**2
        assert index(cx)+index(cy)==5*index(cx,cy)
        tests+=1
    # Cylinder mass times valuation density, as a coefficient of log p.
    w2=F(2,2)*F(1,2*2)
    w3=F(1,2)*F(1,2*1)
    assert w2==w3==F(1,4)
    return dict(rescalings=tests,content_norm=2,normalized_determinant_norm=6,
                cylinder_log_coefficients={'2':str(w2),'3':str(w3)})


def jets():
    # t_k is the coefficient of t^(2k+1) in tanh(t).
    t=[F(1)]
    for k in range(1,8):
        t.append(-sum(t[i]*t[k-i-1] for i in range(k))/(2*k+1))
    assert all(x*(-1)**k>0 for k,x in enumerate(t))

    def coeff(ds,k):
        return -t[k-1]*sum(F(1,d**(2*k-1)) for d in ds)/(2*k*2**(2*k))
    a,b=coeff([4,1,1],1), coeff([4,2,2],1)
    assert (a,b,b-a)==(F(-9,32),F(-5,32),F(1,8))
    count=0
    for r in range(1,7):
        seen=set()
        for ds in combinations_with_replacement(range(1,8),r):
            # Recover the odd reciprocal moments and exponentiate their series.
            g=[F(0)]*(2*r+1)
            for k in range(1,r+1):
                moment=-coeff(ds,k)*2*k*2**(2*k)/t[k-1]
                g[2*k-1]=2*moment/(2*k-1)
            assert tuple(g) not in seen
            seen.add(tuple(g))
            series=[F(1)]
            for i in range(1,2*r+1):
                series.append(sum(k*g[k]*series[i-k] for k in range(1,i+1))/i)
            for d in ds:
                series=[a-b/d for a,b in zip(series,[F(0)]+series)]
            p=[F(1)]
            for d in ds:
                p=[a+b/d for a,b in zip(p+[F(0)],[F(0)]+p)]
            assert series==p+[F(0)]*r
            count+=1
    return dict(width_multisets=count,first_matching=str(a),second_matching=str(b),
                quadratic_difference=str(b-a),alternating_terms=len(t))


def threshold():
    # Numerical supplement: diag(1,2), distance 1.
    # n=4q^4 and j=2q^4-q^3. The kept ranks are exact integer sums.
    data=[]
    best=0.0
    for n in range(1,101):
        kept=0
        for j in range(1,n+1):
            kept+=comb(n,j-1)
            gap=n*log(2)-log(kept)
            if gap<=1e-10:continue
            sig=(gap/2)/(gap/2+log((1+exp(-gap))/(1-exp(-gap/2))))
            best=max(best,j/n*sig)
        assert best<=0.5+1e-12
    for q in range(1,9):
        n=4*q**4
        j=2*q**4-q**3
        s=1;term=1
        for i in range(1,j):
            term=term*(n+1-i)//i
            s+=term
        assert s<2**n
        x=n*log(2)-log(s)
        sigma=(x/2)/(x/2+log((1+exp(-x))/(1-exp(-x/2))))
        y=j/n*sigma
        assert 0<y<=0.5
        data.append([n,j,round(y,10)])
    return dict(maximum_over_first_100_powers=round(best,10),
        selected_scores_in_units_of_log2=data, limiting_slope_in_units_of_log2="1/2")


if __name__=='__main__':
    print(json.dumps(dict(quadratic=quadratic(),jets=jets(),threshold=threshold()),indent=2,sort_keys=True))
