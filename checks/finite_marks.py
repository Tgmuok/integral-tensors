#!/usr/bin/env python3
"""Exact checks for marked input maps in Section 12 (standard library)."""
from itertools import product
from math import gcd
from random import Random
import json

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")


def grid(p, j):
    q = p**j
    vec = list(product(range(q), repeat=2))
    forms = list(product(range(q), repeat=4))
    zero = (0, 0)
    def add(a, b, u=1, v=1):
        return ((u*a[0]+v*b[0]) % q, (u*a[1]+v*b[1]) % q)
    def span(a, b):
        return frozenset(add(a, b, u, v) for u, v in vec)
    gen = {span(a,b):(a,b) for a,b in product(vec, repeat=2)}
    marks = list(gen)
    ind = {a:i for i,a in enumerate(marks)}
    def dot(a, b):
        return (a[0]*b[0]+a[1]*b[1]) % q
    ann = {a:frozenset(x for x in vec if all(dot(x,y)==0 for y in a)) for a in marks}
    for a,b in ann.items():
        assert ann[b]==a and len(a)*len(b)==q*q
    def mv(c, x):
        return (dot(c[:2],x),dot(c[2:],x))
    def mm(a,b):
        x=mv(a,b[::2])
        y=mv(a,b[1::2])
        return (x[0],y[0],x[1],y[1])
    def tr(a):
        return (a[0],a[2],a[1],a[3])
    images = {a:tuple(ind[frozenset(mv(a,x) for x in w)] for w in marks) for a in forms}
    assert images[(1,0,0,1)]==tuple(range(len(marks)))
    for a,b in product(forms,repeat=2):
        assert images[mm(a,b)]==tuple(images[a][x] for x in images[b])
    def val(x):
        return sum(x % p**k == 0 for k in range(1,j+1))
    def depths(a):
        rows = [[mv(a,x) for x in gen[w]] for w in marks]
        return [[min(val(dot(x,y)) for x,y in product(gen[w],r))
                     for r in rows] for w in marks]
    records = {a:depths(a) for a in forms}
    flags = {a:sum(((1<<u)-1)<<(j*k) for k,u in
                   enumerate(t for row in rec for t in row)) for a,rec in records.items()}
    total = 0
    isos = 0
    nonprim = 0
    for a in forms:
        scalars = {tuple(m*x%q for x in a) for m in range(q)}
        units = {tuple(m*x%q for x in a) for m in range(q) if gcd(m,p)==1}
        for b in forms:
            assert (flags[a]&~flags[b]==0)==(b in scalars)
            assert (flags[a]==flags[b])==(b in units)
            total += 1
            isos += int(b in units)
            nonprim += int(all(x%p==0 for x in a))
    random=Random(20261225+q)
    count=0
    for a in forms:
        for _ in range(9):
            u=random.choice(forms)
            v=random.choice(forms)
            b=mm(tr(u),mm(a,v))
            pulled=[[records[a][i][k] for k in images[v]] for i in images[u]]
            assert records[b]==pulled
            count+=1
    return dict(modulus=q, marked_submodules=len(marks), double_annihilators=len(ann),
        composed_map_pairs=len(forms)**2, form_pairs=total, isomorphic_pairs=isos,
        pairs_with_nonprimitive_first_form=nonprim, pullbacks=count)


def pencil():
    p=7
    r=3
    q=p
    for j in range(1,33):
        assert (r*r-2)%q==0 and gcd(2*r,q)==1
        # Coefficientwise verification of A(x,y) P=P diag(x+ry,x-ry).
        for x,y in ((1,0),(0,1)):
            for v in (r,-r):
                assert (x*v+2*y-v*(x+v*y))%q==0
                assert (y*v+x-(x+v*y))%q==0
        roots=[r+k*q for k in range(p) if ((r+k*q)**2-2)%(p*q)==0]
        assert len(roots)==1
        r=roots[0]
        q*=p
    return dict(prime=p, checked_depths=32)


if __name__=="__main__":
    print(json.dumps({"finite_marks":[grid(2,1),grid(3,1),grid(2,2)],
                      "nonsplit_pencil":pencil()},indent=2,sort_keys=True))
