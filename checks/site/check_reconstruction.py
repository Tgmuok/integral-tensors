#!/usr/bin/env python3
"""Lifting, character diagrams, saturation and precision."""
from collections import Counter
from itertools import combinations, permutations, product
from json import dumps
from math import gcd, prod
from random import Random
from check_site import check
from check_examples import transfer_dimension


def dual_numbers():
    """Multiply by units in (Z/n)[t]/t^2 and test preservation of constants."""
    cases = []
    for p, a in [(2, 1), (2, 2), (2, 3), (3, 1), (3, 2), (5, 1), (7, 1)]:
        n = p**a
        elements = set(product(range(n), repeat=2))
        constants = {(x, 0) for x in range(n)}
        units, lifts = set(), set()
        for r, s in elements:
            def mul(z):
                x, y = z
                return (r*x % n, (s*x + r*y) % n)
            value = {mul(z) for z in elements}
            if value == elements:
                units.add((r, s))
                if {mul(z) for z in constants} == constants:
                    lifts.add((r, s))
        # Aut of the original character group Z/n acts via integer multiplication.
        expected = {(b, 0) for b in range(n) if gcd(n, b) == 1}
        check(lifts == expected and (1, 1) in units-lifts)
        check(len(units) == n*len(lifts))
        cases.append(dict(p=p, a=a, scalar_automorphisms=len(units),
                          preserving_character_subgroup=len(lifts)))
    return cases


def fm(x, y):
    """F4 = F2[z]/(z^2+z+1). XOR is addition, 2 represents z."""
    return (x if y&1 else 0) ^ ((((x<<1)&3) ^ (3 if x&2 else 0)) if y&2 else 0)


def matvec(M, v):
    a,b,c,d = M
    x,y = v
    return fm(a,x)^fm(b,y), fm(c,x)^fm(d,y)


def test_diagrams():
    """Two labelled character injections F2 -> F2^2, extended to F4."""
    gl = [M for M in product(range(4), repeat=4)
          if fm(M[0],M[3]) != fm(M[1],M[2])]
    gl2 = [M for M in gl if max(M) < 2]
    check(len(gl)==180 and len(gl2)==6)
    one = ((0,1),(1,0),(1,1))
    diagrams = list(product(one, repeat=2))
    base = set(product(range(2),repeat=2))
    stats=Counter()
    for source, target in product(diagrams, repeat=2):
        extended, preserved = [], []
        lines = [{(fm(a,x),fm(a,y)):a for a in (1,2,3)} for x,y in target]
        for M in gl:
            images = [matvec(M,v) for v in source]
            if all(u in line for u,line in zip(images,lines)):
                extended.append(M)
                # Recover the two maps on one-dimensional stalks as well.
                legs = [line[u] for u,line in zip(images,lines)]
                if legs==[1,1] and {matvec(M,v) for v in base}==base:
                    preserved.append(M)
        raw = [M for M in gl2 if tuple(matvec(M,v) for v in source)==target]
        check(bool(raw)==bool(extended) and preserved==raw,source,target)
        check(bool(raw)==((source[0]==source[1])==(target[0]==target[1])))
        stats['diagram_pairs']+=1
        stats['isomorphic_pairs']+=bool(extended)
        stats['F4_isomorphisms']+=len(extended)
        stats['preserving_F2']+=len(preserved)
    return stats


keys = tuple(product(range(3), repeat=3))


def tensor(n, c):
    t = {k:0 for k in keys}
    for i,j,k in ((0,0,0),(0,1,1),(1,0,2),(1,2,0),(2,0,1),(2,1,0)):
        t[i,j,k] = 1 if i==0 else n
    t[2,2,0] = c*n
    return t


def flatten(t, leg):
    m = [[0]*9 for _ in range(3)]
    for k,z in t.items():
        i,j = k[:leg]+k[leg+1:]
        m[k[leg]][3*i+j]=z
    return m


def minor(m,rows,cols):
    return sum((-1)**sum(a>b for a,b in combinations(perm,2)) *
               prod(m[r][c] for r,c in zip(rows,perm))
               for perm in permutations(cols))


def smith(m):
    """All determinantal divisors for a 3 by 9 integer matrix."""
    divisors=[1]
    for k in (1,2,3):
        d=gcd(*(minor(m,r,c) for r in combinations(range(3),k)
                for c in combinations(range(9),k)))
        check(d>0 and d%divisors[-1]==0)
        divisors.append(d)
    return tuple(y//x for x,y in zip(divisors,divisors[1:]))


def saturate(rows, p):
    """If rows are dependent mod p, replace a row by a primitive combination / p.

    The three independent rows become a basis of the local saturation when
    there is no remaining relation modulo p. No pivot pattern is prescribed.
    """
    m=[row[:] for row in rows]
    count=0
    while True:
        for i in range(3):
            for tail in product(range(p), repeat=2-i):
                v=(0,)*i+(1,)+tail
                r=[sum(a*b for a,b in zip(v,col)) for col in zip(*m)]
                if not any(b%p for b in r):
                    m[i]=[b//p for b in r]
                    count+=1
                    check(count<20)
                    break
            else:
                continue
            break
        else:
            return m,count


def mix(t, leg, i, j, r):
    """Apply a unimodular shear on an input, leaving the output unchanged."""
    s=t.copy()
    for k in keys:
        if k[leg]==i:
            s[k]+=r*t[k[:leg]+(j,)+k[leg+1:]]
    return s


def lattice_signature(t,p,a,stats):
    n=p**a
    entries = [(i,(j,k),v) for (i,j,k),v in t.items() if v]
    for leg in (1,2):
        check(transfer_dimension(entries,(3,3,3),leg)==1)
        stats['rational_transfer_solves']+=1
    matrices=[flatten(t,i) for i in range(3)]
    rows=matrices[0]
    for i in (1,2):
        check(all(x%n==0 for x in rows[i]))
    # Normalize the proposed full output lattice and test surjectivity mod p.
    unit=[rows[0]]+[[x//n for x in row] for row in rows[1:]]
    check(saturate(unit,p)[1]==0)
    # Compute both saturated singleton images modulo the full image.
    # The external leg is the complement of the singleton.
    annihilators=[]
    for external in (2,1):
        basis,k=saturate(matrices[external],p)
        check(k==a)
        stats['p_division_steps']+=k
        gens={(row[3+j]%n,row[6+j]%n) for row in basis for j in range(3)}
        lines={(x,y) for x,y in product(range(n),repeat=2)
               if all((x*u+y*v)%n==0 for u,v in gens)}
        check(len(lines)==n)
        annihilators.append(lines)
    stats['tensors']+=1
    return annihilators


def precision():
    rng=Random(20261224)
    stats=Counter()
    pairs=[]
    for p,a in [(2,1),(2,2),(2,3),(2,4),(3,1),(3,2),(3,3),(5,1),(5,2),(7,1)]:
        n=p**a
        orders={}
        for c in sorted({-1,0,1,n,n+1} | {p**i for i in range(a)}):
            t=tensor(n,c)
            diag=[smith(flatten(t,k)) for k in range(3)]
            check(diag==[(1,n,n),(1,1,n),(1,1,n)])
            stats['integer_smith_forms']+=3
            sig=lattice_signature(t,p,a,stats)
            x,y=sig
            check(x=={(0,i) for i in range(n)})
            check(y=={((-c*i)%n,i) for i in range(n)})
            orders[c]=len(x&y)
            check(orders[c]==gcd(n,c))
            stats['H2_intersections']+=1
            mixed=mix(mix(t,1,2,0,1),2,2,1,-1)
            check(sig==lattice_signature(mixed,p,a,stats))
            stats['unimodular_input_changes']+=1
            for _ in range(3):
                perturbed={k:z+n*n*rng.randint(-4,4) for k,z in mixed.items()}
                check(sig==lattice_signature(perturbed,p,a,stats))
                stats['perturbations_mod_p_to_2a']+=1
        u=p**(a-1)
        left,right=tensor(n,0),tensor(n,u)
        check(gcd(*(left[k]-right[k] for k in keys))==p**(2*a-1))
        check(orders[0]==p**a and orders[u]==p**(a-1))
        pairs.append(dict(p=p,a=a,common_precision=2*a-1,
                          H2_orders=[orders[0],orders[u]]))
    return dict(counts=stats,sharp_pairs=pairs)


if __name__=='__main__':
    print(dumps(dict(dual_numbers=dual_numbers(),diagram_descent=test_diagrams(),
                     precision=precision()),indent=2,sort_keys=True))
