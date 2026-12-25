#!/usr/bin/env python3
"""Finite calculations for the number-field construction in Proposition 5.11."""
from itertools import permutations, product
from json import dumps
from math import gcd, lcm, prod
from check_site import check


def prime_divisors(n):
    return [p for p in range(2,n+1)
            if n%p == 0 and all(p%t for t in range(2,p))]


def power_part(n,p):
    out = 1
    while n % p == 0:
        out *= p
        n //= p
    return out


def plus(a,b):
    return tuple(x+y for x,y in zip(a,b))


def scale(c,a):
    return tuple(c*x for x in a)


def ideal_products(ds,q):
    # Coordinates of x(d_i x^i) reduced against the proposed ideal basis.
    n = ds[0]
    return [ds[i] % ds[i+1] for i in range(len(ds)-1)] + [(ds[-1]*n*q)%n]


def check_order(ds):
    d, n = len(ds), ds[0]
    check(all(e>1 for e in ds) and all(a%b==0 for a,b in zip(ds,ds[1:])))
    q = next(k for k in range(2,n+2) if n%k and prime_divisors(k)==[k])
    check(not any(ideal_products(ds,q)))
    check((n*q) % q == 0 and (n*q) % (q*q) and 1-4*n<0)
    unit = [tuple(int(i==j) for j in range(d)) for i in range(d)]
    zero = (0,)*d
    def mul(a,b):
        out = [0]*d
        for i,j in product(range(d), repeat=2):
            out[(i+j)%d] += a[i]*b[j]*(1 if i+j<d else n*q)
        return tuple(out)
    def mulB(a,b):
        # Pairs of coefficient vectors in 1,u. Here u^2=u-n.
        v = mul(a[1],b[1])
        return (plus(mul(a[0],b[0]),scale(-n,v)),
                plus(plus(mul(a[0],b[1]),mul(a[1],b[0])),v))
    def quotient(a):
        return tuple(x%e for x,e in zip(a,ds))
    def evaluate(a,c,m):
        return tuple(x%m for x in plus(a[0],scale(c,a[1])))
    I_basis=[scale(z,v) for z,v in zip(ds,unit)]
    A = [(x,zero) for x in unit]+[(zero,x) for x in I_basis]
    B = [(x,zero) for x in unit]+[(zero,x) for x in unit]
    for x,y in product(unit,I_basis):
        check(quotient(mul(x,y))==zero)
    for x,y in product(A,repeat=2):
        check(quotient(mulB(x,y)[1])==zero)
    for x,y in product(A,B):
        check(quotient(mulB(x,y)[1])==quotient(mul(x[0],y[1])))
    # Finite ring C/I. An element is idempotent if and only if it is
    # fixed by squaring in the quotient. Count them without using support.
    finite = list(product(*(range(z) for z in ds)))
    check(len(finite) == prod(ds))
    idem = [x for x in finite if quotient(mul(x,x))==x]
    pp = prime_divisors(n)
    check(len(idem) == 2**len(pp))
    local = {}
    for p in pp:
        # Hom(C/I,F_p) and the restrictions of the two maps B -> F_p.
        roots = [x for x in range(p)
                 if (x**d-n*q)%p==0 and all(z*x**i%p==0 for i,z in enumerate(ds))]
        check(roots==[0])
        left = [evaluate(a,0,p)[0] for a in A]
        right = [evaluate(a,1,p)[0] for a in A]
        check(left==right)
        check([evaluate(b,0,p)[0] for b in B] != [evaluate(b,1,p)[0] for b in B])
        types = tuple(v for z in ds if (v:=power_part(z,p))>1)
        pgroup = [v for v in finite if
                  all((x*power_part(n,p))%e==0 for x,e in zip(v,ds))]
        check(len(pgroup)==prod(types))
        local[str(p)] = dict(types=types, size=len(pgroup))
    check(prod(row['size'] for row in local.values())==len(finite))
    # Exhaustively lift the specified root, not only at prime powers.
    root = 0
    modulus = 1
    roots = []
    for exponent in range(1,7):
        m = n*modulus
        lifts = [root+modulus*j for j in range(n)]
        admissible = [x for x in lifts if (x*x-x+n)%m==0
                      and gcd(1-x,m)==gcd(2*x-1,m)==1]
        check(len(admissible)==1)
        root = admissible[0]
        roots.append(root)
        modulus=m
        check(root%n==0)
        # On the second factor of the tensor square, inverting 1-(1-c)
        # inverts c, hence n, since 1-c is a unit.
        check(gcd(root,m)==n)
        inv = pow(2*root-1,-1,m)
        for a in B:
            first,second=evaluate(a,root,m),evaluate(a,1-root,m)
            recovered = tuple((x-y)*inv%m for x,y in zip(first,second))
            check(recovered==a[1])
        for a in A:
            delta=plus(evaluate(a,root,m),scale(-1,evaluate(a,1-root,m)))
            check(quotient(delta)==zero)
        for a,b in product(B,repeat=2):
            ab=mulB(a,b)
            for t in (root,1-root):
                check(evaluate(ab,t,m)==tuple(x%m for x in
                          mul(evaluate(a,t,m),evaluate(b,t,m))))
    return dict(invariant_factors_descending=ds,q=q,order_rank=2*d,
                size=len(finite),idempotents=len(idem),local_components=local,
                selected_roots_mod_n_to_powers_1_through_6=roots,
                split_product_tests=2*len(roots)*len(B)**2)


def orbit_test(ds):
    # Enumerate permutations, including noncyclic groups. Retain precisely
    # those preserving every composition with the fixed loop group.
    group=list(product(*(range(n) for n in ds)))
    m=len(group)
    table=[[group.index(tuple((u+v)%n for u,v,n in zip(a,b,ds)))
            for b in group] for a in group]
    maps=[f for f in permutations(range(m))
          if all(f[table[a][b]]==table[a][f[b]] for a in range(m) for b in range(m))]
    check(len(maps)==m)
    def orbit(f):
        return {tuple(tuple(table[v][x] for x in arrow) for arrow in f) for v in range(m)}
    classes=[]
    for num_points in (1,2):
        functors=set(product(maps,repeat=num_points))
        cells=[]
        while functors:
            cell=orbit(min(functors))
            check(cell<=functors and len(cell)==m)
            functors-=cell
            cells.append(cell)
        classes.append(cells)
    check([len(x) for x in classes]==[1,m])
    # Compute all element orders in the resulting quotient under composition.
    cells=classes[1]
    loc={rep:i for i,cell in enumerate(cells) for rep in cell}
    identity=(tuple(range(m)),)*2
    orders=[]
    for cell in cells:
        f=min(cell)
        z=identity
        for k in range(1,m+1):
            z=tuple(tuple(u[v[i]] for i in range(m)) for u,v in zip(f,z))
            if loc[z]==loc[identity]:
                orders.append(k)
                break
    expected=[lcm(*(n//gcd(x,n) for x,n in zip(a,ds))) for a in group]
    check(sorted(orders)==sorted(expected))
    return dict(invariant_factors_descending=ds,classes_by_generic_points=[1,m],
                regular_equivariant_permutations=len(maps),element_orders=sorted(orders))


if __name__=='__main__':
    groups=[(2,),(3,),(4,),(6,),(2,2),(4,2),(4,4),(6,2),(2,2,2),
            (8,4,2),(9,3,3),(12,6,2),(18,6,3),(30,6,2)]
    cases=[check_order(g) for g in groups]
    orbits=[orbit_test(g) for g in groups if prod(g)<=8]
    # Negative control. With (2,4) in the wrong order, x times 2 does
    # not lie in the sublattice generated by 2 and 4x.
    check(ideal_products((2,4),3)==[2,0])
    print(dumps(dict(orders=cases,orbit_tests=orbits,
                     split_product_tests=sum(x['split_product_tests'] for x in cases),
                     additive_groups_checked=len(cases)),sort_keys=True,indent=2))
