#!/usr/bin/env python3
"""Finite-category calculations for the ambiguity of lifts.
The full point carries C_n. The two lower singleton experiments
and each of the one or two generic points carry the trivial group.
The conductor in the localized examples is n=p^a."""
from itertools import product, permutations
from json import dumps
from check_site import check
from check_examples import rank


def category(n, branches):
    z=2
    points=range(3+branches)
    # The category of regular objects has morphisms in the reverse order.
    def leq(x,y):
        return x==y or x<z<=y or x==z<y
    def order(x):
        return n if x==z else 1
    arrows=[(y,x,g) for y in points for x in points
            if leq(x,y) for g in range(order(x))]
    def compose(f,h):
        y,x,a=f
        w,y1,b=h
        check(y==y1)
        return (w,x,(a+b)%order(x))
    table={(f,g):compose(f,g) for f,g in product(arrows,repeat=2) if f[0]==g[1]}
    return list(points),arrows,table


def fixed_triplet(n,branches):
    pts,arrows,table=category(n,branches)
    z=2
    # Action on End(z) is fixed by the characters. Only the arrows
    # from a generic point to z can be permuted. Enumerate all
    # permutations, then test every composition in the table.
    functors=[]
    perms=list(permutations(range(n)))
    for family in product(perms,repeat=branches):
        functor={}
        for f in arrows:
            y,x,g=f
            a=family[y-3][g] if x==z and y>z else g
            functor[f]=(y,x,a)
        if all(table[functor[f],functor[g]]==functor[h] for (f,g),h in table.items()):
            functors.append(functor)
    # Enumerate all invertible components of candidate natural
    # transformations. Naturality is tested on all arrows.
    isos={}
    for i,F in enumerate(functors):
        for j,G in enumerate(functors):
            count=0
            for c in range(n):
                h={k:(k,k,c if k==z else 0) for k in pts}
                if all(table[h[x],F[y,x,a]]==table[G[y,x,a],h[y]]
                       for y,x,a in arrows):
                    count+=1
            isos[i,j]=count
    check(all(isos[i,i]==1 for i in range(len(functors))))
    check(max(isos.values())==1)
    # Compute isomorphism classes directly and then their composition table.
    idx=range(len(functors))
    orbit={i:frozenset(j for j in idx if isos[i,j]) for i in idx}
    check(all(orbit[i]==orbit[j] for i,j in isos if isos[i,j]))
    reps=sorted({min(v) for v in orbit.values()})
    check(len(reps)==n**(branches-1))
    def coord(F):
        return (F[pts[-1],z,0][2]-F[3,z,0][2])%n
    check(len({coord(functors[i]) for i in reps})==len(reps))
    check(all(coord(functors[i])==coord(functors[j]) for i,j in isos if isos[i,j]))
    for i,j in product(reps,repeat=2):
        F,G=functors[i],functors[j]
        FG={f:F[G[f]] for f in arrows}
        check(FG in functors)
        check(coord(FG)==(coord(F)+coord(G))%n)
    return dict(n=n,generic_points=branches,arrows=len(arrows),
                compositions=len(table),candidate_permutations=len(perms)**branches,
                functors=len(functors),natural_isomorphisms=sum(isos.values()),
                identity_lifts_up_to_isomorphism=len(reps),
                maximum_natural_automorphisms=max(isos[i,i] for i in idx))


def nonscalar_diagrams(branches, independent):
    """Fix the endomorphisms of a closed diagram C2 <- C2^2 -> C2.

    Composition with target endomorphisms forces the permutation of each
    Hom set to be a translation. Enumerate these translations and enforce
    every remaining composition and naturality equation.
    """
    z=2
    pts=range(3+branches)
    def group(x):
        return range((2,2,4)[x] if x<=z else 1)
    def q(y,x,v):
        if x==y: return v
        if y==z and x<z:
            return (v>>1)^(int(x==1 and independent)*(v&1))
        return 0
    arrows=[(y,x) for y in pts for x in pts if x<z<=y or x==z<y]
    triples=[(w,y,x) for w,y in arrows for t,x in arrows if y==t]
    functors=[]
    for values in product(*(group(x) for y,x in arrows)):
        shift=dict(zip(arrows,values))
        if all(shift[w,x]==shift[y,x]^q(y,x,shift[w,y]) for w,y,x in triples):
            functors.append(shift)
    components=list(product(*(group(x) for x in pts)))
    check(len(components)==16)
    orbits=set()
    for F in functors:
        orbit=set()
        for h in components:
            G={ (y,x):F[y,x]^h[x]^q(y,x,h[y]) for y,x in arrows }
            check(G in functors)
            orbit.add(tuple(G[a] for a in arrows))
        check(len(orbit)==len(components))
        orbits.add(frozenset(orbit))
    check(len(orbits)==4**(branches-1))
    check(sum(len(o) for o in orbits)==len(functors))
    return dict(generic_points=branches,kernels='distinct' if independent else 'equal',
                fixed_group_functors=len(functors),identity_lift_classes=len(orbits),
                size_of_each_orbit=len(components))


def centroid_dimension(d):
    """Compute the centroid over Q as a simultaneous linear equalizer."""
    t={(k,k,k):1 for k in range(3)}
    t[0,1,2]=d
    rows=[]
    for key in product(range(3),repeat=3):
        for j in (1,2):
            row={}
            for leg,sgn in [(0,1),(j,-1)]:
                for x in range(3):
                    coeff=sgn*t.get(key[:leg]+(x,)+key[leg+1:],0)
                    if coeff:
                        row[leg*9+key[leg]*3+x]=coeff
            rows.append(row)
    # Equal-index contractions give a unit minor on all three legs.
    for leg,i,k in product(range(3),repeat=3):
        index=[i,i,i]
        index[leg]=k
        check(t.get(tuple(index),0)==int(k==i))
    return 27-rank(rows)


if __name__=='__main__':
    cases=[fixed_triplet(n,b) for n in (2,3,4,5) for b in (1,2)]
    mixed=[nonscalar_diagrams(b,k) for b in (1,2) for k in (False,True)]
    ranks={str(d):centroid_dimension(d) for d in [0,1,2,2**31,3**15,5**9]}
    check(all(x==(3 if d=='0' else 1) for d,x in ranks.items()))
    print(dumps(dict(gluing=cases,mixed_diagrams=mixed,rational_centroid_dimensions=ranks),indent=2,sort_keys=True))
