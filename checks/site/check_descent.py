#!/usr/bin/env python3
"""Finite site tests on the two examples with all three ranks equal to 3.

Localize at 2. Bit masks for points are 1 for the generic point, 2 for
the full experiment over 2, and 4,8 for the two singleton experiments.
All nonempty opens contain the generic point. We count independent
variables for constant F2 readings and also test the integrality condition
for the actual scalar sheaf with values Z_(2) and Q.
"""
from check_site import check
from itertools import product, combinations_with_replacement
from collections import Counter
from json import dumps

opens = (0,1,3,7,11,15)
V = (0,1,2,3)  # additive F_2^2, addition is xor


def covering_relations():
    # A basic symbol is an input mask, paired with the valuation of f.
    # Here 99 represents f=0. The other cases are units and f=2.
    symbols = list(product((1,2,3),(0,1,99)))
    def U(a,f):
        if f==99:
            return 0
        if f==1:
            return 1
        return {1:7,2:11,3:3}[a]
    tests=0
    for A,f in symbols:
        for subset in range(1<<len(symbols)):
            union=0
            ideal=99
            for j,(B,g) in enumerate(symbols):
                if subset>>j&1:
                    union|=U(B,g)
                    # v_2 of the generator of the sum of g I(B|A)
                    ideal=min(ideal,g+int((A&B)!=B))
            by_points = (U(A,f)&union)==U(A,f)
            by_ideal = f==99 or ideal==0 or (f>0 and ideal<99)
            check(by_points==by_ideal,(A,f),subset)
            tests+=1
    return tests


def components(n, pairs):
    parent=list(range(n))
    def find(j):
        while parent[j]!=j:
            parent[j]=parent[parent[j]]
            j=parent[j]
        return j
    for i,j in pairs:
        parent[find(i)]=find(j)
    return len({find(j) for j in range(n)})


def site_cases(independent):
    # Quotient maps on the two closed singleton experiments. For each
    # open meeting the closed fibre the colimit is the quotient of V by
    # the sum of the kernels of the singleton maps in that open.
    kernels={0:V,1:V,3:(0,),7:(0,1),11:(0,3) if independent else (0,1)}
    kernels[15]=tuple(sorted({a^b for a in kernels[7] for b in kernels[11]}))
    q={u:tuple(min(x^k for k in kernels[u]) for x in V) for u in opens}
    def tau(v,u,x):
        return q[u][x] if v&2 else 0
    stats=Counter()
    for w in opens:
        for v in opens:
            for u in opens:
                if (w&v)!=w or (v&u)!=v:
                    continue
                for x in set(q[w]):
                    check(tau(v,u,tau(w,v,x))==tau(w,u,x))
                    stats['composition_tests']+=1

    # Every action on one or two elements, plus the regular action for V.
    # Action tables are indexed by representatives in V.
    objects=[]
    for u in opens[1:]:
        objects.append((u,((0,),)*4))
        for linear in V:
            perm=tuple(tuple(e ^ (bin(g & linear).count('1')%2) for e in (0,1)) for g in V)
            if all(perm[g]==perm[0] for g in kernels[u]):
                objects.append((u,perm))
        if u==3:
            objects.append((u,tuple(tuple(x^g for x in V) for g in V)))
    stats['objects']=len(objects)

    def arrows_to(U,E):
        for W,A in objects:
            if W&U != W:
                continue
            for f in product(E[0],repeat=len(A[0])):
                if all(f[A[x][b]]==E[tau(W,U,x)][f[b]] for x in V for b in A[0]):
                    yield (W,A,f)
    def covers(n,pieces,U):
        hits=[0]*n
        for w,a,f in pieces:
            for i in f:
                hits[i]|=w
        return all(z==U for z in hits)

    # Over each nonempty overlap, equality of readings for the two
    # pullbacks to the fibre product identifies exactly the variables
    # with the same target image. This includes each self-intersection.
    def equalizer_dimension(pieces,invariant):
        pairs=[]
        representatives={}
        n=0
        for w,A,f in pieces:
            for e,image in enumerate(f):
                pairs.append((n+e, representatives.setdefault(image,n+e)))
                if invariant:
                    pairs.extend((n+e,n+A[x][e]) for x in V)
            n+=len(f)
        return components(n,pairs)

    for u,E in objects:
        arrows=list(arrows_to(u,E))
        n=len(E[0])
        expected=components(n, ((i,E[x][i]) for i in E[0] for x in V))
        stats['arrows']+=len(arrows)
        for first,second in combinations_with_replacement(arrows,2):
            pieces=(first,) if first==second else (first,second)
            if not covers(n,pieces,u):
                continue
            stats['covers']+=1
            check(equalizer_dimension(pieces,False)==n)
            check(equalizer_dimension(pieces,True)==expected)
            stats['descent_equalizers']+=2
            # Each target is hit. Thus the restriction is injective.
            # Equality of dimensions checks surjectivity onto each equalizer.
            # For actual scalars, restrictions Z_(2) -> Q are injective.
            # If the target contains the closed full point then each target
            # entry is hit over that point. Each class of readings therefore
            # has an integral representative, even if other entries live in Q.
            if u & 2:
                anchored={i for v,B,f in pieces if v&2 for i in f}
                check(anchored==set(E[0]))
                stats['scalar_integrality_checks']+=1
            for w,A,g in arrows:
                pulled=[]
                for v,B,f in pieces:
                    # Elements of A x_E B, projected to A.
                    proj=tuple(i for i in A[0] for j in B[0] if g[i]==f[j])
                    pulled.append((v&w,None,proj))
                check(covers(len(A[0]),pulled,w))
                stats['base_changes']+=1
    stats['order_Q_of_entire_space']=len(set(q[15]))
    check(stats['order_Q_of_entire_space']==(1 if independent else 2))
    return dict(stats)


if __name__ == '__main__':
    print(dumps(dict(basic_cover_tests=covering_relations(),
                     equal_lines=site_cases(False),independent_lines=site_cases(True)),
                indent=2,sort_keys=True))
