#!/usr/bin/env python3
"""Finite models for lift classes in Theorem 5.9.
The first part varies the action on endomorphisms and tests the arrow
permutations before imposing the cohomology condition. The second computes
the cochain complex of a poset with a contravariant coefficient diagram."""
from collections import Counter
from itertools import combinations, permutations, product
from json import dumps
from check_site import check


def finite_lifts(p, r):
    # A top closed-fibre object z has endomorphisms C_p. Each of the
    # r generic points has Hom(-,z)=C_p. All other nonempty Hom sets
    # between distinct objects are singletons. Composition with an
    # endomorphism of z on the left acts on each incoming set by addition.
    C = tuple(range(p))
    permutations_C = list(permutations(C))
    aut = [b for b in permutations_C if b[0] == 0
           and all(b[(i+j) % p] == (b[i]+b[j]) % p for i in C for j in C)]
    check(len(aut) == p-1)
    total, marked, fibers, unmarked = 0, 0, [], 0
    for b in aut:
        inc = [f for f in permutations_C
               if all(f[(g+a) % p] == (b[g]+f[a]) % p for g in C for a in C)]
        families = set(product(inc, repeat=r))
        total += len(families)
        # Values of all characters C_p -> F_p, including their order.
        chars = [tuple(x*i % p for i in C) for x in C]
        transported = [tuple(chi[b[i]] for i in C) for chi in chars]
        fixes = transported == chars
        check(fixes == (b == C))
        if fixes:
            marked += len(families)
        # Naturality at every incoming arrow. At the closed point
        # the sole possible component is translation by v. Intertwining
        # different b's would contradict naturality on the loops.
        remaining = families.copy()
        orbits = []
        while remaining:
            f = min(remaining)
            translates = []
            for v in C:
                f2 = tuple(tuple((v+u) % p for u in h) for h in f)
                check(f2 in families)
                check(all((b[a]+v) % p == (v+b[a]) % p for a in C))
                translates.append(f2)
            check(sum(g == f for g in translates) == 1)
            orbit = set(translates)
            check(len(orbit) == p and orbit <= remaining)
            remaining -= orbit
            orbits.append(orbit)
        unmarked += len(orbits)
        if fixes:
            fibers.append(len(orbits))
    check(fibers == [p**(r-1)])
    check(marked == p**r and total == (p-1)*marked)
    check(unmarked == (p-1)*fibers[0])
    return dict(p=p, generic_points=r, permutations_tested_per_loop_map=len(permutations_C),
                all_object_fixing_functors=total, classes_before_fixing_characters=unmarked,
                functors_fixing_characters=marked, classes_fixing_characters=fibers[0],
                stabilizer_order=1)


def branch_exchange(p):
    # Encode an incoming arrow by (branch, label). For both lifts of
    # branch exchange conjugate each functor, then find its class by
    # naturality, without assuming a difference-coordinate formula.
    points = list(product((0,1),range(p)))
    C = tuple(range(p))
    arrows = [(i,g) for i in (0,1) for g in C]
    def translation(v,w):
        return {(i,g):(i,(g+(v,w)[i])%p) for i,g in arrows}
    families = {(v,w):translation(v,w) for v in C for w in C}
    def key(f):
        return tuple(f[z] for z in points)
    orbits = {}
    for j in C:
        for v in C:
            f = families[(j+v)%p,v]
            check(key(f) not in orbits)
            orbits[key(f)] = j
    check(len(orbits) == len(families) == p*p)
    swaps = []
    for b in (1,-1):
        sigma = {(i,a):(1-i,(b*a)%p) for i,a in points}
        for i,g in points:
            check(sigma[sigma[i,g]] == (i,g))
            for h in C:
                j,u = sigma[i,g]
                check(sigma[i,(g+h)%p] == (j,(u+b*h)%p))
        byclass = {}
        for f in families.values():
            conj = {z:sigma[f[sigma[z]]] for z in arrows}
            i,j = orbits[key(f)],orbits[key(conj)]
            check(byclass.setdefault(i,j) == j)
        permutation = [byclass[i] for i in C]
        check(permutation == [(-b*i)%p for i in C])
        swaps.append(dict(loop_multiplier=b,classes=permutation,
                          fixed_classes=sum(i==v for i,v in enumerate(permutation))))
    # In exponent notation the balanced chart has antidiagonal inertia.
    cosets = {}
    for j in C:
        for v in C:
            pair = ((j+v)%p,(-v)%p)
            check(pair not in cosets)
            cosets[pair] = j
    check(all(cosets[x,y] == cosets[y,x] for x in C for y in C))
    check([s['fixed_classes'] for s in swaps] == [1,p])
    return dict(p=p,lifts=swaps,balanced_chart_fixed_classes=p)


def root_mod_t(p, n=10):
    # First n coefficients of the root with constant term 1.
    c = [1]
    for i in range(1,n):
        rest = sum(c[j]*c[i-j] for j in range(1,i))
        c.append(((i == 1)-rest)*pow(2,-1,p) % p)
    square = [sum(c[j]*c[i-j] for j in range(i+1)) % p for i in range(n)]
    check(square == [1,1]+[0]*(n-2))
    check((2*c[0]) % p != 0 and c[1] != 0)
    # A tensor in the bases 1,v=tu of A and 1,u of B has columns
    # (1,0), (0,t), (0,t), (t^2(1+t),0). Evaluation of u at +/-c
    # respects multiplication. Verify the four columns to this precision.
    def mul(a,b):
        return [sum(a[j]*b[i-j] for j in range(i+1)) % p for i in range(n)]
    one, zero = [1]+[0]*(n-1), [0]*n
    t = [0,1]+[0]*(n-2)
    cols = [(one,zero),(zero,t),(zero,t),([0,0,1,1]+[0]*(n-4),zero)]
    for sign in (1,-1):
        u = [sign*x % p for x in c]
        values = [one,mul(t,u)]
        for (i,j),(a,b) in zip(product(range(2),repeat=2),cols):
            obtained = [(x+y) % p for x,y in zip(a,mul(b,u))]
            check(obtained == mul(values[i],values[j]))
    return dict(p=p,precision=n,root_coefficients=c,columns_at_both_roots=8)


def f2rank(rows):
    pivots = {}
    for row in rows:
        while row:
            p = row.bit_length()-1
            if p in pivots:
                row ^= pivots[p]
            else:
                pivots[p] = row
                break
    return len(pivots)


def orders(n):
    """All strict partial orders compatible with the chosen linear extension."""
    pairs = list(combinations(range(n),2))
    for mask in range(1 << len(pairs)):
        lt = {a for j,a in enumerate(pairs) if mask >> j & 1}
        if all((i,k) in lt for i,j in lt for h,k in lt if j == h):
            yield lt


def ncomponents(n,lt):
    remaining, parts = set(range(n)), []
    while remaining:
        queue = [remaining.pop()]
        part = set(queue)
        while queue:
            u = queue.pop()
            adj = {v for v in remaining if (u,v) in lt or (v,u) in lt}
            part |= adj
            remaining -= adj
            queue.extend(adj)
        parts.append(part)
    return len(parts)


def diagram(n,lt,kernels,second=False):
    # Each closed diagram has two incomparable lower objects with F2,
    # both below a greatest point with F2^2. Their projections may
    # coincide. Every open point lies over each closed diagram. The
    # open points have group 0, and may specialize to one another.
    nfib = 1+int(second)
    dim = [1,1,2]*nfib+[0]*n
    off = 3*nfib
    relations = {(i+off,j+off) for i,j in lt}
    for u in range(0,off,3):
        relations |= {(u,u+2),(u+1,u+2)}
    relations |= set(product(range(off),range(off,off+n)))
    relations = sorted(relations)
    triples = [(x,y,z) for x,y in relations for b,z in relations if b==y]
    C0 = {(x,i):j for j,(x,i) in enumerate(
        (x,i) for x,d in enumerate(dim) for i in range(d))}
    C1 = {(x,y,i):j for j,(x,y,i) in enumerate(
        (x,y,i) for x,y in relations for i in range(dim[x]))}
    def column(x,y,i):
        # Coordinate of Q_y used by row i of q_yx, or none.
        if not dim[y]:
            return None
        check(y%3==2 and x//3==y//3 and i==0)
        return x%3 if kernels=='distinct' else 0
    d0 = []
    for x,y,i in C1:
        j = column(x,y,i)
        d0.append((1 << C0[x,i]) ^ (0 if j is None else 1 << C0[y,j]))
    d1 = []
    for x,y,z in triples:
        for i in range(dim[x]):
            j = column(x,y,i)
            a, b = C1[x,z,i], C1[x,y,i]
            c = None if j is None else C1[y,z,j]
            check((d0[a]^d0[b]^(0 if c is None else d0[c])) == 0)
            d1.append((1 << a) ^ (1 << b) ^ (0 if c is None else 1 << c))
    h0 = len(C0)-f2rank(d0)
    h1 = len(C1)-f2rank(d0)-f2rank(d1)
    connected = ncomponents(n,lt)
    check(h0 == 2*nfib*int(n==0),n,lt,h0)
    check(h1 == 2*nfib*max(connected-1,0),n,lt,h1)
    return dict(open_points=n,components=connected,fibres=nfib,kernels=kernels,
                degree_zero_dimension=h0,degree_one_dimension=h1,
                automorphisms_per_lift=2**h0,classes=2**h1)


def all_diagrams():
    orders_by_size = Counter()
    checks = Counter()
    for n in range(1,6):
        for lt in orders(n):
            orders_by_size[n] += 1
            for kernel, second in product(('equal','distinct'),(False,True)):
                d = diagram(n,lt,kernel,second)
                checks[d['degree_one_dimension']] += 1
    check([orders_by_size[n] for n in range(1,6)] == [1,2,7,40,357])
    special = dict(empty_puncture_outside_theorem=diagram(0,set(),'distinct'),
                   two_maxima_one_component=diagram(3,{(0,1),(0,2)},'distinct'),
                   three_separate_points=diagram(3,set(),'distinct'),
                   two_fibres_same_two_points=diagram(2,set(),'equal',True))
    return dict(orders_by_size=dict(orders_by_size),nonempty_models=sum(checks.values()),
                h1_dimension_counts=dict(checks),diagnostic_examples=special)


if __name__=='__main__':
    primes = (3,5,7)
    cases = [finite_lifts(p,r) for p in primes for r in (1,2)]
    for p in primes:
        a,b = (x['classes_fixing_characters'] for x in cases if x['p']==p)
        # Over K and K' the two values are singletons, so a cartesian
        # square of sets would force a = b.
        check(a==1 and b==p and a!=b)
    print(dumps(dict(arrow_checks=cases,branch_exchanges=[branch_exchange(p) for p in primes],
                     root_checks=[root_mod_t(p) for p in primes],
                     order_checks=all_diagrams()),indent=2,sort_keys=True))
