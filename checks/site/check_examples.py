#!/usr/bin/env python3
"""Finite examples of contractions, local prices and orders."""
from fractions import Fraction
from itertools import product
from json import dumps
from math import prod, exp, log, isclose
from collections import Counter
from check_site import check, diagonal_image


def rank(rows):
    """Sparse Gaussian elimination over Q."""
    piv = {}
    for x in rows:
        r = {j: Fraction(v) for j, v in x.items() if v}
        while r:
            p = min(r)
            if p not in piv:
                piv[p] = {j: v/r[p] for j,v in r.items()}
                break
            b = r[p]
            for j,v in piv[p].items():
                r[j] = r.get(j, 0) - b*v
                if not r[j]:
                    del r[j]
    return len(piv)


def transfer_dimension(entries, shape, site):
    """Solve X^(0) T = Y^(site) T directly for rational endomorphisms."""
    tensor = {(i,)+inp: c for i, inp, c in entries}
    out = shape[0]
    s = shape[site]
    equations = []
    for key in product(*(range(d) for d in shape)):
        row = {}
        for t in range(out):
            new = (t,)+key[1:]
            if new in tensor:
                row[key[0]*out+t] = tensor[new]
        for t in range(s):
            new = key[:site]+(t,)+key[site+1:]
            if new in tensor:
                row[out*out+key[site]*s+t] = -tensor[new]
        equations.append(row)
    return out*out+s*s-rank(equations)


def compare_matchings():
    tested = Counter()
    for p in (2,3,5):
        for matching in [((0,1),(2,3)), ((0,2),(1,3))]:
            t = []
            for common,u,v in product((0,1), repeat=3):
                x = [None]*4
                for (i,j),b in zip(matching,(u,v)):
                    x[i] = x[j] = 2*common+b
                t.append((common,tuple(x),p**(common+u+v)))
            for j in range(1,5):
                check(transfer_dimension(t, (2,4,4,4,4), j) == 2)
                tested['matching_transfer_equations'] += 1
            for a in range(1,16):
                im = diagonal_image(t,4,a)
                check(im == (1,p if a == 15 else 1), im)
                tested['matching_lattices'] += 1
        for scale in (0.01,0.1,1,2,5,10,50):
            loss = lambda d: d*log(2/(1+p**(-scale/d)))
            check(2*loss(2)>2*loss(1))
            tested['matching_loss_differences'] += 1
    return tested


def valuation(a,p):
    k = 0
    check(a>0)
    while a%p==0:
        a//=p
        k+=1
    return k


def check_chains():
    """Orders in Z[t]/(t^r-1) with bases d_j t^j.

    d_j=2^dist(0,j)*3^[j!=0] uses circular distance, so d_{i+j}
    divides d_i d_j. Some transitions have strictly negative exponents
    before multiplication by the structure constants.
    """
    tested = Counter()
    for r in range(2,7):
        ds = [2**min(j,r-j)*3**int(j!=0) for j in range(r)]
        for p in (2,3,5):
            alpha = [valuation(d,p) for d in ds]
            for m in (2,3,4):
                lengths = [1+((j+1)**2 % 5) for j in range(m)]
                span = sum(lengths)
                split = [Fraction(h,span) for h in lengths]
                for delta in [split, [Fraction(1,m)]*m,
                              [Fraction(1)]+[Fraction(0)]*(m-1)]:
                    for seq in product(range(r),repeat=m):
                        index = seq[0]
                        coefficient = 1
                        exponent = delta[0]*alpha[index]
                        rho = delta[0]
                        for i in range(1,m):
                            t = seq[i]
                            j = (index+t)%r
                            c,rem = divmod(ds[index]*ds[t],ds[j])
                            check(rem == 0)
                            adjust = rho*(alpha[j]-alpha[index])
                            check(valuation(c,p)+adjust >= 0, 'nonintegral transition')
                            if adjust < 0:
                                tested['negative_exponent_transitions'] += 1
                            exponent += delta[i]*alpha[j]+adjust
                            coefficient *= c
                            index = j
                            rho += delta[i]
                        check(exponent == alpha[index] and index == sum(seq)%r)
                        endpoint = ds[index]//(p**alpha[index])
                        check(coefficient*endpoint*p**int(exponent) == prod(ds[x] for x in seq))
                        tested['tensor_coefficients_reconstructed'] += 1
                    for lam in (0.02,0.5,1,2,8):
                        target = span*log(sum(p**(-lam*a/span) for a in alpha))
                        upper = sum(d*log(sum(p**(-lam*float(w)*a/d) for a in alpha))
                                    for w,d in zip(delta,lengths))
                        check(upper+1e-12 >= target)
                        if delta == split:
                            check(isclose(upper,target,abs_tol=1e-12))
                        tested['edge_price_bounds'] += 1
        for m in (2,3,4):
            span=m+2
            def loss(lam):
                return sum(span*log(r/sum(p**(-lam*valuation(d,p)/span) for d in ds))
                           for p in (2,3))
            # Independent difference quotient against the finite index.
            slope = log(prod(ds))/r
            check(isclose(loss(1e-5)*1e5,slope,rel_tol=1e-5))
            frob2 = sum(prod(ds[j]**2 for j in seq) for seq in product(range(r),repeat=m))
            for lam in (0.1,1,2,4):
                check(0 <= loss(lam) <= lam*slope+1e-12)
                check(slope <= log(frob2/r)/2+1e-12)
                tested['adelic_bounds'] += 1
    return tested


def check_layers():
    """Calculate p-power image sizes by explicit enumeration in square-zero orders.

    Each factor Z + I has I^2=0. The chosen finite-index suborder
    scales its basis elements of I by the listed p-powers.
    """
    tested = 0
    for p in (2,3):
        for layers in [((1,),(2,1)),((2,),(1,0)),((3,),(1,1))]:
            values = [sum([list(t) for t in layers],[]).count(i) for i in range(1,4)]
            for h in range(1,5):
                recovered = Fraction()
                for exps in layers:
                    r = 1+len(exps)
                    dim = 0
                    for e in exps:
                        q = p**e
                        vectors = tuple(product(range(q), repeat=r))
                        def factor(k):
                            return len({tuple((p**k*t)%q for t in v) for v in vectors})
                        a,b = factor(h-1), factor(h)
                        while a>b:
                            a//=p
                            dim+=1
                        check(a==b)
                    recovered+=Fraction(dim,r)
                check(recovered == sum(values[h-1:]), layers, h)
                tested+=1
    return tested


if __name__ == '__main__':
    print(dumps(dict(matchings=compare_matchings(),
                     orders=check_chains(),smith_layer_tests=check_layers()),
                indent=2,sort_keys=True))
