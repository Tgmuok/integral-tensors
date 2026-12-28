# Tensor experiment sites, adelic comparison and prismatic coefficients

**Leo Kwok** · Research preprint · 28 December 2026

[Paper (PDF, 301 pages)](integral-tensors.pdf) · [Single-file source](paper/main.tex) · [Guide to the calculations](checks/README.md) · [Worked example](examples/matchings.py)

## How many digits does a tensor need?

For the matrix $\mathrm{diag}(1,2)$, the geometric cost is $\log 2$. At the prime 2 the local price at scale one is $\log(3/2)$. On the tensor product of $N$ copies, the two quantities require different cutoffs. The local price needs approximately $N/3$ digits. The geometric cost needs $N/2$.

The paper asks for the corresponding precision when the tensor has many legs. Two choices affect what its cohomology records.

* A **mark** $W$ specifies a sublattice in each input. The values of the tensor generate a local ideal of valuation $a_T(W)$.
* A choice of coefficient and a pole budget $j$ determine how many of the first $n$ levels pass a comparison between two scalar actions. Write $m(n,j)$ for the last passing level.

For a scalar form with $\ell$ inputs over a local ring of integers of ramification index $e$ and residue degree $f$, the two measurements meet in [Theorem 69.1](paper/main.tex#L21882).

$$
\frac{1}{f}\log_p\lvert\mathsf A^{\ell}_{n,j}(T,W)\rvert
   =\min(a_T(W), e\cdot m(n,j)).
$$

For the standard Tate lattice on the upper edge of height $1/p$, a budget of $j$ gives $pj+O(1)$ digits at sufficiently high precision. In the matrix example the critical budgets per copy are $1/6$ and $1/4$. The [graph in Example 71.4](paper/main.tex#L23159) shows where the first price stops growing.

## A pair that the unmarked site misses

Put the output at 0 and the inputs at 1, 2, 3 and 4 on a line. All five positions share one binary index with weights $1,p$, where $p$ is prime. Each arc adds another such index shared by its two endpoints. Every index contributes weight $1$ on bit zero and $p$ on bit one.

![Two matchings with the output shaded. M1 pairs 1 with 2 and 3 with 4. M2 pairs 1 with 3 and 2 with 4.](examples/matchings.svg)

The two tensors have the same ringed site at output 0. Now multiply the basis vectors with edge bit zero at inputs 1 and 2 by $p$. The resulting map on cohomology distinguishes the two matchings.

| Quantity | $M_1$ | $M_2$ |
| --- | ---: | ---: |
| Original $H^5$ | $\mathbb Z/p\mathbb Z$ | $\mathbb Z/p\mathbb Z$ |
| Order of the cokernel of the pullback on $H^5$ | $p^2$ | $p^4$ |
| Geometric cost | $6\log 2$ | $8\log 2$ |
| Coefficient of $s$ in the local loss | $3/2$ | $3/2$ |
| Coefficient of $s^2$ in the local loss | $-9/32$ | $-5/32$ |

Here $s=\lambda\log p$ for a local scale $\lambda$. Each shared index of width $d$ contributes $d\log 2$ to the geometric cost and $s/2-s^2/(8d)+O(s^4)$ to the loss. Both tensors have three indices. Their widths are $(4,1,1)$ and $(4,2,2)$, so their local losses first differ at second order.

See [Proposition 8.3](paper/main.tex#L3362), [Proposition 9.7](paper/main.tex#L3734) and [Section 33](paper/main.tex#L10078). Run `python3 examples/matchings.py --prime 5` to change the prime.

## Reading paths

| Question | Where to start |
| --- | --- |
| What does the site remember? | [Splitting](paper/main.tex#L1846), [reconstruction](paper/main.tex#L2150) and [the universal scheme](paper/main.tex#L3873) |
| Where do genuinely non-affine examples enter? | [The projective line](paper/main.tex#L13439), [prescribed finite groups](paper/main.tex#L13477) and [the two image ideals](paper/main.tex#L22134) |
| How do marked tests control loss across fields? | [Projective congruences](paper/main.tex#L4587), [place laws](paper/main.tex#L7952) and [the loss measure](paper/main.tex#L8816) |
| How are arithmetic coefficients realized? | [Synthetic arithmetic cohomology on a cube](paper/main.tex#L10905), [external products](paper/main.tex#L11537) and [relative prismatic descent](paper/main.tex#L13014) |
| Can actual sections detect the ring acting on them? | [Faithful action](paper/main.tex#L16260), [the operator ring](paper/main.tex#L16515) and [the jump at one height](paper/main.tex#L17875) |
| Which comparisons are made before choosing a differential? | [Pullback of a crystal](paper/main.tex#L15588), [period columns](paper/main.tex#L21313) and [the Kummer counterexample](paper/main.tex#L24340) |
| What does the projective line detect? | [Two cokernels](paper/main.tex#L22224), [integral comparisons](paper/main.tex#L22463) and [the digit formula](paper/main.tex#L22612) |
| What is the sharp cost of recovery? | [Truncation](paper/main.tex#L22835), [projective loss](paper/main.tex#L22981), [root groups](paper/main.tex#L23024) and [the tower](paper/main.tex#L23310) |

## Results and scope

### Geometry of an experiment

Partial contractions and the endomorphisms transferable to the inputs define the opens. Missing integral outputs give finite groups acting over those opens. An atlas of experiment charts has a universal map to a scheme and a largest open that is itself a scheme. These are different constructions. Taking multiplication operations over arbitrary commutative rings and gluing their opens gives the usual functor-of-points presentation of schemes.

On a smooth quasi-compact separated scheme over $\mathbb Z_p$ the paper uses relative prismatic cohomology of the formal completion over a bounded prism with quotient $\mathbb Z_p$. On the projective line the operation $p^c v_1w_1+X_0v_2w_2$ contributes a third Hodge–Tate cohomology group of exponent $p^c$. The local unit action can distinguish two embedded ideals with isomorphic underlying ringed topoi.

### Two scalar actions and the order of a profile

[SAC II](https://github.com/openai/math/blob/5fb5af031f96140e0879663415a68e2969072960/preprints/Synthetic-arithmetic-cohomology-II-Comparison-to-Galois-cohomology-December-25-2026/build/main.tex#L23943-L23955) constructs the scalar action on an edge quotient. [Theorem 52.2](paper/main.tex#L16260) chooses a seam on which nonzero truncated scalars act nontrivially. Retain the two actions, phase projections and length. For a scalar expression $v$ let $\nu(v)$ be the largest fraction by length of a phase summand where it acts by zero. If the marked rectangle has relative length $w$, [Theorem 52.5](paper/main.tex#L16515) gives two cuts.

| Quotient in which $v$ vanishes | Test on one box |
| --- | --- |
| Lower limit modulo $(p^n,X^a)$ | $\nu(v)\ge w$ |
| Upper limit modulo $(p^n,X^a)$ | $\nu(v)>w$ |

The full lower quotient uses an inverse limit of the upper quotients at smaller cutoffs. Both complete rings carry bounded prism structures.

At precision one, the two endpoint maps determine the pointwise order on locally constant degree-zero profiles. Perfection remembers their support. For the constant profile $H=p^{-d}$ with $d\ge1$ integral on all inertia and $\lvert(\mathbb Z/p^m)^\times\rvert>1$, the exact infima for clearing all the cyclotomic projectors modulo $p$ are

$$
c_m^-(H)=H\left(m-\frac{1}{p-1}\right),\qquad c_m^+(H)=Hm .
$$

[Theorem 55.10](paper/main.tex#L17875) computes the denominators by interpolation with repeated roots. The lower infimum is attained. The upper one is attained only for $(p,m)=(2,2)$. For the trivial group at $(2,1)$ both tests pass at zero. [Proposition 55.11](paper/main.tex#L18023) treats all heights for two labels using the largest Jordan block in a modular tensor product.

### Two comparisons on one projective line

On the projective line the cokernel of multiplication by $X_0$ between two degree-two groups is the space of passing vectors ([Theorem 69.7](paper/main.tex#L22224)). The input interval already encodes the test. Replacing the Hodge–Tate complex by its unit preserves this calculation.

A second calculation uses the positive Hodge–Tate row. Take the degree-three groups, divide out the contribution of the unit and again take the cokernel of $X_0$. This gives the source line for two integral comparison maps. With crystalline coefficients, pairing one map with a twisted dual gives the kernel and image defining the interval test at every precision in the ordinary étale frame ([Theorem 69.10](paper/main.tex#L22463)). The two comparisons are fixed as the budget changes.

At $p=3$ both tensor squares vanish. For the mixed tensor on an edge of height $1/3$, the two vanishing tests are $j\ge 1/6$ and $j>1/3$ ([Corollary 69.11](paper/main.tex#L22567)). At height $1/4$ both give $j\ge 1/6$.

For every odd prime and every constant height $0<H<1$ on inertia, [Theorem 69.12](paper/main.tex#L22612) gives the orders of all level-one characters. For the simultaneous mask test let $C$ be the real numbers in $[0,1]$ having a fractional expansion in base $p$ with digits at most $p-2$. The two infima are

$$
  c_1^-(H)=\sup(C\cap[0,H)),\qquad
  c_1^+(H)=\max(C\cap[0,H]).
$$

An upper test at its rational infimum passes precisely when some open interval immediately to the right of $H$ misses $C$. The same digit set gives [a length formula on sections](paper/main.tex#L22754).

### Coefficients and periods

[Theorem 66.6](paper/main.tex#L21313) compares the same column on a labelled SAC node and on a second phase rectangle carrying the arithmetic Frobenius coset. With the canonical de Rham lattice, regularity and the coset equation characterize compatible lifts. In polynomial degree at most $l$ the rational solutions are $\ker(N^{l+1}\mid D_{\mathrm{st}}(V))$ over $K_0$. Keeping only inertia extends scalars to $W(\overline{\mathbb F}_p)[1/p]$. A fixed-level invariant can fail to lift. The [integral test](paper/main.tex#L21296) checks the coefficients of the column itself.

The local node uses finite labels, their maps and the coefficient frame. The transport of period columns is an input from [SAC III](https://github.com/openai/math/blob/5fb5af031f96140e0879663415a68e2969072960/preprints/Synthetic-arithmetic-cohomology-III-Periods-heights-and-regulators-December-25-2026/build/main.tex#L5525-L5567). [Theorem 58.1](paper/main.tex#L18616) identifies the wild inertia obstruction to passing at every positive order on the logarithmic ring.

[Appendix D](paper/main.tex#L24151) tests the construction that puts a differential into the group action. A quasi-isomorphism can move a period between its three pieces. [Section 63](paper/main.tex#L19726) instead uses the same cyclotomic extensions for every complex and obtains a derived formula for de Rham periods.

### Local prices and the adelic criterion

For a prescribed geometric functional, the asymptotic precision needed for a local price is a one-sided slope. The least order per copy for geometric recovery with the standard Tate test, multiplied by $p\log p$, is the local projective loss. A second test keeps the coefficient precision at one and varies permutation representations of roots of unity. The common budgets for a tower are constructed from finite scores. The adelic criterion retains the external height estimate for the class of geometries specified in [Proposition 23.2](paper/main.tex#L7291).

## Open questions

* Compute the exact jump at general heights for $m>1$ and more than two labels. Determine the endpoint behavior before reduction modulo $p$.
* Characterize the compatible integral lattices and horizontal comparisons obtainable from arithmetic chart sheaves alone. The comparisons here require designated coefficient data. They do not establish a general equivalence between SAC and prismatic coefficients.
* Bound the integrated budgets directly from the section modules for the geometries in the comparison theorem.

## Build and reproduce

The source includes the figures and bibliography. Use a full TeX Live installation with pdfLaTeX and Python 3.9 or later. The finite calculations use the standard library. No network access is needed for the build or tests.

```sh
make pdf       # three pdfLaTeX passes, with shell escape disabled
make example   # the two matchings at p = 2
make check     # examples, regression checks and finite arithmetic tests
```

[Appendix C](paper/main.tex#L23902) lists the ranges checked. The calculations test finite instances. The proofs of the limiting and descent statements are in the paper.

## Sources

The bibliography links to the underlying papers. In particular, the references to [SAC II](https://github.com/openai/math/blob/5fb5af031f96140e0879663415a68e2969072960/preprints/Synthetic-arithmetic-cohomology-II-Comparison-to-Galois-cohomology-December-25-2026/build/main.tex#L23118-L23150) and [SAC III](https://github.com/openai/math/blob/5fb5af031f96140e0879663415a68e2969072960/preprints/Synthetic-arithmetic-cohomology-III-Periods-heights-and-regulators-December-25-2026/build/main.tex#L30217-L30282) use a fixed revision. The prismatic comparison uses [Bhatt–Scholze on prisms](https://arxiv.org/abs/1905.08229) and [prismatic F-crystals](https://arxiv.org/abs/2106.14735). The final page describes the use of generative AI.
