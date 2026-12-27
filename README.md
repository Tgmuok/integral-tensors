# Integral tensors, cohomological filtrations and adelic comparison

**Leo Kwok** · Preprint · December 2026

[Read the paper (PDF, 184 pages)](integral-tensors.pdf) · [LaTeX source](paper/main.tex) · [Worked example](examples/matchings.py) · [Examples and tests](checks/README.md)

## Research question

Place the legs of an integral tensor at points in the plane. Which integral contractions determine its geometric cost? How much of that cost can be lost at a prime?

In arithmetic tensor geometry (ATG), the local loss is the difference between a geometric cost and a local price. A ringed site built from contractions records missing integral outputs. We use it in two ways.

* **Change the input lattices.** A higher direct image measures divisibility for all these choices. On tensor powers its filtration gives approximation tests and a criterion for a common adelic comparison law.
* **Scale the tensor.** Two global relative cohomology groups give an inverse problem with a sharp answer. Their orders recover exactly the capped elementary divisors when the sampled depths cover every required layer.

[Theorems A–H](paper/main.tex#L210) in the introduction give the statements. For a first example over $\mathbb Z_{(p)}$ with $k\ge 1$, take the matrix $A=\operatorname{diag}(1,p^k)$ and the map $T_A(x,y)=yAx$ with scalar $y$. The absolute integral cohomology is independent of $k$. Compare $T_A$ with $p^t T_A$ by taking the cone of pullback. The base-$p$ logarithm of the order in degree four is $t+\min(k,t)$. For $k=2$, the sequence starting at $t=0$ is $0,2,4,5,6,\ldots$. The first differences drop from two to one just after $t=k$.

## Reading paths

| Question | Start in the paper |
| --- | --- |
| How much of the site survives in cohomology? | [Reconstruction](paper/main.tex#L1976) and [ambiguity of lifts](paper/main.tex#L2287) |
| Which marks suffice at a fixed precision? | [The marked sheaf](paper/main.tex#L3742) and [tests at pure zeros](paper/main.tex#L4022) |
| When do local losses satisfy one global budget? | [Critical depths](paper/main.tex#L6511), [common observations](paper/main.tex#L7995) and [the criterion](paper/main.tex#L8099) |
| How small can the output rank be with centroid $\mathbb Z$? | [Minimum output rank](paper/main.tex#L10171) |
| Which observations of a scaling recover the elementary divisors? | [The relative cone](paper/main.tex#L10714), [inversion](paper/main.tex#L11458) and [price bounds](paper/main.tex#L11755) |
| When can global groups recover prices on several sites? | [Prescribed outputs](paper/main.tex#L11924) and [losses at prescribed primes](paper/main.tex#L12249) |
| Where do synthetic arithmetic cohomology (SAC) and prismatic cohomology enter? | [Divisor complexes](paper/main.tex#L10421), [finite-stage lengths](paper/main.tex#L11851) and [prismatic descent](paper/main.tex#L12509) |

## Two matchings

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

See [Proposition 8.3](paper/main.tex#L3186), [Proposition 9.7](paper/main.tex#L3554) and the [comparison in Section 32](paper/main.tex#L9594). To reproduce the table at a chosen prime, run

```sh
python3 examples/matchings.py --prime 5
```

## Main results and contributions

### 1. A ringed site and its reconstruction

The construction starts with a generically concise tensor on nonzero finite free modules over a Noetherian domain, with at least two inputs and a finite output cokernel. Contraction lattices and output endomorphisms that transfer to inputs determine the opens. The site attaches finite sets with translation actions to opens. Covers are jointly surjective on the labels at each point.

* The space of subterminal objects, its scalar sheaf and one higher direct image determine the ringed topos up to equivalence. [Theorem 5.4](paper/main.tex#L1976) and [Theorem 5.9](paper/main.tex#L2287) characterize which isomorphisms lift and classify the possible lifts.
* [Theorem 6.2](paper/main.tex#L2804) realizes direct sums of shifted reduced simplicial cohomology with finite cyclic coefficients as structure-sheaf cohomology.
* The construction is contravariant for the morphisms of [Section 9](paper/main.tex#L3268). On multiplication tensors of nonzero finite free commutative unital algebras it [recovers the affine spectrum](paper/main.tex#L3482) on both objects and algebra maps.

### 2. Projective congruences from a cohomology sheaf

A *mark* chooses a finite-index sublattice in each input. At a finite place, the normalized stalk length of the [marked higher direct image](paper/main.tex#L3742) equals the valuation of the ideal generated by values on that mark. Depths add on tensor products with separate inputs.

At a fixed finite place, two primitive forms of the same format are proportional by a unit modulo $\pi^j$ exactly when their depth-$j$ truncations are isomorphic over the identity on marks. For a fixed primitive source, a triangular basis of pure tensors in its kernel gives an optimal test. The minimum number of vanishing conditions at prescribed source zeros is $\prod_i d_i-1$, where $d_i$ are the input dimensions ([Theorem 12.1](paper/main.tex#L4022)).

### 3. From marked tests to local and adelic loss

At positive width $W$, differences of relative conversion rates converge to $H(T)/W$ for a chosen geometric functional $H$ ([Proposition 19.4](paper/main.tex#L6233)). To measure local loss, test how many digits of a tensor power a cheaper tensor can match. The growth of the first forbidden depth gives the slope $\beta_v(T)$ of the raw loss at zero ([Theorem 20.2](paper/main.tex#L6511)).

For a fixed geometric functional $H$ over the algebraic closure of the rationals, [Theorem 27.2](paper/main.tex#L8099) characterizes the existence of common adelic comparison laws by the bound

$$
\sum_{v\nmid\infty} n_v\,\beta_v(T)\le h_\infty(T)
$$

for every nonzero integral placed tensor over each number field. Here $n_v$ is the local degree weight and $h_\infty$ is the average logarithm of the Frobenius norm over the embeddings.

* Under this bound the laws may be chosen as follows. A sample consists of a place and a local functional. For almost every sample, one sequence of observations using auxiliary tensors recovers the geometric cost, local losses and first-order slopes for all nonzero integral tensors, placements and positive scales ([Theorem 26.5](paper/main.tex#L7995)).
* With the geometric costs given, finite tests yield increasing measures converging in total variation to the minimum projective loss measure. For each fixed tensor a measurable choice attains the minimum at every place ([Theorem 27.6](paper/main.tex#L8335)). For matrices the measure records the divisor where the rank drops ([Proposition 30.2](paper/main.tex#L8937)).

[Proposition 24.2](paper/main.tex#L7355) characterizes the smallest closed set of local functionals carrying every coordinate maximum. At each point of that set, a single auxiliary tensor $X$ approximates a whole finite table of prices by differences $Q(XA)-Q(X)$ of the price envelope. This uses the strict convexity of the direct-sum price, together with the contextual inequalities of [Rodgers, Lemma 7.2](https://www.everythingequation.com/publications/research-editions/common-integral-images.pdf#page=17). [Proposition 25.2](paper/main.tex#L7646) selects laws with the required place marginals so that the observations can be made along the sampled place's own restrictions.

### 4. Tensor presentations and changes of coefficient

Every finite nonempty join semilattice is the poset of experiments over every prime of a single integral tensor. If the smallest set generating it by nonempty joins has size $g$, exactly $\max(2,g)$ inputs suffice. The elements with one upper cover specify a minimal set of localization directions. The [localization theorem](paper/main.tex#L9958) identifies which changes in the wide sections leave every chart unchanged. The [realization theorem](paper/main.tex#L10040) constructs the tensor.

Fix the centroid $\mathbb Z$ and prescribe only the generic experiment poset $L$. The [minimum output rank](paper/main.tex#L10171) is the least positive $r$ with $\lfloor r^2/4\rfloor\ge k(L)$, where $k(L)$ is the least dimension of a rational vector space in which distinct elements of $L$ are represented by distinct subspaces with the top represented by zero and joins by intersections. One tensor attains both bounds with the same closure and zero translations in every fibre. The proof reduces the transfer spaces to commuting subspaces and applies [Schur’s dimension bound](https://doi.org/10.1515/crll.1905.130.66). An integral multilinear map then realizes the least admissible rank. For the nonempty faces of an $n$-cube with $n\ge1$, $k(L)=2n$. Already for an interval the rank-three and rank-four presentations have the same unscaled ringed topos. After scaling by $p$ their second mod-$p$ Betti numbers are three and four.

For the $n$-cube the tensor $T_n$ has $2^n$ inputs and $2n$ directions. The site is fixed throughout the following three calculations.

| Input on the charts | Output |
| --- | --- |
| Wide arithmetic sections and maps for increases | [Divisor complexes of synthetic arithmetic cohomology](paper/main.tex#L10421), including finite restriction cones |
| Multihomogeneous polynomials and multiplication by monomials | [Line bundle cohomology on a product of projective lines](paper/main.tex#L12397) |
| Relative prismatic complexes of the affine ratio charts | [Prismatic cohomology of the formal product](paper/main.tex#L12509), with multiplication and Frobenius |

[Scaling the tensor](paper/main.tex#L10555) in a presentation with zero translations, fixed closure and centroid $\mathbb Z$ adds positive group cochains of its translation groups, shifted by the number of inputs minus one. The extra summand disappears for rational coefficients. For $pT_1$, [Hodge–Tate reduction](paper/main.tex#L12828) in degree two gives the usual hyperplane line and four copies of the Laurent polynomials on the overlap. The multiplicity four is the rank of the extra part over the Laurent ring of the overlap. Products between classes of the added summand vanish.

The comparisons use the section systems of [Synthetic arithmetic cohomology I](https://github.com/openai/math/blob/5fb5af031f96140e0879663415a68e2969072960/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L5914-L6019) and the prismatic comparison theorems of [Bhatt and Scholze](https://arxiv.org/abs/1905.08229). For a quasi-compact separated $p$-completely smooth formal scheme over the quotient of a bounded prism, a finite affine cover gives a tensor and a direct image of the prismatic structure sheaf.

[Cellular duality](paper/main.tex#L10895) uses supported cochains. On arithmetic twists it gives the reflected complex with opposite coefficients. The [Künneth formula](paper/main.tex#L11049) applies to product diagrams and to independent arithmetic blocks with exterior products. The prismatic product formula is the [Künneth theorem of Anschütz and Le Bras](https://arxiv.org/pdf/1907.10525v4#page=26). For a proper smooth formal scheme of pure relative dimension, the geometric duality statement uses [Tang's prismatic Poincaré duality](https://arxiv.org/abs/2210.14279). The dimension of a cover and the relative dimension of the scheme play different roles.

### 5. Recovering elementary divisors from global groups

For $c\ne 0$ with $V_0/cL_J$ finite, the [relative complex](paper/main.tex#L10714) is the unshifted cone of pullback under scaling. All proper experiments cancel. The last column gives a direct sum of cones of group inflation at the closed points supporting $L_J/cL_J$, shifted by $1-m$ for $m$ ordered inputs. The comparison allows bounded below complexes of sheaves in a Grothendieck abelian category with a set of finitely presentable generators. Translation actions may be nontrivial.

Now use constant integral coefficients at a finite place of a number field above $p$. Fix the ramification index $e$, residue degree $f$, input count $m$ and output rank $r\ge 2$. Assume the centroid is the local base ring with uniformizer $\pi$. Record the [group orders in degrees $m+1$ and $m+2$](paper/main.tex#L11458) for the scaling from $\pi^uT$ to $p^t\pi^u T$. Each start $u\ge0$ uses an initial segment $1\le t\le N_u$. For a positive integer $E$ the observations recover the multiset of output exponents capped at $E$ for every such tensor **if and only if**

$$
\{1,\ldots,E\}\subseteq\{et-u: u\text{ sampled},\ 1\le t\le N_u\}.
$$

For $e=2$ and residue degree one, $(0,2)$ and $(1,1)$ agree at $u=0$ for every $t$. At $u=t=1$ the base-$p$ logarithms of the second group orders are 12 and 16. More generally, if layer $k$ is missed, $(k-1,k+1)$ and $(k,k)$ yield indistinguishable samples.

The group orders follow from ordinary group cohomology and [Deng, Proposition 4.7](https://arxiv.org/pdf/2612.02552v1#page=17) and [Lemma 8.7](https://arxiv.org/pdf/2612.02552v1#page=33). The paper computes the abelian groups by simultaneous integral changes of basis, then proves the two directions of the sampling criterion. [Corollary 37.11](paper/main.tex#L11851) expresses the measurements as normalized lengths and differences of lengths of finite stages on a one-axis arithmetic chart. This uses the exact finite labels of [SAC II, Corollary 10.9](https://github.com/openai/math/blob/5fb5af031f96140e0879663415a68e2969072960/preprints/Synthetic-arithmetic-cohomology-II-Comparison-to-Galois-cohomology-December-25-2026/build/main.tex#L5664-L5729).

For the auxiliary map $T_A$ above, with $A$ any primitive square matrix of full generic rank, the absolute complex with coefficients pulled back from the base is the base complex. The [relative orders](paper/main.tex#L11715) recover the two-site price of $A$ via the Smith exponents. For the rational price formula see [Rodgers, Theorem 5.2 and the formula following it](https://www.everythingequation.com/publications/research-editions/common-integral-images.pdf#page=13).

At [finite precision](paper/main.tex#L11755), using $0\le u<e$ and $1\le t\le N$ recovers precisely the exponents capped at $eN$. Put $z=\exp(-\lambda b_v/D)$ with $b_v=(\log p)/e$, distance $D>0$ and scale $\lambda>0$. The largest diameter of compatible prices for primitive rank-$r$ matrices is $D\log(1+(r-1)z^{eN})$. When an exponent reaches the cap, the lower endpoint is never attained. At all precisions the start $u=0$ suffices on primitive matrices of rank two. From rank three on, every starting residue class is necessary even for one price.

#### Which outputs determine a local loss?

On $n\ge 3$ distinct sites take a product of primitive square edge matrices of full generic rank, allowing invertible changes of integral basis at each site. Combine the legs in a nonempty set $U$ into one output, leaving at least two inputs. Use the lattice of integral points in the rational image. A record is the sequence of relative group orders at this output for all precisions and $0\le u<e$.

* [Theorem 37.12](paper/main.tex#L11924) gives an exact criterion for a prescribed family of outputs. Form the matrix $C$ whose row for each $U$ indicates which edges cross the cut. For arbitrary edge sizes the records determine the local price at a fixed positive scale exactly when every indicator of an edge-length class lies in the rational row space of $C$. For edges all of size two or all of size three, it suffices and is necessary to test against the vectors of $\ker C$ with entries $-1,0,1$.
* [Corollaries 37.13 and 37.14](paper/main.tex#L12036) count how many pair outputs must be added to the singletons for distinct distances and characterize when singletons alone suffice in the plane. On six sites with distinct distances the minimum is eight pairs for size two and nine for size four. The graph relations occur in [Ohsugi and Hibi, Proposition 2.1](https://arxiv.org/pdf/1210.3204v1#page=5). The distinction between sizes comes from root multiplicities in the elementary-divisor polynomials.
* [Proposition 37.15](paper/main.tex#L12127) exhibits a limit for general tensors. Two tensors of format $16\times16\times16$ with scalar centroid and the same rational orbit have identical relative complexes with coefficients from the base for all three outputs and every integral scaling. At a prescribed positive scale their local prices differ for every local functional at the chosen prime.
* [Bronder, Theorem 3.2](https://hexagonmath.org/pdf/2612.03652v1#page=7) gives matched tensors with equal norm, unit flattenings and different losses. [Lemma 37.16](paper/main.tex#L12216) identifies both defining submodules after tensoring with any common factor on the given legs. Using Bronder's pairs, [Theorem 37.17](paper/main.tex#L12249) allows losses above a prescribed bound on any subset of a finite set of primes and below a prescribed tolerance elsewhere, uniformly above a positive scale. The labelled ringed sites and their scaling maps agree throughout the family, even after adding a common tensor factor. The marked tests in the general comparison law also vary the input lattices.

### 6. The same marked test at finite and infinite places

[Theorem 40.1](paper/main.tex#L12890) represents a scalar tensor by a linear combination of coordinate cycles. Multiplication by divisor classes followed by trace evaluates the tensor. The harmonic norm of that cycle on the product of complex projective lines is the Frobenius norm in the chosen bases.

For example, the form $x_1y_1+p x_2y_2$ corresponds to $u_2v_2+p u_1v_1$ on four projective lines. Its harmonic norm is $\sqrt{1+p^2}$. Mark the first input by $p^r e_1,p^s e_2$ and keep the second lattice fixed. The four top coefficients are $p^r,0,0,p^{s+1}$, so the depth is $\min(r,s+1)$.

* [Coefficient lifting](paper/main.tex#L11298) reads the depth over $\mathbb Z_{(p)}$ as the last precision of a nonzero mod-$p$ class. A Bockstein detects the first failed lift. At a [ramified place](paper/main.tex#L11368), the sum of the dimensions of all reduction images divided by the residue degree gives the exact depth.
* [Mixed characteristic](paper/main.tex#L12962) tests the same vanishing after Hodge–Tate reduction, de Rham specialization and on the [geometric étale line](paper/main.tex#L12757). [Divided Frobenius](paper/main.tex#L13212) recovers the marked truncation group over a crystalline prism.
* The [local comparison](paper/main.tex#L13082) realizes the labelled truncation as a joint kernel in degree-one Laurent cohomology, using [Synthetic arithmetic cohomology II, Corollary 51.3](https://github.com/openai/math/blob/5fb5af031f96140e0879663415a68e2969072960/preprints/Synthetic-arithmetic-cohomology-II-Comparison-to-Galois-cohomology-December-25-2026/build/main.tex#L29056-L29076) with at least three active axes.
* The [interpolation criterion](paper/main.tex#L13267) expresses the excess of the weighted critical depths over the height as the supremum of lengths of explicit first cohomology objects.

The [continuous cochain complex](paper/main.tex#L13434) combines the Galois action and Frobenius on modules over the truncated Witt vectors of the tilt. Its comparison with Laurent cohomology is an isomorphism in degrees zero and one and an injection in degree two. [Local Tate duality](paper/main.tex#L13582) supplies a quotient dual to the marked kernel. For the geometric coefficients the statement assumes a continuous action on the finite étale group.

The site determines how charts intersect. Arithmetic pole data, length and prismatic coefficients have to be supplied. In particular an additive functor from the rational section category to derived $p$-complete complexes is zero. Finite labels are essential for the integral local comparison.

### 7. The arithmetic square for the integral de Rham complex

Let $X$ be a quasi-compact separated smooth scheme over the ring of integers $R$ of a number field $K$. The affine intersections determine one tensor over $R$. The [local comparison](paper/main.tex#L13718) puts the de Rham specialization of the relative prismatic complex on the closed fibre at each finite place. At unramified places one can take the prismatic cohomology of the special fibre followed by Witt Frobenius base change. Over $\mathbb Z$ this last base change is the identity.

[Theorem 42.2](paper/main.tex#L13791) identifies the product of the local terms above $p$ with derived $p$-completion on the ringed tensor site. The arithmetic square gives a homotopy pullback there and on global sections. The inputs are the rational de Rham complex, the product $B$ of the local complexes and the comparison maps to $B\otimes_{\mathbb Z}\mathbb Q$. Rationalization comes **after** the product. This common denominator condition matters even for the spectrum of the integers. The argument uses the [stable arithmetic fracture square](https://arxiv.org/pdf/2404.18618#page=22) and prismatic base change.

The [affine line](paper/main.tex#L13880) recovers the integral torsion in degree one. For a marked tensor, the [local top products](paper/main.tex#L13926) recover its global value ideal. The example over $\mathbb Z[\sqrt{-5}]$ gives a nonprincipal ideal with principal localizations. The construction uses a smooth model and the comparison maps.

The [determinantal ideals](paper/main.tex#L13979) of an output flattening have two descriptions. One uses relative groups of the original tensor locally, the other uses top products attached to its exterior powers. In the example over $\mathbb Z[\sqrt{-5}]$, both computations give the nonprincipal second ideal $(2,1+\sqrt{-5})$.

### Reproducing the examples

Run the independent finite examples with Python 3.9 or later.

```sh
python3 examples/coefficients.py
python3 examples/relative_groups.py
python3 examples/relative_stages.py
python3 examples/minimal_ranks.py
python3 examples/cut_prices.py
```

The first script checks closures for small orders, orientation signs for double duality, line bundle cochains, lifts in ramified and unramified examples, Frobenius products and trace over truncated Witt vectors, duals of finite cyclic kernels and the cycle above. It also constructs all six objects of the category for $2T_1$ over $\mathbb Z_{(2)}$ and computes its first three mod-two Betti numbers directly from the labelled arrows. The proofs and the scope of each comparison appear in the paper.

The [second script](examples/relative_groups.py) compares integral Smith forms of normalized bar cones with the formulas, tests recovery over ramified rings and the sharp finite-precision bound, and checks the nonprincipal minor ideal. The [third script](examples/relative_stages.py) computes cohomology from the full closed category with different actions and transition maps. It checks seven reductions of the finite label complexes and 3,648 sampling patterns. The [fourth script](examples/minimal_ranks.py) solves rational transfer equations and checks integral output images for five small presentations. The [fifth script](examples/cut_prices.py) checks all 33,856 graphs on four through six labelled vertices and solves transfer and flattening systems for the examples on three and four sites.

## Field extensions and earlier work

The paper uses Artin gluing to reconstruct the ringed topos. It identifies the gluing functor for this site and computes the ambiguity left after the cohomology map has been fixed. For the arithmetic application, the [height estimate](paper/main.tex#L6810) supplies the bound for homogeneous strongly minimal blocked planes over totally imaginary number fields. The [simultaneous adelic comparison theorem](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/paper.pdf) and the [fixed-prime analysis](https://www.everythingequation.com/publications/research-editions/fixed-prime.pdf) supply earlier comparison results. This paper studies how to read the losses by one sequence of marked observations along a tower of fields.

Three field calculations explain how the tests behave under extension.

* **Separable extensions.** Rodgers' joint trace moments and Newton's identities give sign tests. [Section 15](paper/main.tex#L4662) implements them by pairs of ground-field tensors. If a fibre of $r$ points occurs, $r$ tests are optimal in the fixed-fibre polynomial model.
* **Purely inseparable extensions.** Starting from Sheshadri's nil-invariance argument, [Theorem 16.1](paper/main.tex#L5064) uses annihilator quotients of successive powers of the error ideal. Their multiplication ranks can reduce the number of direct copies required at a finite power.
* **Number fields.** [Section 17](paper/main.tex#L5345) derives the equivalence of blocked and unrestricted modular comparison from Gehring's rational theorem and gives a direct proof with prescribed blocks. At a fixed place, [Theorem 21.1](paper/main.tex#L6677) bounds the descent error by $W\log [L:K]$ at every power and precision. One maximizes over all spectral lifts for the same candidate before minimizing over candidates.

The [literature discussion](paper/main.tex#L695) gives the sources and the role of each result.

## Open questions

1. How many marks suffice if they must work for every primitive source of a fixed format?
2. Which geometric functionals satisfy the critical-depth bound? When are the geometry and the comparison laws unique?
3. Can one bound the auxiliary formats and powers needed to approximate a specified loss, in addition to the precision?
4. Does a single prescribed lift give the same limiting approximation cost as the maximum over lifts at a fixed place?
5. For tensors on at least three sites, does modular comparison coincide with ordinary asymptotic restriction? [Corollary 17.13](paper/main.tex#L5878) reduces this question over number fields to rational pairs.
6. Which integral coefficient systems can realize arithmetic seam conditions on prismatic charts while preserving restrictions and lengths?
7. How does the minimum output rank change if the centroid is allowed to vary? What are optimal input ranks for a fixed output rank?
8. For products of edge matrices of a fixed size greater than four, which prescribed cuts recover the local price? How do finite precision and the choice of cuts interact?

## Build and reproduce

The repository includes the [complete PDF](integral-tensors.pdf). The [single LaTeX file](paper/main.tex) contains the figures and bibliography. The build uses pdfLaTeX with a full TeX Live installation. The examples and tests use Python 3.9 or later and its standard library.

```sh
make pdf       # Compile three times and refresh integral-tensors.pdf
make example   # Compare the two matchings at p = 2
make check     # Run all six examples and the ten verification suites
make clean     # Remove intermediate build files and keep the paper
```

The [guide to the calculations](checks/README.md) maps the scripts to the paper and to the nine calculations in Appendix C.

## Citation

```bibtex
@unpublished{kwok2026integraltensors,
  author = {Kwok, Leo},
  title  = {Integral tensors, cohomological filtrations and adelic comparison},
  year   = {2026},
  note   = {Preprint}
}
```
