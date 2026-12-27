# Reproducing the finite calculations

Run `make check` from the repository root, with Python 3.9 or later. To run just the regression driver, use the following command.

```sh
python3 -B checks/verify.py
```

The [driver](verify.py) uses the Python standard library. It runs the suites in the table in a separate process with assertions enabled and compares its output with [the recorded results](results/). The site suite also checks [seven sets of reference data](site/expected/). Integer, rational and text results must agree exactly. The absolute tolerance for floating-point results is `2e-8`. A failed assertion or a difference outside the tolerance stops the run.

## Where to start

Run `python3 -B checks/probes.py` to reproduce the two matchings in the [main README](../README.md). At $p=2$ the first two output lines give cokernel orders 4 and 16. The script also checks the lattice inclusions and the bounded reconstruction example in Section 13.

## Guide to the suites

| Program | Paper | Calculations |
| --- | --- | --- |
| [site/verify.py](site/verify.py) | §§2–9 | Contraction lattices, finite categories, reconstruction, descent, gluing and classes of lifts |
| [probes.py](probes.py) | §§9–13 | Cokernels of pullbacks, truncated content and bounded tests |
| [finite_marks.py](finite_marks.py) | §13 | Pullbacks of truncated diagrams, bilinear forms modulo 2, 3 and 4, double annihilators and a matrix pencil at 7 |
| [trace_tests.py](trace_tests.py) | §§14–18, 22 | Trace splitting, orbits, joint moments, signs and projections |
| [norm.py](norm.py) | §§16, 18, 20 | Descent from a nonnormal cubic field, common denominators and power means |
| [projective.py](projective.py) | §§23, 28, 31–32 | Content over $\mathbb Q(\sqrt{-5})$, rescaling, witness scores and width recovery |
| [moments_and_blocks.py](moments_and_blocks.py) | §§11, 16–18 | Regular actions, shifted moment matrices, nilpotent terms, signed digits and seed partitions |
| [growth.py](growth.py) | §§13, 20–32 | Powers, growth estimates, finite witnesses, elementary divisors, graph cuts and volumes |
| [descent.py](descent.py) | §§12–13, 18, 22, 26, 30–32 | Ramification, field projections, place weights, heights and the fixed-prime calculation |
| [kernels_and_layers.py](kernels_and_layers.py) | §§12–13, 17 | Triangular bases, omitted tests, Gaussian integers, annihilator quotients and interpolation |

## Parts VII and VIII

The [additional coefficient calculations](../examples/coefficients.py) check the finite constructions in Sections 35 to 43. Run them separately with Python 3.9 or later, or run all the calculations with `make check` from the repository root.

* [Minimum ranks](../examples/minimal_ranks.py) checks Theorem 35.7 against the original transfer equations on cubes of dimensions one to three, a family of three lines, and a chain. It checks integral output surjectivity by Smith reduction.
* [Relative groups](../examples/relative_groups.py) builds normalized group cochains over the integers and forms the full cochain cone, including examples with a common proper column (Theorems 36.5 and 38.8). It also tests the inversion of the order formulas and the necessity examples, verifies the capped exponent lists and sharp price ratios in Proposition 38.10, and computes the integral lattice of minors in Corollary 43.5.

* [Finite stages and sampling](../examples/relative_stages.py) compares cohomology in degrees two and three of the full closed category cone with the shifted inflation cone in Theorem 36.5. It tests two actions on a two-dimensional vector space over the field of order two and three maps from the first experiment. It checks the finite label calculation before applying the section functor of Corollary 38.11, and enumerates the sampling patterns in the relative cohomology example of Appendix C.

* [Global groups and cuts](../examples/cut_prices.py) enumerates labelled degree collisions and checks incidence ranks separately. It computes Smith forms and operator spaces in the examples of Sections 38.7 and 38.8. It includes the two triangles in the proof of Corollary 38.13, the small counterexample to recovery in Proposition 38.15 and the transfer calculation for a matched pair of Bronder.

## Additional tests in the combined paper

The following scripts also run under `make check`. They use assertions directly. In each case a counterexample to a checked identity stops the run.

* [Geometric tests](geometric_tests.py) compute prescribed groups from minors, test the action of local units and check finite models for the cup map and the first failed translation.
* [Rectangles](rectangle_tests.py) enumerate the product condition on a Frobenius coset, compare the two generator equations, and compute low-degree normalized cochains.
* [Local windows](local_windows.py) check orders, flags, torsion and period calculations over finite test rings.
* [Profiles](profiles.py) calculate orders on cyclotomic shells, refinements of permutation columns, and Hom groups for the available roots.
* [Repeated roots](jets.py) compute the inverse to the complementary polynomial modulo a power of the chosen factor. The algorithm successively divides by each new linear factor over a truncated power-series ring. Its result can be compared with the bounds of Theorem 55.10 independently of the proof by Gaussian binomials.
* [Projective line](line_tests.py) uses the two filtered polynomial tests above and computes a cokernel on degree-two cohomology in a finite model. It uses two Laurent charts and a separate column of normalized cyclic cochains. The grid runs over two meshes, two multiplicities, two representations, five lengths at the closed point, three Laurent cutoffs and two dimensions for the extra degree-one term.
* [Positive cohomology](positive_line.py) computes the contribution of the unit and the cokernel of multiplication by the local parameter in degree three using normalized cyclic cochains.
* [Mixed tensors](mixed_line.py) computes monic remainders for the full cyclotomic product in the original coordinates and compares their orders with the digit formula. For two labels it compares the inverse computation with the nilpotence degree of a difference in a truncated polynomial ring.

## Appendix C

The fifteen calculations in [Appendix C](../paper/main.tex#L23902) use the following scripts.

| Calculation | Script |
| --- | --- |
| Truncated diagrams | [finite_marks.py](finite_marks.py) |
| Triangular zeros and ramification | [kernels_and_layers.py](kernels_and_layers.py) |
| Repeated gaps | [moments_and_blocks.py](moments_and_blocks.py) |
| Norm descent | [norm.py](norm.py) |
| Nilpotent terms | [moments_and_blocks.py](moments_and_blocks.py) |
| Annihilator quotients | [kernels_and_layers.py](kernels_and_layers.py) |
| Order of summation | [moments_and_blocks.py](moments_and_blocks.py) |
| Relative cohomology and sampling | [../examples/relative_stages.py](../examples/relative_stages.py) |
| Selecting outputs | [../examples/cut_prices.py](../examples/cut_prices.py) |
| Schemes and local units | [geometric_tests.py](geometric_tests.py) |
| Two rectangles | [rectangle_tests.py](rectangle_tests.py) |
| Period tests | [local_windows.py](local_windows.py) and [geometric_tests.py](geometric_tests.py) |
| Translation and the price | [geometric_tests.py](geometric_tests.py) and [local_windows.py](local_windows.py) |
| Cyclotomic projectors | [profiles.py](profiles.py), [jets.py](jets.py) and [line_tests.py](line_tests.py) |
| Positive cohomology and mixed tensors | [positive_line.py](positive_line.py) and [mixed_line.py](mixed_line.py) |

The moment calculation uses formal lists of real gaps. The cubic example compares tensor entries exactly in characteristic zero and checks nonvanishing of a determinant by reduction modulo 31. The layer calculations use truncated polynomial rings. The fields of orders 9 and 16 supply interpolation nodes for the multiplication maps.
