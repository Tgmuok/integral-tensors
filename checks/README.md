# Reproducing the finite calculations

Run `make check` from the repository root, or run the driver directly with Python 3.9 or later.

```sh
python3 -B checks/verify.py
```

The [driver](verify.py) uses the Python standard library. It runs each suite in a separate process with assertions enabled and compares its output with [the recorded results](results/). The site suite also checks [seven sets of reference data](site/expected/). Integer, rational and text results must agree exactly. The absolute tolerance for floating-point results is `2e-8`. A failed assertion or a difference outside the tolerance stops the run.

## Where to start

Run `python3 -B checks/probes.py` to reproduce the two matchings in the [main README](../README.md). At $p=2$ the first two output lines give cokernel orders 4 and 16. The script also checks the lattice inclusions and the bounded reconstruction example in Section 12.

## Guide to the suites

| Program | Paper | Calculations |
| --- | --- | --- |
| [site/verify.py](site/verify.py) | §§2–9 | Contraction lattices, finite categories, reconstruction, descent, gluing and classes of lifts |
| [probes.py](probes.py) | §§9–12 | Cokernels of pullbacks, truncated content and bounded tests |
| [finite_marks.py](finite_marks.py) | §12 | Pullbacks of truncated diagrams, bilinear forms modulo 2, 3 and 4, double annihilators and a matrix pencil at 7 |
| [trace_tests.py](trace_tests.py) | §§13–17, 21 | Trace splitting, orbits, joint moments, signs and projections |
| [norm.py](norm.py) | §§15, 17, 19 | Descent from a nonnormal cubic field, common denominators and power means |
| [projective.py](projective.py) | §§22, 27, 30–31 | Content over $\mathbb Q(\sqrt{-5})$, rescaling, witness scores and width recovery |
| [moments_and_blocks.py](moments_and_blocks.py) | §§10, 15–17 | Regular actions, shifted moment matrices, nilpotent terms, signed digits and seed partitions |
| [growth.py](growth.py) | §§12, 19–31 | Powers, growth estimates, finite witnesses, elementary divisors, graph cuts and volumes |
| [descent.py](descent.py) | §§11–12, 17, 21, 25, 29–31 | Ramification, field projections, place weights, heights and the fixed-prime calculation |
| [kernels_and_layers.py](kernels_and_layers.py) | §§11–12, 16 | Triangular bases, omitted tests, Gaussian integers, annihilator quotients and interpolation |

## Parts VII and VIII

The [additional coefficient calculations](../examples/coefficients.py) check the finite constructions in Sections 34 to 42. Run them separately with Python 3.9 or later, or run all the calculations with `make check` from the repository root.

* [Minimum ranks](../examples/minimal_ranks.py) checks Theorem 34.7 against the original transfer equations on cubes of dimensions one to three, a family of three lines, and a chain. It checks integral output surjectivity by Smith reduction.
* [Relative groups](../examples/relative_groups.py) builds normalized group cochains over the integers and forms the full cochain cone, including examples with a common proper column (Theorems 35.5 and 37.8). It also tests the inversion of the order formulas and the necessity examples, verifies the capped exponent lists and sharp price ratios in Proposition 37.10, and computes the integral lattice of minors in Corollary 42.5.

* [Finite stages and sampling](../examples/relative_stages.py) compares cohomology in degrees two and three of the full closed category cone with the shifted inflation cone in Theorem 35.5. It tests two actions on a two-dimensional vector space over the field of order two and three maps from the first experiment. It checks the finite label calculation before applying the section functor of Corollary 37.11, and enumerates the sampling patterns in the relative cohomology example of Appendix C.

* [Global groups and cuts](../examples/cut_prices.py) enumerates labelled degree collisions and checks incidence ranks separately. It computes Smith forms and operator spaces in the examples of Sections 37.7 and 37.8. It includes the two triangles in the proof of Corollary 37.13, the small counterexample to recovery in Proposition 37.15 and the transfer calculation for a matched pair of Bronder.

## Appendix C

The nine calculations in [Appendix C](../paper/main.tex#L14484) use the following scripts.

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

The moment calculation uses formal lists of real gaps. The cubic example compares tensor entries exactly in characteristic zero and checks nonvanishing of a determinant by reduction modulo 31. The layer calculations use truncated polynomial rings. The fields of orders 9 and 16 supply interpolation nodes for the multiplication maps.
