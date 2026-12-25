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

## Appendix C

The seven calculations in [Appendix C](../paper/main.tex#L9890) use the following scripts.

| Calculation | Script |
| --- | --- |
| Truncated diagrams | [finite_marks.py](finite_marks.py) |
| Triangular zeros and ramification | [kernels_and_layers.py](kernels_and_layers.py) |
| Repeated gaps | [moments_and_blocks.py](moments_and_blocks.py) |
| Norm descent | [norm.py](norm.py) |
| Nilpotent terms | [moments_and_blocks.py](moments_and_blocks.py) |
| Annihilator quotients | [kernels_and_layers.py](kernels_and_layers.py) |
| Order of summation | [moments_and_blocks.py](moments_and_blocks.py) |

The moment calculation uses formal lists of real gaps. The cubic example compares tensor entries exactly in characteristic zero and checks nonvanishing of a determinant by reduction modulo 31. The layer calculations use truncated polynomial rings. The fields of orders 9 and 16 supply interpolation nodes for the multiplication maps.
