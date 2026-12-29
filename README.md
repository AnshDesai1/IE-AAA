# IE-AAA in MATLAB

This repository contains Ansh Desai’s MATLAB implementation of the IE-AAA method of [Oscar P. Bruno, Manuel A. Santana, and Lloyd N. Trefethen](https://arxiv.org/abs/2405.19582). It computes interior Dirichlet eigenfrequencies for closed curves and scattering resonances for open cavities in two dimensions.

The [accompanying report](https://anshdesai1.github.io/notes/aaa.pdf) describes the discretization and numerical experiments for a kite-shaped domain and a circular cavity with a gap.

## Run a first example

Install [chunkIE](https://github.com/fastalgorithms/chunkie) and [Chebfun](https://www.chebfun.org/download/) and add them to your MATLAB path. Open MATLAB in the root of this repository. Run demos in a fresh workspace because the scripts clear variables and close figures.

```matlab
addpath('src', 'helpers', 'demos')
which chunkerfunc
which aaa
demo_closed_curve_search
```

Both `which` commands should print paths to the installed functions. The demo searches the real interval `[1.5, 6.5]` for eigenfrequencies of the kite. It prints the initial AAA poles, refined values, and smallest singular values of the discretized operator, then plots the modes.

For the open cavity, run `demo_open_cavity_search`. It searches a rectangle in the complex wavenumber plane and reports up to ten scattering poles.

## How the search works

1. Construct the Helmholtz single-layer matrix $F(k)$ using chunkIE.
2. For fixed random vectors $u$ and $v$, solve $F(k)x=v$ at each sample and evaluate $s(k)=u^*x$.
3. Fit a rational approximant to the samples with Chebfun’s `aaa`. Compare the poles found in a region with those found in its subdivisions.
4. Refine each candidate with the secant method applied to $1/s(k)$. A small minimum singular value of $F(k)$ provides a check on the result.

The search and refinement routines are in [src](src). The [helpers](helpers) directory contains sampling, filtering, and residual checks. Closed-curve searches use dense solves by default. Set `opts.use_flam = true` to use [FLAM](https://github.com/klho/FLAM) with chunkIE.

## Other examples

| MATLAB script | Experiment |
| --- | --- |
| [demo_closed_curve_large_eigenvalue](demos/demo_closed_curve_large_eigenvalue.m) | Refine a kite eigenfrequency near 100.18467. |
| [demo_closed_curve_large_range](demos/demo_closed_curve_large_range.m) | Search the unit circle over the interval `[1, 100]`. This is a larger computation. |
| [demo_open_flat_arc](demos/demo_open_flat_arc.m) | Solve a scattering problem on a flat screen. |
| [demo_open_circle](demos/demo_open_circle.m) | Plot the scattered field for a circular arc. |

## Reference

O. P. Bruno, M. A. Santana, and L. N. Trefethen (2024). [Evaluation of resonances: adaptivity and AAA rational approximation of randomly scalarized boundary integral resolvents](https://arxiv.org/abs/2405.19582).
