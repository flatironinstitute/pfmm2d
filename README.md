# pfmm2d — Periodic Fast Multipole Method in 2D

Fortran library for imposing periodic boundary conditions on
arbitrarily-shaped 2D lattices. Implements the fast method of
[Pei, Askham, Greengard, and Jiang (JCP 2023)][paper] for the
following kernels:

| Kernel | Driver | Notes |
|---|---|---|
| Laplace, real `log(r)` and complex `1/z^l` | `lpfmm2d` | charge-neutral source distribution required for `log` |
| Modified Helmholtz (Yukawa), `K_l(β r) e^{i l θ}` | `ypfmm2d` | |
| Stokes (Stokeslet + stresslet) | `spfmm2d` | |
| Modified Stokes | `mspfmm2d` | |

Both **singly periodic** (along x-axis) and **doubly periodic** unit
cells are supported. The unit cell has fundamental translation vectors
`e₁ = (d, 0)` and `e₂ = (ξ, η)` with `ξ² + η² ≤ d²` (long side aligned
along x-axis). The scheme is insensitive to cell aspect ratio and is
coupled to an adaptive [fmm2d](https://github.com/flatironinstitute/fmm2d)
in the near field; for strongly anisotropic cells the far-field is
accelerated using [finufft](https://github.com/flatironinstitute/finufft).

## Dependencies

Built and linked automatically as git submodules under `deps/`:

* [finufft](https://github.com/flatironinstitute/finufft) ≥ 2.2
* [fmm2d](https://github.com/flatironinstitute/fmm2d)

System libraries (must be present on your machine):

* `gfortran`, `gcc`
* FFTW3 with double + single precision and OpenMP variants
  (`libfftw3-dev`, `libfftw3-omp-dev`, `libfftw3-single-dev`,
  `libfftw3-omp-dev` on Debian / Ubuntu)
* BLAS / LAPACK
* `libgomp` (bundled with `gcc`)

## Build

```bash
git clone --recursive https://github.com/flatironinstitute/pfmm2d.git
cd pfmm2d
make deps     # builds the finufft and fmm2d submodules
make          # builds lib-static/libpfmm2d.a
make test     # builds the four periodicity-test drivers under test/
make bench    # builds test/bench100k
```

If you forgot `--recursive`, run `git submodule update --init --recursive`.
For non-default FFTW or compilers, copy `make.inc.example` to `make.inc`
and edit.

### Run the benchmark

```bash
ulimit -s unlimited      # bench100k uses large stack arrays
make runbench            # min-of-3 wall time for lpfmm2d, 100K random
                         # neutral charges, 1×1 cell, eps ∈ {1e-3,1e-6,1e-9}
```

### Run the periodicity tests

```bash
make runtest             # builds and runs all four testall*pfmm2d drivers
```

All five drivers pass at machine precision:

* `test/bench100k` — `ier = 0` at all three precisions, ~2.2/2.4/2.7 s
  single-thread on the JCP problem (100K random neutral charges,
  doubly-periodic 1×1 cell).
* `test/testalllpfmm2d` — passes 16 cases (singly + doubly periodic,
  three shears, four aspect ratios) at eps = 1e-12.
* `test/testallypfmm2d` / `testallspfmm2d` / `testmspfmm2d` — pass at
  machine precision.

## Calling pfmm2d

Doubly-periodic Laplace `log(r)` example, source-only potential:

```fortran
real *8     :: cellpars(3), sources(2,ns), targ(2,nt)
complex *16 :: charge(nd,ns), pot(nd,ns), grad(nd,2,ns), hess(nd,3,ns)
complex *16 :: pottarg(nd,nt), gradtarg(nd,2,nt), hesstarg(nd,3,nt)
real *8     :: dipvec(nd,2,ns)
complex *16 :: dipstr(nd,ns)
integer     :: ier

cellpars(1) = d        ! width   — long side aligned along x
cellpars(2) = eta      ! height
cellpars(3) = xi       ! shear; xi**2 + eta**2 <= d**2

iper      = 2          ! 1 = singly periodic, 2 = doubly periodic
ifnear    = 1          ! 1 = use FMM for near field, 0 = direct
ifcharge  = 1
ifdipole  = 0
ifpgh     = 1          ! 1=pot, 2=pot+grad, 3=pot+grad+hess
ifpghtarg = 1

! NOTE: for the Laplace log kernel, charges must be charge-neutral:
!         sum_j charge(:,j) = 0
call lpfmm2d(nd, eps, cellpars, iper, ifnear, &
             ns, sources, ifcharge, charge, ifdipole, dipstr, dipvec, &
             ifpgh, pot, grad, hess, &
             nt, targ, ifpghtarg, pottarg, gradtarg, hesstarg, ier)
```

See the docstring at the top of each driver in `src/` for full argument
documentation. `bench100k.f` is a minimal stand-alone Laplace driver.

## Repository layout

```
src/         pfmm2d source: kernel drivers, plane-wave expansions,
             direct evaluators, quadrature tables
test/        bench100k + four testall*pfmm2d periodicity-test drivers
examples/    figure1.f, figure2.f, figure3.f — paper-reproducibility drivers
deps/        finufft and fmm2d submodules
docs/        additional notes
```

## Citation

If you use pfmm2d, please cite both the software repository and:

> R. Pei, T. Askham, L. Greengard, and S. Jiang.
> **A fast method for imposing periodic boundary conditions on
> arbitrarily-shaped lattices in two dimensions.**
> *Journal of Computational Physics*, 474:111792, 2023.
> [doi:10.1016/j.jcp.2022.111792][paper]

```bibtex
@article{pei2023jcp,
  title   = {A fast method for imposing periodic boundary conditions
             on arbitrarily-shaped lattices in two dimensions},
  author  = {Pei, Ruqi and Askham, Travis and Greengard, Leslie
             and Jiang, Shidong},
  journal = {Journal of Computational Physics},
  volume  = {474},
  pages   = {111792},
  year    = {2023},
  publisher = {Elsevier},
  doi     = {10.1016/j.jcp.2022.111792}
}
```

## Authors

Lead developer: **Shidong Jiang** (Flatiron Institute).

The library is a software companion to the paper above; see [`AUTHORS`](AUTHORS).

## License

[Apache 2.0](LICENSE), with bundled-file carve-outs for `src/helmbhrouts.f`
(BSD-3, Travis Askham) and `test/dlaran.f` (LAPACK BSD-3).

[paper]: https://doi.org/10.1016/j.jcp.2022.111792
