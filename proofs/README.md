# CP2K Formal Proofs (Lean 4)

This directory contains machine-checked formal proofs in [Lean 4](https://lean-lang.org/)
for mathematical algorithms and reference implementations in CP2K.

## Building & Checking Proofs

Install Lean 4 via [`elan`](https://github.com/leanprover/elan), then run:

```bash
cd proofs
lake exe cache get
lake build
```

`lake build` succeeds with zero warnings and zero `sorry`s only when every theorem is
completely verified by Lean's kernel.

## Structure

- `CP2K/Grid/` — Formal proofs for the `src/grid/ref` collocation and integration
  reference backend (and shared `src/grid/common/` operator formulas):
  - `Basic.lean`: `ncoset`/`coset` bijection, `modulo`, primitive Cartesian Gaussians,
    and analytical partial derivatives.
  - `PreparePab.lean`: Exact differential operator correctness and `ldiffs` shell bounds
    for all `GRID_FUNC_*` modes in `src/grid/common/grid_prepare_pab.h`.
  - `ProcessVab.lean`: Exact analytical `hab`, nuclear force, and virial identities
    (with and without `compute_tau`) and `process_get_ldiffs` bounds in
    `src/grid/common/grid_process_vab.h`.
  - `Collint.lean`: Gaussian product theorem (`cab_to_cxyz`), orthorhombic 1D-staged
    contractions, general-cell iterative lattice transform (`general_cxyz_to_cijk`),
    Mathieu's 2D-table factorization with `exp_table_num_squarings` overflow bound,
    collocate–integrate adjointness, and parallel grid reduction.
