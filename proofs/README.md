# CP2K Formal Proofs (Lean 4)

This directory contains machine-checked formal proofs in [Lean 4](https://lean-lang.org/)
for mathematical algorithms, reference implementations, and CPU SIMD kernels in CP2K.

## Building & Checking Proofs

Install Lean 4 via [`elan`](https://github.com/leanprover/elan), then run:

```bash
python3 proofs/tools/c_to_lean.py --check
cd proofs
lake exe cache get
lake build
```

`c_to_lean.py --check` verifies that `CP2K/Grid/Extracted.lean` is byte-for-byte in sync
with the live C sources (`src/grid/common/` and `src/grid/cpu/`), failing closed on any
unsupported C construct or source drift. `lake build` succeeds with zero `sorry`s only
when every theorem is completely verified by Lean's kernel.

## Structure

- `tools/c_to_lean.py` — Fail-closed C AST → Lean 4 extractor (`gcc -E` + `pycparser`)
  keeping the C headers as the single source of truth. Run with `--check` in CI.
- `CP2K/Grid/` — Formal proofs for the `src/grid/ref` reference backend, shared
  `src/grid/common/` operator formulas, and `src/grid/cpu/` AVX2 kernels:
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
  - `Avx2.lean`: Exact-real model of `<immintrin.h>` AVX2/FMA intrinsics (`__m256d`,
    `_mm256_fmadd_pd`, `_mm256_hadd_pd`, `_mm256_permute2f128_pd`, `_mm256_blend_pd`,
    unaligned loads/stores) and aliasing-safe store/add lemmas.
  - `Extracted.lean`: Auto-generated Lean 4 definitions extracted directly from
    `src/grid/common/grid_constants.h`, `grid_prepare_pab.h`, `grid_process_vab.h`, and
    `src/grid/cpu/grid_cpu_collint.h` (`ortho_cx_to_grid_{scalar,avx2}`).
  - `ExtractedProofs.lean`: Machine-checked proofs directly against the auto-extracted C
    code, including end-to-end equivalence of `ortho_cx_to_grid_avx2` (both collocate
    and integrate, with arbitrary pointer aliasing) to 4 scalar kernel calls.
