/-
  CP2K: A general program to perform molecular dynamics simulations
  Copyright 2000-2026 CP2K developers group <https://cp2k.org>

  SPDX-License-Identifier: BSD-3-Clause
-/
import CP2K.Grid.Extracted
import CP2K.Grid.ProcessVab

/-!
# Formal Proofs Directly Against Auto-Extracted CP2K C Code

Proves correctness directly on the Lean definitions auto-extracted from the live C
sources by `proofs/tools/c_to_lean.py`:
1. `extracted_prepare_pab_correct` & `extracted_prepare_get_ldiffs_eq` (`grid_prepare_pab.h`)
2. `extracted_get_hab_correct`, `extracted_get_force_{a,b}_correct`,
   `extracted_get_virial_{a,b}_correct`, `extracted_process_get_ldiffs_eq` (`grid_process_vab.h`)
3. `extracted_avx2_collocate_eq_scalar`: exact equivalence of `ortho_cx_to_grid_avx2`
   to 4 calls of `ortho_cx_to_grid_scalar` for all `lp` and arbitrary aliasing `g0..g3`
   (`src/grid/cpu/grid_cpu_collint.h`, `GRID_DO_COLLOCATE = 1`).
4. `extracted_avx2_integrate_eq_scalar`: exact equivalence of `ortho_cx_to_grid_avx2`
   (including `_mm256_hadd_pd` / `_mm256_permute2f128_pd` / `_mm256_blend_pd`) to 4 calls of
   `ortho_cx_to_grid_scalar` for all `lp` (`src/grid/cpu/grid_cpu_collint.h`, `GRID_DO_COLLOCATE = 0`).
-/

namespace CP2K.Grid.ExtractedProofs

open CP2K.Grid
open CP2K.Grid.Avx2
open CP2K.Grid.Extracted

/-- Map the 35 auto-extracted C `enum grid_func` constants to our structured `GridFunc`. -/
def toGridFunc : CGridFunc → GridFunc
  | .GRID_FUNC_AB => .AB
  | .GRID_FUNC_DADB => .DADB
  | .GRID_FUNC_ADBmDAB_X => .ADBmDAB 0
  | .GRID_FUNC_ADBmDAB_Y => .ADBmDAB 1
  | .GRID_FUNC_ADBmDAB_Z => .ADBmDAB 2
  | .GRID_FUNC_ARDBmDARB_XX => .ARDBmDARB 0 0
  | .GRID_FUNC_ARDBmDARB_XY => .ARDBmDARB 0 1
  | .GRID_FUNC_ARDBmDARB_XZ => .ARDBmDARB 0 2
  | .GRID_FUNC_ARDBmDARB_YX => .ARDBmDARB 1 0
  | .GRID_FUNC_ARDBmDARB_YY => .ARDBmDARB 1 1
  | .GRID_FUNC_ARDBmDARB_YZ => .ARDBmDARB 1 2
  | .GRID_FUNC_ARDBmDARB_ZX => .ARDBmDARB 2 0
  | .GRID_FUNC_ARDBmDARB_ZY => .ARDBmDARB 2 1
  | .GRID_FUNC_ARDBmDARB_ZZ => .ARDBmDARB 2 2
  | .GRID_FUNC_DABpADB_X => .DABpADB 0
  | .GRID_FUNC_DABpADB_Y => .DABpADB 1
  | .GRID_FUNC_DABpADB_Z => .DABpADB 2
  | .GRID_FUNC_DAB_X => .DAB 0
  | .GRID_FUNC_DAB_Y => .DAB 1
  | .GRID_FUNC_DAB_Z => .DAB 2
  | .GRID_FUNC_ADB_X => .ADB 0
  | .GRID_FUNC_ADB_Y => .ADB 1
  | .GRID_FUNC_ADB_Z => .ADB 2
  | .GRID_FUNC_CORE_X => .CORE 0
  | .GRID_FUNC_CORE_Y => .CORE 1
  | .GRID_FUNC_CORE_Z => .CORE 2
  | .GRID_FUNC_DX => .Di 0
  | .GRID_FUNC_DY => .Di 1
  | .GRID_FUNC_DZ => .Di 2
  | .GRID_FUNC_DXDY => .DiDj 0
  | .GRID_FUNC_DYDZ => .DiDj 1
  | .GRID_FUNC_DZDX => .DiDj 2
  | .GRID_FUNC_DXDX => .Di2 0
  | .GRID_FUNC_DYDY => .Di2 1
  | .GRID_FUNC_DZDZ => .Di2 2

/-! ## 1. Extracted `grid_prepare_pab.h` Proofs -/

theorem extracted_prepare_get_ldiffs_eq (func : CGridFunc) :
    Extracted.prepare_get_ldiffs func = prepareGetLDiffs (toGridFunc func) := by
  cases func <;> rfl

/-- The auto-extracted C `prepare_pab` evaluates identically to our verified `preparePab`
    on any bilinear kernel `K`. -/
theorem extracted_prepare_pab_eq (K : Orbital → Orbital → ℝ) (func : CGridFunc)
    (a b : Orbital) (zeta zetb pab_val : ℝ) :
    evalTerms K (Extracted.prepare_pab func a b zeta zetb pab_val) =
      evalTerms K (preparePab (toGridFunc func) a b zeta zetb pab_val) := by
  have hfr : List.finRange 3 = [0, 1, 2] := by decide
  have hn0 : nextAxis 0 = 1 := rfl
  have hn1 : nextAxis 1 = 2 := rfl
  have hn2 : nextAxis 2 = 0 := rfl
  cases func <;>
    simp only [toGridFunc, Extracted.prepare_pab, preparePab,
      Extracted.prepare_pab_AB, Extracted.prepare_pab_DADB, Extracted.prepare_pab_ADBmDAB,
      Extracted.prepare_pab_ARDBmDARB, Extracted.prepare_pab_DABpADB, Extracted.prepare_pab_DAB,
      Extracted.prepare_pab_ADB, Extracted.prepare_pab_core, Extracted.prepare_pab_Di,
      Extracted.prepare_pab_DiDj, Extracted.prepare_pab_Di2,
      Extracted.oneterm_dijdij, Extracted.oneterm_diidii, onetermDiDj, onetermDi2,
      hn0, hn1, hn2, hfr, List.flatMap_cons, List.flatMap_nil, List.append_nil,
      evalTerms_append, evalTerms_cons, evalTerms_nil, add_zero, Fin.reduceEq, ↓reduceIte] <;>
    ring

/-- **End-to-end analytical correctness of the auto-extracted C `prepare_pab`**
    from `src/grid/common/grid_prepare_pab.h`. -/
theorem extracted_prepare_pab_correct (func : CGridFunc) (Ra Rb : Fin 3 → ℝ)
    (zeta zetb pab_val : ℝ) (a b : Orbital) (r : Fin 3 → ℝ) :
    evalTerms (fun x y => pgf Ra zeta x r * pgf Rb zetb y r)
        (Extracted.prepare_pab func a b zeta zetb pab_val) =
      pab_val * gridFuncSpec (toGridFunc func) Ra Rb zeta zetb a b r := by
  rw [extracted_prepare_pab_eq, preparePab_correct]

/-! ## 2. Extracted `grid_process_vab.h` Proofs -/

theorem extracted_process_get_ldiffs_eq (cf cv ct : Bool) :
    Extracted.process_get_ldiffs cf cv ct = processGetLDiffs cf cv ct := by
  cases cf <;> cases cv <;> cases ct <;> rfl

theorem extracted_get_hab_eq (a b : Orbital) (zeta zetb : ℝ) (cab : Orbital → Orbital → ℝ)
    (compute_tau : Bool) :
    Extracted.get_hab a b zeta zetb cab compute_tau =
      evalTerms cab (getHabTerms a b zeta zetb compute_tau) := by
  have hfr : List.finRange 3 = [0, 1, 2] := by decide
  cases compute_tau <;>
    simp only [Extracted.get_hab, getHabTerms, tauCombine, hfr, Bool.not_false, Bool.not_true,
      Bool.false_eq_true, ↓reduceIte, List.flatMap_cons, List.flatMap_nil, List.append_nil,
      List.map_cons, List.map_nil, evalTerms_append, evalTerms_cons, evalTerms_nil, add_zero,
      Fin.sum_univ_three] <;>
    ring

theorem extracted_get_force_a_eq (a b : Orbital) (i : Fin 3) (zeta zetb : ℝ)
    (cab : Orbital → Orbital → ℝ) (compute_tau : Bool) :
    Extracted.get_force_a a b i zeta zetb cab compute_tau =
      evalTerms cab (getForceATerms a b i zeta zetb compute_tau) := by
  have hfr : List.finRange 3 = [0, 1, 2] := by decide
  cases compute_tau <;>
    simp only [Extracted.get_force_a, Extracted.get_force_a_normal, getForceATerms,
      getForceANormalTerms, tauCombine, hfr, Bool.not_false, Bool.not_true, Bool.false_eq_true,
      ↓reduceIte, List.flatMap_cons, List.flatMap_nil, List.append_nil, List.map_cons,
      List.map_nil, evalTerms_append, evalTerms_cons, evalTerms_nil, add_zero,
      Fin.sum_univ_three] <;>
    ring

theorem extracted_get_force_b_eq (a b : Orbital) (i : Fin 3) (zeta zetb : ℝ)
    (rab : Fin 3 → ℝ) (cab : Orbital → Orbital → ℝ) (compute_tau : Bool) :
    Extracted.get_force_b a b i zeta zetb rab cab compute_tau =
      evalTerms cab (getForceBTerms a b i zeta zetb rab compute_tau) := by
  have hfr : List.finRange 3 = [0, 1, 2] := by decide
  cases compute_tau <;>
    simp only [Extracted.get_force_b, Extracted.get_force_b_normal, getForceBTerms,
      getForceBNormalTerms, tauCombine, hfr, Bool.not_false, Bool.not_true, Bool.false_eq_true,
      ↓reduceIte, List.flatMap_cons, List.flatMap_nil, List.append_nil, List.map_cons,
      List.map_nil, evalTerms_append, evalTerms_cons, evalTerms_nil, add_zero,
      Fin.sum_univ_three] <;>
    ring

theorem extracted_get_virial_a_eq (a b : Orbital) (i j : Fin 3) (zeta zetb : ℝ)
    (cab : Orbital → Orbital → ℝ) (compute_tau : Bool) :
    Extracted.get_virial_a a b i j zeta zetb cab compute_tau =
      evalTerms cab (getVirialATerms a b i j zeta zetb compute_tau) := by
  have hfr : List.finRange 3 = [0, 1, 2] := by decide
  cases compute_tau <;>
    simp only [Extracted.get_virial_a, Extracted.get_virial_a_normal, getVirialATerms,
      getVirialANormalTerms, tauCombine, hfr, Bool.not_false, Bool.not_true, Bool.false_eq_true,
      ↓reduceIte, List.flatMap_cons, List.flatMap_nil, List.append_nil, List.map_cons,
      List.map_nil, evalTerms_append, evalTerms_cons, evalTerms_nil, add_zero,
      Fin.sum_univ_three] <;>
    ring

private theorem extracted_get_virial_b_normal_eq (a b : Orbital) (i j : Fin 3) (zetb : ℝ)
    (rab : Fin 3 → ℝ) (cab : Orbital → Orbital → ℝ) :
    Extracted.get_virial_b_normal a b i j zetb rab cab =
      evalTerms cab (getVirialBNormalTerms a b i j zetb rab) := by
  unfold Extracted.get_virial_b_normal getVirialBNormalTerms
  by_cases h0 : b.comp j = 0
  · simp only [h0, beq_self_eq_true, ↓reduceIte, evalTerms_append, evalTerms_cons, evalTerms_nil,
      add_zero]
    ring
  · have hbeq : (b.comp j == 0) = false := beq_false_of_ne h0
    simp only [h0, hbeq, Bool.false_eq_true, ↓reduceIte, evalTerms_append, evalTerms_cons,
      evalTerms_nil, add_zero]
    ring

theorem extracted_get_virial_b_eq (a b : Orbital) (i j : Fin 3) (zeta zetb : ℝ)
    (rab : Fin 3 → ℝ) (cab : Orbital → Orbital → ℝ) (compute_tau : Bool) :
    Extracted.get_virial_b a b i j zeta zetb rab cab compute_tau =
      evalTerms cab (getVirialBTerms a b i j zeta zetb rab compute_tau) := by
  have hfr : List.finRange 3 = [0, 1, 2] := by decide
  cases compute_tau with
  | false =>
    simp only [Extracted.get_virial_b, getVirialBTerms, Bool.not_false, ↓reduceIte]
    exact extracted_get_virial_b_normal_eq a b i j zetb rab cab
  | true =>
    simp only [Extracted.get_virial_b, getVirialBTerms, tauCombine, hfr, Bool.not_true,
      Bool.false_eq_true, ↓reduceIte, List.flatMap_cons, List.flatMap_nil, List.append_nil,
      evalTerms_append, Fin.sum_univ_three]
    have hscale : ∀ (c : ℝ) (ts : List CabTerm),
        evalTerms cab (ts.map fun t => ⟨t.a, t.b, c * t.coeff⟩) = c * evalTerms cab ts := by
      intro c ts
      induction ts with
      | nil => simp
      | cons t ts ih => simp only [List.map_cons, evalTerms_cons, ih]; ring
    simp only [hscale, ← extracted_get_virial_b_normal_eq]
    ring

/-- **End-to-end analytical correctness of the auto-extracted C `get_virial_b`**
    from `src/grid/common/grid_process_vab.h`. -/
theorem extracted_get_virial_b_correct (Ra Rb : Fin 3 → ℝ) (zeta zetb : ℝ) (a b : Orbital)
    (i j : Fin 3) (compute_tau : Bool) (r : Fin 3 → ℝ) :
    Extracted.get_virial_b a b i j zeta zetb (fun d => Rb d - Ra d)
        (fun x y => pgf Ra zeta x r * pgf Rb zetb y r) compute_tau =
      if !compute_tau then
        (r i - Rb i) * pgf Ra zeta a r * partialDeriv j (fun c => pgf c zetb b r) Rb
      else
        0.5 * ∑ k : Fin 3,
          (r i - Rb i) * partialDeriv k (pgf Ra zeta a) r *
            partialDeriv j (fun c => partialDeriv k (pgf c zetb b) r) Rb := by
  rw [extracted_get_virial_b_eq, getVirialB_correct]

/-! ## 3. Extracted AVX2 Collocate Equivalence (`src/grid/cpu/grid_cpu_collint.h`) -/

/-- Closed form of the scalar collocate fold: accumulates `∑_{lxp = 0}^{lp} cx[4*lxp + m] * pol[0][lxp][idx]`. -/
private theorem scalar_collocate_fold_eq (lp idx : ℕ) (pol : ℕ → ℕ → ℕ → ℝ) (cx : ℕ → ℝ) :
    (List.range (lp + 1)).foldl (fun (r0, r1, r2, r3) lxp =>
      let p := pol 0 lxp idx
      (r0 + cx (lxp * 4 + 0) * p, r1 + cx (lxp * 4 + 1) * p,
       r2 + cx (lxp * 4 + 2) * p, r3 + cx (lxp * 4 + 3) * p))
      (0, 0, 0, 0) =
    (∑ lxp ∈ Finset.range (lp + 1), cx (lxp * 4 + 0) * pol 0 lxp idx,
     ∑ lxp ∈ Finset.range (lp + 1), cx (lxp * 4 + 1) * pol 0 lxp idx,
     ∑ lxp ∈ Finset.range (lp + 1), cx (lxp * 4 + 2) * pol 0 lxp idx,
     ∑ lxp ∈ Finset.range (lp + 1), cx (lxp * 4 + 3) * pol 0 lxp idx) := by
  induction lp with
  | zero =>
    simp [List.range_succ]
  | succ k ih =>
    rw [List.range_succ, List.foldl_append, ih]
    simp only [List.foldl_cons, List.foldl_nil, Finset.sum_range_succ]

/-- Closed form of the AVX2 collocate fold: lane `d ∈ {0,1,2,3}` of `r_vec_m` equals
    `∑_{lxp = 0}^{lp} cx[4*lxp + m] * pol[0][lxp][icmax + d]`. -/
private theorem avx2_collocate_fold_eq (lp icmax : ℕ) (pol : ℕ → ℕ → ℕ → ℝ) (cx : ℕ → ℝ) :
    let p0 := mm256_loadu_pd (pol 0 0) icmax
    let init := (mm256_mul_pd p0 (mm256_set1_pd (cx 0)),
                 mm256_mul_pd p0 (mm256_set1_pd (cx 1)),
                 mm256_mul_pd p0 (mm256_set1_pd (cx 2)),
                 mm256_mul_pd p0 (mm256_set1_pd (cx 3)))
    (List.range lp).foldl (fun (r_vec_0, r_vec_1, r_vec_2, r_vec_3) lxp_m1 =>
      let lxp := lxp_m1 + 1
      let p_vec := mm256_loadu_pd (pol 0 lxp) icmax
      let r_vec_0 := mm256_fmadd_pd p_vec (mm256_set1_pd (cx (lxp * 4 + 0))) r_vec_0
      let r_vec_1 := mm256_fmadd_pd p_vec (mm256_set1_pd (cx (lxp * 4 + 1))) r_vec_1
      let r_vec_2 := mm256_fmadd_pd p_vec (mm256_set1_pd (cx (lxp * 4 + 2))) r_vec_2
      let r_vec_3 := mm256_fmadd_pd p_vec (mm256_set1_pd (cx (lxp * 4 + 3))) r_vec_3
      (r_vec_0, r_vec_1, r_vec_2, r_vec_3))
      init =
    let s := fun m d => ∑ lxp ∈ Finset.range (lp + 1), cx (lxp * 4 + m) * pol 0 lxp (icmax + d)
    ((s 0 0, s 0 1, s 0 2, s 0 3),
     (s 1 0, s 1 1, s 1 2, s 1 3),
     (s 2 0, s 2 1, s 2 2, s 2 3),
     (s 3 0, s 3 1, s 3 2, s 3 3)) := by
  induction lp with
  | zero =>
    simp only [List.range_zero, List.foldl_nil, Finset.sum_range_one, mm256_loadu_pd,
      mm256_mul_pd, mm256_set1_pd, Nat.zero_mul, Nat.zero_add, Nat.add_zero]
    refine Prod.ext ?_ (Prod.ext ?_ (Prod.ext ?_ ?_)) <;>
      refine Prod.ext (by ring) (Prod.ext (by ring) (Prod.ext (by ring) (by ring)))
  | succ k ih =>
    dsimp only at ih ⊢
    rw [List.range_succ, List.foldl_append, ih]
    simp only [List.foldl_cons, List.foldl_nil, Finset.sum_range_succ, mm256_loadu_pd,
      mm256_fmadd_pd, mm256_add_pd, mm256_mul_pd, mm256_set1_pd, Nat.add_zero]
    refine Prod.ext ?_ (Prod.ext ?_ (Prod.ext ?_ ?_)) <;>
      refine Prod.ext (by ring) (Prod.ext (by ring) (Prod.ext (by ring) (by ring)))

/-- **AVX2 Collocate Correctness Theorem (`src/grid/cpu/grid_cpu_collint.h`)**:
    The auto-extracted `ortho_cx_to_grid_avx2` (`GRID_DO_COLLOCATE = 1`) computes the
    **exact same grid** as 4 consecutive calls to `ortho_cx_to_grid_scalar` at `i, i+1, i+2, i+3`,
    for all angular momenta `lp` and **arbitrary `g0, g1, g2, g3` (even when pointers alias
    on wrapping periodic cubes!)**. -/
theorem extracted_avx2_collocate_eq_scalar
    (lp cmax i : ℕ) (pol : ℕ → ℕ → ℕ → ℝ) (cx : ℕ → ℝ)
    (grid : ℕ → ℝ) (g0 g1 g2 g3 : ℕ) :
    Extracted.ortho_cx_to_grid_avx2_collocate lp cmax i pol cx grid g0 g1 g2 g3 =
      let grid := Extracted.ortho_cx_to_grid_scalar_collocate lp cmax i       pol cx grid g0       g1       g2       g3
      let grid := Extracted.ortho_cx_to_grid_scalar_collocate lp cmax (i + 1) pol cx grid (g0 + 1) (g1 + 1) (g2 + 1) (g3 + 1)
      let grid := Extracted.ortho_cx_to_grid_scalar_collocate lp cmax (i + 2) pol cx grid (g0 + 2) (g1 + 2) (g2 + 2) (g3 + 2)
      let grid := Extracted.ortho_cx_to_grid_scalar_collocate lp cmax (i + 3) pol cx grid (g0 + 3) (g1 + 3) (g2 + 3) (g3 + 3)
      grid := by
  unfold Extracted.ortho_cx_to_grid_avx2_collocate Extracted.ortho_cx_to_grid_scalar_collocate
  dsimp only
  rw [avx2_collocate_fold_eq]
  rw [scalar_collocate_fold_eq, scalar_collocate_fold_eq,
      scalar_collocate_fold_eq, scalar_collocate_fold_eq]
  dsimp only
  simp only [storeu_add_loadu_eq_addAt]
  -- Normalize `i + d + cmax` to `i + cmax + d`
  have hi0 : i + cmax + 0 = i + cmax := by omega
  have hi1 : i + 1 + cmax = i + cmax + 1 := by omega
  have hi2 : i + 2 + cmax = i + cmax + 2 := by omega
  have hi3 : i + 3 + cmax = i + cmax + 3 := by omega
  simp only [hi0, hi1, hi2, hi3]
  -- Both sides add the exact same 16 `(index, value)` pairs into `grid`;
  -- `addAt_eval` flattens them into a sum so `ring` proves arbitrary aliasing without case splitting!
  funext k
  simp only [addAt_eval]
  ring

/-! ## 4. Extracted AVX2 Integrate Equivalence (`src/grid/cpu/grid_cpu_collint.h`) -/

/-- The 4-way horizontal dot-product shuffle sequence (`hadd` + `permute2f128 0x21` + `blend 0b1100` + `add`)
    in `ortho_cx_to_grid_avx2` (`GRID_DO_COLLOCATE = 0`) computes the exact 4 dot products! -/
theorem avx2_four_dot_products (p v0 v1 v2 v3 : Vec4d) :
    let xy0 := mm256_mul_pd p v0
    let xy1 := mm256_mul_pd p v1
    let xy2 := mm256_mul_pd p v2
    let xy3 := mm256_mul_pd p v3
    let temp01 := mm256_hadd_pd xy0 xy1
    let temp23 := mm256_hadd_pd xy2 xy3
    let swapped := mm256_permute2f128_pd temp01 temp23 33
    let blended := mm256_blend_pd temp01 temp23 12
    mm256_add_pd swapped blended =
      (v0.1 * p.1 + v0.2.1 * p.2.1 + v0.2.2.1 * p.2.2.1 + v0.2.2.2 * p.2.2.2,
       v1.1 * p.1 + v1.2.1 * p.2.1 + v1.2.2.1 * p.2.2.1 + v1.2.2.2 * p.2.2.2,
       v2.1 * p.1 + v2.2.1 * p.2.1 + v2.2.2.1 * p.2.2.1 + v2.2.2.2 * p.2.2.2,
       v3.1 * p.1 + v3.2.1 * p.2.1 + v3.2.2.1 * p.2.2.1 + v3.2.2.2 * p.2.2.2) := by
  simp only [mm256_mul_pd, mm256_hadd_pd, mm256_permute2f128_pd, mm256_blend_pd,
    mm256_add_pd, Avx2.selectHalf128, Nat.reduceDiv, Nat.reduceMod, Nat.zero_ne_one, ↓reduceIte]
  refine Prod.ext (by ring) (Prod.ext (by ring) (Prod.ext (by ring) (by ring)))

private theorem integrate_fold_generic (lp : ℕ) (f0 f1 f2 f3 : ℕ → ℝ) (cx : ℕ → ℝ) (k : ℕ) :
    ((List.range (lp + 1)).foldl (fun cx lxp =>
      let cx := addAt cx (lxp * 4 + 0) (f0 lxp)
      let cx := addAt cx (lxp * 4 + 1) (f1 lxp)
      let cx := addAt cx (lxp * 4 + 2) (f2 lxp)
      let cx := addAt cx (lxp * 4 + 3) (f3 lxp)
      cx) cx) k =
    cx k + if k / 4 ≤ lp then
      match k % 4 with | 0 => f0 (k / 4) | 1 => f1 (k / 4) | 2 => f2 (k / 4) | _ => f3 (k / 4)
    else 0 := by
  induction lp generalizing cx with
  | zero =>
    simp only [List.range_succ, List.range_zero, List.nil_append, List.foldl_cons, List.foldl_nil,
      Nat.zero_mul, Nat.zero_add, addAt_eval]
    by_cases hdiv : k / 4 = 0
    · have hmod : k = 0 ∨ k = 1 ∨ k = 2 ∨ k = 3 := by omega
      rcases hmod with rfl | rfl | rfl | rfl <;> simp
    · have h0 : k ≠ 0 := by omega
      have h1 : k ≠ 1 := by omega
      have h2 : k ≠ 2 := by omega
      have h3 : k ≠ 3 := by omega
      have hgt : ¬(k / 4 ≤ 0) := by omega
      simp [h0, h1, h2, h3, hgt]
  | succ m ih =>
    rw [List.range_succ, List.foldl_append, List.foldl_cons, List.foldl_nil]
    simp only [addAt_eval, ih]
    by_cases hdiv : k / 4 = m + 1
    · rw [hdiv]
      simp only [show ¬(m + 1 ≤ m) by omega, show m + 1 ≤ m + 1 by omega, ↓reduceIte]
      have hmod : k % 4 = 0 ∨ k % 4 = 1 ∨ k % 4 = 2 ∨ k % 4 = 3 := by omega
      rcases hmod with hm | hm | hm | hm <;>
        (simp only [hm]; split_ifs <;> first | omega | ring)
    · have hiff : k / 4 ≤ m + 1 ↔ k / 4 ≤ m := by omega
      simp only [hiff]
      split_ifs <;> first | omega | ring

/-- **AVX2 Integrate Correctness Theorem (`src/grid/cpu/grid_cpu_collint.h`)**:
    The auto-extracted `ortho_cx_to_grid_avx2` (`GRID_DO_COLLOCATE = 0`)—including its
    `_mm256_hadd_pd` / `_mm256_permute2f128_pd` / `_mm256_blend_pd` 4-way horizontal dot-product
    shuffle—computes the **exact same `cx` array** as 4 consecutive calls to
    `ortho_cx_to_grid_scalar` at `i, i+1, i+2, i+3` for all `lp`! -/
theorem extracted_avx2_integrate_eq_scalar
    (lp cmax i : ℕ) (pol : ℕ → ℕ → ℕ → ℝ) (cx : ℕ → ℝ)
    (grid : ℕ → ℝ) (g0 g1 g2 g3 : ℕ) :
    Extracted.ortho_cx_to_grid_avx2_integrate lp cmax i pol cx grid g0 g1 g2 g3 =
      let cx := Extracted.ortho_cx_to_grid_scalar_integrate lp cmax i       pol cx grid g0       g1       g2       g3
      let cx := Extracted.ortho_cx_to_grid_scalar_integrate lp cmax (i + 1) pol cx grid (g0 + 1) (g1 + 1) (g2 + 1) (g3 + 1)
      let cx := Extracted.ortho_cx_to_grid_scalar_integrate lp cmax (i + 2) pol cx grid (g0 + 2) (g1 + 2) (g2 + 2) (g3 + 2)
      let cx := Extracted.ortho_cx_to_grid_scalar_integrate lp cmax (i + 3) pol cx grid (g0 + 3) (g1 + 3) (g2 + 3) (g3 + 3)
      cx := by
  funext k
  unfold Extracted.ortho_cx_to_grid_avx2_integrate Extracted.ortho_cx_to_grid_scalar_integrate
  dsimp only
  -- Rewrite the AVX2 loop body into 4 `addAt` updates via `avx2_four_dot_products`
  have havx_step : ∀ (cx' : ℕ → ℝ) (lxp : ℕ),
      (let p_vec := mm256_loadu_pd (pol 0 lxp) (i + cmax)
       let xy0 := mm256_mul_pd p_vec (mm256_loadu_pd grid g0)
       let xy1 := mm256_mul_pd p_vec (mm256_loadu_pd grid g1)
       let xy2 := mm256_mul_pd p_vec (mm256_loadu_pd grid g2)
       let xy3 := mm256_mul_pd p_vec (mm256_loadu_pd grid g3)
       let temp01 := mm256_hadd_pd xy0 xy1
       let temp23 := mm256_hadd_pd xy2 xy3
       let swapped := mm256_permute2f128_pd temp01 temp23 33
       let blended := mm256_blend_pd temp01 temp23 12
       let r_vec := mm256_add_pd swapped blended
       mm256_storeu_pd cx' (lxp * 4) (mm256_add_pd r_vec (mm256_loadu_pd cx' (lxp * 4)))) =
      (let d := fun g =>
         grid g * pol 0 lxp (i + cmax) + grid (g + 1) * pol 0 lxp (i + cmax + 1) +
         grid (g + 2) * pol 0 lxp (i + cmax + 2) + grid (g + 3) * pol 0 lxp (i + cmax + 3)
       addAt (addAt (addAt (addAt cx' (lxp * 4 + 0) (d g0)) (lxp * 4 + 1) (d g1))
         (lxp * 4 + 2) (d g2)) (lxp * 4 + 3) (d g3)) := by
    intro cx' lxp
    dsimp only
    rw [avx2_four_dot_products]
    have hcomm : ∀ a b : Vec4d, mm256_add_pd a b = mm256_add_pd b a := by
      intro a b; simp only [mm256_add_pd]
      refine Prod.ext (by ring) (Prod.ext (by ring) (Prod.ext (by ring) (by ring)))
    rw [hcomm, storeu_add_loadu_eq_addAt]
    simp only [mm256_loadu_pd, Nat.add_zero]
  simp_rw [havx_step]
  rw [integrate_fold_generic, integrate_fold_generic, integrate_fold_generic,
      integrate_fold_generic, integrate_fold_generic]
  have hi1 : i + 1 + cmax = i + cmax + 1 := by omega
  have hi2 : i + 2 + cmax = i + cmax + 2 := by omega
  have hi3 : i + 3 + cmax = i + cmax + 3 := by omega
  simp only [hi1, hi2, hi3]
  split_ifs
  · have hmod : k % 4 = 0 ∨ k % 4 = 1 ∨ k % 4 = 2 ∨ k % 4 = 3 := by omega
    rcases hmod with h | h | h | h <;> simp only [h] <;> ring
  · ring

end CP2K.Grid.ExtractedProofs
