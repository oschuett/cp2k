/-
  CP2K: A general program to perform molecular dynamics simulations
  Copyright 2000-2026 CP2K developers group <https://cp2k.org>

  SPDX-License-Identifier: BSD-3-Clause
-/
import CP2K.Grid.Basic
import CP2K.Grid.PreparePab

/-!
# Formal Verification of `grid_process_vab.h`

Models `get_hab`, `get_force_a`, `get_force_b`, `get_virial_a`, `get_virial_b`, and
`process_get_ldiffs` from `src/grid/common/grid_process_vab.h`, and proves:
1. Exact analytical correctness for `hab`, nuclear forces, and virials (both `compute_tau = false`
   and `compute_tau = true`).
2. Strict shell-bound safety: every `(a', b')` read via `cab_get` lies within
   `[0, la_max + la_max_diff] × [0, lb_max + lb_max_diff]` allocated from `process_get_ldiffs`
   (including proving the `b.l[j] == 0` guard in `get_virial_b_normal` preserves both
   exactness and bounds).
-/

namespace CP2K.Grid

/-- Helper applying the kinetic-energy (`compute_tau`) bilinear operator to a base rule `f`. -/
def tauCombine (f : Orbital → Orbital → List CabTerm) (a b : Orbital) (ζa ζb : ℝ) :
    List CabTerm :=
  (List.finRange 3).flatMap fun k =>
    (f (a.down k) (b.down k)).map (fun t => ⟨t.a, t.b, 0.5 * (a.comp k : ℝ) * (b.comp k : ℝ) * t.coeff⟩) ++
    (f (a.up k) (b.down k)).map (fun t => ⟨t.a, t.b, -ζa * (b.comp k : ℝ) * t.coeff⟩) ++
    (f (a.down k) (b.up k)).map (fun t => ⟨t.a, t.b, -(a.comp k : ℝ) * ζb * t.coeff⟩) ++
    (f (a.up k) (b.up k)).map (fun t => ⟨t.a, t.b, 2 * ζa * ζb * t.coeff⟩)

private theorem evalTerms_scale (K : Orbital → Orbital → ℝ) (c : ℝ) (ts : List CabTerm) :
    evalTerms K (ts.map fun t => ⟨t.a, t.b, c * t.coeff⟩) = c * evalTerms K ts := by
  induction ts with
  | nil => simp
  | cons t ts ih =>
    simp only [List.map_cons, evalTerms_cons, ih]
    ring

/-- Terms read by `get_hab` in `grid_process_vab.h`. -/
def getHabTerms (a b : Orbital) (ζa ζb : ℝ) (compute_tau : Bool) : List CabTerm :=
  if !compute_tau then
    [ ⟨a, b, 1⟩ ]
  else
    tauCombine (fun a' b' => [ ⟨a', b', 1⟩ ]) a b ζa ζb

/-- Terms read by `get_force_a_normal` in `grid_process_vab.h`. -/
def getForceANormalTerms (a b : Orbital) (i : Fin 3) (ζa : ℝ) : List CabTerm :=
  [ ⟨a.up i, b, 2 * ζa⟩,
    ⟨a.down i, b, -(a.comp i : ℝ)⟩ ]

/-- Terms read by `get_force_a` in `grid_process_vab.h`. -/
def getForceATerms (a b : Orbital) (i : Fin 3) (ζa ζb : ℝ) (compute_tau : Bool) : List CabTerm :=
  if !compute_tau then
    getForceANormalTerms a b i ζa
  else
    tauCombine (fun a' b' => getForceANormalTerms a' b' i ζa) a b ζa ζb

/-- Terms read by `get_force_b_normal` in `grid_process_vab.h` (`rab = Rb - Ra`). -/
def getForceBNormalTerms (a b : Orbital) (i : Fin 3) (ζb : ℝ) (rab : Fin 3 → ℝ) : List CabTerm :=
  [ ⟨a.up i, b, 2 * ζb⟩,
    ⟨a, b, -2 * ζb * rab i⟩,
    ⟨a, b.down i, -(b.comp i : ℝ)⟩ ]

/-- Terms read by `get_force_b` in `grid_process_vab.h`. -/
def getForceBTerms (a b : Orbital) (i : Fin 3) (ζa ζb : ℝ) (rab : Fin 3 → ℝ)
    (compute_tau : Bool) : List CabTerm :=
  if !compute_tau then
    getForceBNormalTerms a b i ζb rab
  else
    tauCombine (fun a' b' => getForceBNormalTerms a' b' i ζb rab) a b ζa ζb

/-- Terms read by `get_virial_a_normal` in `grid_process_vab.h`. -/
def getVirialANormalTerms (a b : Orbital) (i j : Fin 3) (ζa : ℝ) : List CabTerm :=
  [ ⟨(a.up j).up i, b, 2 * ζa⟩,
    ⟨(a.down j).up i, b, -(a.comp j : ℝ)⟩ ]

/-- Terms read by `get_virial_a` in `grid_process_vab.h`. -/
def getVirialATerms (a b : Orbital) (i j : Fin 3) (ζa ζb : ℝ) (compute_tau : Bool) :
    List CabTerm :=
  if !compute_tau then
    getVirialANormalTerms a b i j ζa
  else
    tauCombine (fun a' b' => getVirialANormalTerms a' b' i j ζa) a b ζa ζb

/-- Terms read by `get_virial_b_normal` in `grid_process_vab.h`.
    Notice the `b.comp j = 0` guard: omitting it would access `(b.down j).up i` of degree
    `b.deg + 1`, exceeding `lb_max_diff = 0`! -/
def getVirialBNormalTerms (a b : Orbital) (i j : Fin 3) (ζb : ℝ) (rab : Fin 3 → ℝ) :
    List CabTerm :=
  [ ⟨(a.up j).up i, b, 2 * ζb⟩,
    ⟨a.up i, b, -2 * ζb * rab j⟩,
    ⟨a.up j, b, -2 * ζb * rab i⟩,
    ⟨a, b, 2 * ζb * rab j * rab i⟩ ] ++
  if b.comp j = 0 then [] else [ ⟨a, (b.down j).up i, -(b.comp j : ℝ)⟩ ]

/-- Terms read by `get_virial_b` in `grid_process_vab.h`. -/
def getVirialBTerms (a b : Orbital) (i j : Fin 3) (ζa ζb : ℝ) (rab : Fin 3 → ℝ)
    (compute_tau : Bool) : List CabTerm :=
  if !compute_tau then
    getVirialBNormalTerms a b i j ζb rab
  else
    tauCombine (fun a' b' => getVirialBNormalTerms a' b' i j ζb rab) a b ζa ζb

/-! ## Exact Analytical Correctness Theorems -/

/-- Helper: `tauCombine` lifts any bilinear rule `f` to `0.5 * ∑_k F(∂_k pgf_a, ∂_k pgf_b)`
    when `evalTerms` evaluates `f` against `pgf_a * pgf_b`. -/
private theorem evalTerms_tauCombine (Ra Rb : Fin 3 → ℝ) (ζa ζb : ℝ) (a b : Orbital)
    (r : Fin 3 → ℝ) (f : Orbital → Orbital → List CabTerm)
    (Φa Φb : Orbital → ℝ)
    (hf : ∀ a' b', evalTerms (fun x y => pgf Ra ζa x r * pgf Rb ζb y r) (f a' b') =
      Φa a' * Φb b') :
    evalTerms (fun x y => pgf Ra ζa x r * pgf Rb ζb y r) (tauCombine f a b ζa ζb) =
      0.5 * ∑ k : Fin 3,
        ((a.comp k : ℝ) * Φa (a.down k) - 2 * ζa * Φa (a.up k)) *
        ((b.comp k : ℝ) * Φb (b.down k) - 2 * ζb * Φb (b.up k)) := by
  have hfr : List.finRange 3 = [0, 1, 2] := by decide
  simp only [tauCombine, hfr, List.flatMap_cons, List.flatMap_nil, List.append_nil,
    evalTerms_append, evalTerms_scale, hf, Fin.sum_univ_three]
  ring

/-- `get_hab` matches `pgf_a * pgf_b` (normal) or `0.5 * ∇pgf_a · ∇pgf_b` (`compute_tau`). -/
theorem getHab_correct (Ra Rb : Fin 3 → ℝ) (ζa ζb : ℝ) (a b : Orbital)
    (compute_tau : Bool) (r : Fin 3 → ℝ) :
    evalTerms (fun x y => pgf Ra ζa x r * pgf Rb ζb y r) (getHabTerms a b ζa ζb compute_tau) =
      if !compute_tau then
        pgf Ra ζa a r * pgf Rb ζb b r
      else
        0.5 * ∑ k : Fin 3, partialDeriv k (pgf Ra ζa a) r * partialDeriv k (pgf Rb ζb b) r := by
  cases compute_tau with
  | false =>
    simp [getHabTerms, evalTerms]
  | true =>
    simp only [getHabTerms, Bool.not_true, Bool.false_eq_true, ↓reduceIte]
    rw [evalTerms_tauCombine Ra Rb ζa ζb a b r _ (fun a' => pgf Ra ζa a' r)
        (fun b' => pgf Rb ζb b' r) (fun a' b' => by simp [evalTerms])]
    simp only [partialDeriv_pgf]

theorem getForceANormal_correct (Ra Rb : Fin 3 → ℝ) (ζa ζb : ℝ) (a b : Orbital)
    (i : Fin 3) (r : Fin 3 → ℝ) :
    evalTerms (fun x y => pgf Ra ζa x r * pgf Rb ζb y r) (getForceANormalTerms a b i ζa) =
      partialDeriv i (fun c => pgf c ζa a r) Ra * pgf Rb ζb b r := by
  simp only [getForceANormalTerms, evalTerms_cons, evalTerms_nil, add_zero, partialDeriv_pgf_center]
  ring

theorem getForceBNormal_correct (Ra Rb : Fin 3 → ℝ) (ζa ζb : ℝ) (a b : Orbital)
    (i : Fin 3) (r : Fin 3 → ℝ) :
    evalTerms (fun x y => pgf Ra ζa x r * pgf Rb ζb y r)
        (getForceBNormalTerms a b i ζb (fun d => Rb d - Ra d)) =
      pgf Ra ζa a r * partialDeriv i (fun c => pgf c ζb b r) Rb := by
  simp only [getForceBNormalTerms, evalTerms_cons, evalTerms_nil, add_zero, partialDeriv_pgf_center]
  rw [← mul_disp_pgf Rb ζb b i r, ← mul_disp_pgf Ra ζa a i r]
  ring

/-- Center derivative of `∂_k pgf(c, ζ, a, r)` with respect to `c_i`. -/
theorem partialDeriv_center_spatial (ζ : ℝ) (a : Orbital) (i k : Fin 3) (r R : Fin 3 → ℝ) :
    partialDeriv i (fun c => partialDeriv k (pgf c ζ a) r) R =
      (a.comp k : ℝ) * partialDeriv i (fun c => pgf c ζ (a.down k) r) R -
        2 * ζ * partialDeriv i (fun c => pgf c ζ (a.up k) r) R := by
  have hf : (fun c => partialDeriv k (pgf c ζ a) r) =
      fun c => (a.comp k : ℝ) * pgf c ζ (a.down k) r - 2 * ζ * pgf c ζ (a.up k) r := by
    ext c; exact partialDeriv_pgf c ζ a k r
  rw [hf]
  unfold partialDeriv
  dsimp only
  have hdiff : ∀ b : Orbital,
      DifferentiableAt ℝ (fun t => pgf (Function.update R i t) ζ b r) (R i) := by
    intro b
    fin_cases i <;> dsimp
    · have h0 : (fun t => pgf (Function.update R 0 t) ζ b r) =
          fun t => pgf1D t ζ b.lx (r 0) * (pgf1D (R 1) ζ b.ly (r 1) * pgf1D (R 2) ζ b.lz (r 2)) := by
        ext t; simp [pgf, mul_assoc]
      rw [h0]
      exact ((hasDerivAt_pgf1D_center ζ b.lx (r 0) (R 0)).mul_const _).differentiableAt
    · have h1 : (fun t => pgf (Function.update R 1 t) ζ b r) =
          fun t => pgf1D t ζ b.ly (r 1) * (pgf1D (R 0) ζ b.lx (r 0) * pgf1D (R 2) ζ b.lz (r 2)) := by
        ext t; simp [pgf]; ring
      rw [h1]
      exact ((hasDerivAt_pgf1D_center ζ b.ly (r 1) (R 1)).mul_const _).differentiableAt
    · have h2 : (fun t => pgf (Function.update R 2 t) ζ b r) =
          fun t => pgf1D t ζ b.lz (r 2) * (pgf1D (R 0) ζ b.lx (r 0) * pgf1D (R 1) ζ b.ly (r 1)) := by
        ext t; simp [pgf]; ring
      rw [h2]
      exact ((hasDerivAt_pgf1D_center ζ b.lz (r 2) (R 2)).mul_const _).differentiableAt
  rw [deriv_fun_sub ((hdiff (a.down k)).const_mul _) ((hdiff (a.up k)).const_mul _),
      deriv_const_mul _ (hdiff (a.down k)), deriv_const_mul _ (hdiff (a.up k))]

/-- **Force on atom A correctness** (both `compute_tau = false` and `compute_tau = true`). -/
theorem getForceA_correct (Ra Rb : Fin 3 → ℝ) (ζa ζb : ℝ) (a b : Orbital)
    (i : Fin 3) (compute_tau : Bool) (r : Fin 3 → ℝ) :
    evalTerms (fun x y => pgf Ra ζa x r * pgf Rb ζb y r) (getForceATerms a b i ζa ζb compute_tau) =
      if !compute_tau then
        partialDeriv i (fun c => pgf c ζa a r) Ra * pgf Rb ζb b r
      else
        0.5 * ∑ k : Fin 3,
          partialDeriv i (fun c => partialDeriv k (pgf c ζa a) r) Ra *
            partialDeriv k (pgf Rb ζb b) r := by
  cases compute_tau with
  | false =>
    simp only [getForceATerms, Bool.not_false, ↓reduceIte]
    exact getForceANormal_correct Ra Rb ζa ζb a b i r
  | true =>
    simp only [getForceATerms, Bool.not_true, Bool.false_eq_true, ↓reduceIte]
    rw [evalTerms_tauCombine Ra Rb ζa ζb a b r _
        (fun a' => partialDeriv i (fun c => pgf c ζa a' r) Ra)
        (fun b' => pgf Rb ζb b' r)
        (fun a' b' => getForceANormal_correct Ra Rb ζa ζb a' b' i r)]
    simp_rw [partialDeriv_center_spatial]
    simp only [partialDeriv_pgf]

/-- **Force on atom B correctness** (both `compute_tau = false` and `compute_tau = true`). -/
theorem getForceB_correct (Ra Rb : Fin 3 → ℝ) (ζa ζb : ℝ) (a b : Orbital)
    (i : Fin 3) (compute_tau : Bool) (r : Fin 3 → ℝ) :
    evalTerms (fun x y => pgf Ra ζa x r * pgf Rb ζb y r)
        (getForceBTerms a b i ζa ζb (fun d => Rb d - Ra d) compute_tau) =
      if !compute_tau then
        pgf Ra ζa a r * partialDeriv i (fun c => pgf c ζb b r) Rb
      else
        0.5 * ∑ k : Fin 3,
          partialDeriv k (pgf Ra ζa a) r *
            partialDeriv i (fun c => partialDeriv k (pgf c ζb b) r) Rb := by
  cases compute_tau with
  | false =>
    simp only [getForceBTerms, Bool.not_false, ↓reduceIte]
    exact getForceBNormal_correct Ra Rb ζa ζb a b i r
  | true =>
    simp only [getForceBTerms, Bool.not_true, Bool.false_eq_true, ↓reduceIte]
    rw [evalTerms_tauCombine Ra Rb ζa ζb a b r _
        (fun a' => pgf Ra ζa a' r)
        (fun b' => partialDeriv i (fun c => pgf c ζb b' r) Rb)
        (fun a' b' => getForceBNormal_correct Ra Rb ζa ζb a' b' i r)]
    simp_rw [partialDeriv_center_spatial]
    simp only [partialDeriv_pgf]

theorem getVirialANormal_correct (Ra Rb : Fin 3 → ℝ) (ζa ζb : ℝ) (a b : Orbital)
    (i j : Fin 3) (r : Fin 3 → ℝ) :
    evalTerms (fun x y => pgf Ra ζa x r * pgf Rb ζb y r) (getVirialANormalTerms a b i j ζa) =
      (r i - Ra i) * partialDeriv j (fun c => pgf c ζa a r) Ra * pgf Rb ζb b r := by
  simp only [getVirialANormalTerms, evalTerms_cons, evalTerms_nil, add_zero,
    partialDeriv_pgf_center]
  rw [← mul_disp_pgf Ra ζa (a.up j) i r, ← mul_disp_pgf Ra ζa (a.down j) i r]
  ring

theorem getVirialBNormal_correct (Ra Rb : Fin 3 → ℝ) (ζa ζb : ℝ) (a b : Orbital)
    (i j : Fin 3) (r : Fin 3 → ℝ) :
    evalTerms (fun x y => pgf Ra ζa x r * pgf Rb ζb y r)
        (getVirialBNormalTerms a b i j ζb (fun d => Rb d - Ra d)) =
      (r i - Rb i) * pgf Ra ζa a r * partialDeriv j (fun c => pgf c ζb b r) Rb := by
  simp only [getVirialBNormalTerms, evalTerms_append, evalTerms_cons, evalTerms_nil, add_zero,
    partialDeriv_pgf_center]
  rw [← mul_disp_pgf Ra ζa (a.up j) i r, ← mul_disp_pgf Ra ζa a j r, ← mul_disp_pgf Ra ζa a i r,
      ← mul_disp_pgf Rb ζb b j r]
  split_ifs with h0
  · simp only [evalTerms_nil, h0, Nat.cast_zero, neg_zero, zero_mul, zero_add, add_zero]
    ring
  · simp only [evalTerms_cons, evalTerms_nil, add_zero]
    rw [← mul_disp_pgf Rb ζb (b.down j) i r]
    ring

/-- **Virial on atom A correctness** (both `compute_tau = false` and `compute_tau = true`). -/
theorem getVirialA_correct (Ra Rb : Fin 3 → ℝ) (ζa ζb : ℝ) (a b : Orbital)
    (i j : Fin 3) (compute_tau : Bool) (r : Fin 3 → ℝ) :
    evalTerms (fun x y => pgf Ra ζa x r * pgf Rb ζb y r)
        (getVirialATerms a b i j ζa ζb compute_tau) =
      if !compute_tau then
        (r i - Ra i) * partialDeriv j (fun c => pgf c ζa a r) Ra * pgf Rb ζb b r
      else
        0.5 * ∑ k : Fin 3,
          (r i - Ra i) * partialDeriv j (fun c => partialDeriv k (pgf c ζa a) r) Ra *
            partialDeriv k (pgf Rb ζb b) r := by
  cases compute_tau with
  | false =>
    simp only [getVirialATerms, Bool.not_false, ↓reduceIte]
    exact getVirialANormal_correct Ra Rb ζa ζb a b i j r
  | true =>
    simp only [getVirialATerms, Bool.not_true, Bool.false_eq_true, ↓reduceIte]
    rw [evalTerms_tauCombine Ra Rb ζa ζb a b r _
        (fun a' => (r i - Ra i) * partialDeriv j (fun c => pgf c ζa a' r) Ra)
        (fun b' => pgf Rb ζb b' r)
        (fun a' b' => getVirialANormal_correct Ra Rb ζa ζb a' b' i j r)]
    simp_rw [partialDeriv_center_spatial]
    simp only [partialDeriv_pgf]
    congr 1
    apply Finset.sum_congr rfl
    intro k _
    ring

/-- **Virial on atom B correctness** (both `compute_tau = false` and `compute_tau = true`). -/
theorem getVirialB_correct (Ra Rb : Fin 3 → ℝ) (ζa ζb : ℝ) (a b : Orbital)
    (i j : Fin 3) (compute_tau : Bool) (r : Fin 3 → ℝ) :
    evalTerms (fun x y => pgf Ra ζa x r * pgf Rb ζb y r)
        (getVirialBTerms a b i j ζa ζb (fun d => Rb d - Ra d) compute_tau) =
      if !compute_tau then
        (r i - Rb i) * pgf Ra ζa a r * partialDeriv j (fun c => pgf c ζb b r) Rb
      else
        0.5 * ∑ k : Fin 3,
          (r i - Rb i) * partialDeriv k (pgf Ra ζa a) r *
            partialDeriv j (fun c => partialDeriv k (pgf c ζb b) r) Rb := by
  cases compute_tau with
  | false =>
    simp only [getVirialBTerms, Bool.not_false, ↓reduceIte]
    exact getVirialBNormal_correct Ra Rb ζa ζb a b i j r
  | true =>
    simp only [getVirialBTerms, Bool.not_true, Bool.false_eq_true, ↓reduceIte]
    rw [evalTerms_tauCombine Ra Rb ζa ζb a b r _
        (fun a' => pgf Ra ζa a' r)
        (fun b' => (r i - Rb i) * partialDeriv j (fun c => pgf c ζb b' r) Rb)
        (fun a' b' => by
          rw [getVirialBNormal_correct Ra Rb ζa ζb a' b' i j r]; ring)]
    simp_rw [partialDeriv_center_spatial]
    simp only [partialDeriv_pgf]
    congr 1
    apply Finset.sum_congr rfl
    intro k _
    ring

/-! ## Shell Bounds (`process_get_ldiffs`) -/

/-- Exact model of `process_get_ldiffs` in `src/grid/common/grid_process_vab.h`. -/
def processGetLDiffs (calculate_forces calculate_virial compute_tau : Bool) : LDiffs :=
  let la_max := (if calculate_forces || calculate_virial then 1 else 0) +
                (if calculate_virial then 1 else 0) +
                (if compute_tau then 1 else 0)
  let lb_max := if compute_tau then 1 else 0
  let la_min := (if calculate_forces || calculate_virial then 1 else 0) +
                (if compute_tau then 1 else 0)
  let lb_min := (if calculate_forces || calculate_virial then 1 else 0) +
                (if compute_tau then 1 else 0)
  ⟨la_max, la_min, lb_max, lb_min⟩

private theorem tauCombine_bounds (f : Orbital → Orbital → List CabTerm)
    (da db : ℕ) (a b : Orbital) (ζa ζb : ℝ)
    (hf : ∀ a' b' t, t ∈ f a' b' → t.a.deg ≤ a'.deg + da ∧ t.b.deg ≤ b'.deg + db) :
    ∀ t ∈ tauCombine f a b ζa ζb, t.a.deg ≤ a.deg + da + 1 ∧ t.b.deg ≤ b.deg + db + 1 := by
  intro t ht
  simp only [tauCombine, List.mem_flatMap, List.mem_finRange, true_and, List.mem_append,
    List.mem_map] at ht
  rcases ht with ⟨k, (((⟨s, hs, rfl⟩ | ⟨s, hs, rfl⟩) | ⟨s, hs, rfl⟩) | ⟨s, hs, rfl⟩)⟩ <;> dsimp only
  · have ⟨h1, h2⟩ := hf _ _ _ hs
    have hda := Orbital.deg_down_le k a
    have hdb := Orbital.deg_down_le k b
    exact ⟨by omega, by omega⟩
  · have ⟨h1, h2⟩ := hf _ _ _ hs
    have hdb := Orbital.deg_down_le k b
    simp only [Orbital.deg_up] at h1
    exact ⟨by omega, by omega⟩
  · have ⟨h1, h2⟩ := hf _ _ _ hs
    have hda := Orbital.deg_down_le k a
    simp only [Orbital.deg_up] at h2
    exact ⟨by omega, by omega⟩
  · have ⟨h1, h2⟩ := hf _ _ _ hs
    simp only [Orbital.deg_up] at h1 h2
    exact ⟨by omega, by omega⟩

/-- **Shell-bound safety for `get_hab`**. -/
theorem getHab_bounds (a b : Orbital) (la_max lb_max : ℕ)
    (ha : a.deg ≤ la_max) (hb : b.deg ≤ lb_max)
    (ζa ζb : ℝ) (calc_forces calc_virial compute_tau : Bool) :
    let d := processGetLDiffs calc_forces calc_virial compute_tau
    ∀ t ∈ getHabTerms a b ζa ζb compute_tau,
      t.a.deg ≤ la_max + d.la_max_diff ∧ t.b.deg ≤ lb_max + d.lb_max_diff := by
  dsimp only
  cases compute_tau with
  | false =>
    intro t ht
    simp only [getHabTerms, Bool.not_false, ↓reduceIte, List.mem_singleton] at ht
    subst ht
    simp only [processGetLDiffs]
    split_ifs <;> omega
  | true =>
    intro t ht
    simp only [getHabTerms, Bool.not_true, Bool.false_eq_true, ↓reduceIte] at ht
    have ⟨h1, h2⟩ := tauCombine_bounds _ 0 0 a b ζa ζb (by
      intro a' b' s hs; simp at hs; subst hs; dsimp only; omega) t ht
    simp only [processGetLDiffs]
    split_ifs <;> omega

/-- **Shell-bound safety for `get_force_a` and `get_force_b`**. -/
theorem getForce_bounds (a b : Orbital) (la_max lb_max : ℕ)
    (ha : a.deg ≤ la_max) (hb : b.deg ≤ lb_max)
    (i : Fin 3) (ζa ζb : ℝ) (rab : Fin 3 → ℝ) (calc_virial compute_tau : Bool) :
    let d := processGetLDiffs true calc_virial compute_tau
    (∀ t ∈ getForceATerms a b i ζa ζb compute_tau,
      t.a.deg ≤ la_max + d.la_max_diff ∧ t.b.deg ≤ lb_max + d.lb_max_diff) ∧
    (∀ t ∈ getForceBTerms a b i ζa ζb rab compute_tau,
      t.a.deg ≤ la_max + d.la_max_diff ∧ t.b.deg ≤ lb_max + d.lb_max_diff) := by
  dsimp only
  have hfa : ∀ a' b' t, t ∈ getForceANormalTerms a' b' i ζa →
      t.a.deg ≤ a'.deg + 1 ∧ t.b.deg ≤ b'.deg + 0 := by
    intro a' b' t ht
    simp only [getForceANormalTerms, List.mem_cons, List.not_mem_nil, or_false] at ht
    rcases ht with rfl | rfl <;> dsimp only
    · simp [Orbital.deg_up]
    · have := Orbital.deg_down_le i a'; omega
  have hfb : ∀ a' b' t, t ∈ getForceBNormalTerms a' b' i ζb rab →
      t.a.deg ≤ a'.deg + 1 ∧ t.b.deg ≤ b'.deg + 0 := by
    intro a' b' t ht
    simp only [getForceBNormalTerms, List.mem_cons, List.not_mem_nil, or_false] at ht
    rcases ht with rfl | rfl | rfl <;> dsimp only
    · simp [Orbital.deg_up]
    · omega
    · have := Orbital.deg_down_le i b'; omega
  cases compute_tau with
  | false =>
    constructor <;> intro t ht <;> simp only [getForceATerms, getForceBTerms, Bool.not_false, ↓reduceIte] at ht
    · have ⟨h1, h2⟩ := hfa a b t ht
      cases calc_virial <;> simp only [processGetLDiffs, Bool.true_or, ↓reduceIte, Bool.false_eq_true] <;> omega
    · have ⟨h1, h2⟩ := hfb a b t ht
      cases calc_virial <;> simp only [processGetLDiffs, Bool.true_or, ↓reduceIte, Bool.false_eq_true] <;> omega
  | true =>
    constructor <;> intro t ht <;>
      simp only [getForceATerms, getForceBTerms, Bool.not_true, Bool.false_eq_true, ↓reduceIte] at ht
    · have ⟨h1, h2⟩ := tauCombine_bounds _ 1 0 a b ζa ζb hfa t ht
      cases calc_virial <;> simp only [processGetLDiffs, Bool.true_or, ↓reduceIte, Bool.false_eq_true] <;> omega
    · have ⟨h1, h2⟩ := tauCombine_bounds _ 1 0 a b ζa ζb hfb t ht
      cases calc_virial <;> simp only [processGetLDiffs, Bool.true_or, ↓reduceIte, Bool.false_eq_true] <;> omega

/-- **Shell-bound safety for `get_virial_a` and `get_virial_b`**.
    Note: this proof critically relies on the `b.comp j = 0` guard in `getVirialBNormalTerms`
    so that `((b.down j).up i).deg = b.deg` (never `b.deg + 1`). -/
theorem getVirial_bounds (a b : Orbital) (la_max lb_max : ℕ)
    (ha : a.deg ≤ la_max) (hb : b.deg ≤ lb_max)
    (i j : Fin 3) (ζa ζb : ℝ) (rab : Fin 3 → ℝ) (compute_tau : Bool) :
    let d := processGetLDiffs true true compute_tau
    (∀ t ∈ getVirialATerms a b i j ζa ζb compute_tau,
      t.a.deg ≤ la_max + d.la_max_diff ∧ t.b.deg ≤ lb_max + d.lb_max_diff) ∧
    (∀ t ∈ getVirialBTerms a b i j ζa ζb rab compute_tau,
      t.a.deg ≤ la_max + d.la_max_diff ∧ t.b.deg ≤ lb_max + d.lb_max_diff) := by
  dsimp only
  have hva : ∀ a' b' t, t ∈ getVirialANormalTerms a' b' i j ζa →
      t.a.deg ≤ a'.deg + 2 ∧ t.b.deg ≤ b'.deg + 0 := by
    intro a' b' t ht
    simp only [getVirialANormalTerms, List.mem_cons, List.not_mem_nil, or_false] at ht
    rcases ht with rfl | rfl <;> dsimp only
    · simp [Orbital.deg_up]
    · have := Orbital.deg_down_le j a'; simp only [Orbital.deg_up]; omega
  have hvb : ∀ a' b' t, t ∈ getVirialBNormalTerms a' b' i j ζb rab →
      t.a.deg ≤ a'.deg + 2 ∧ t.b.deg ≤ b'.deg + 0 := by
    intro a' b' t ht
    simp only [getVirialBNormalTerms, List.mem_append, List.mem_cons, List.not_mem_nil,
      or_false] at ht
    rcases ht with (rfl | rfl | rfl | rfl) | ht2
    · simp [Orbital.deg_up]
    · simp [Orbital.deg_up]
    · simp [Orbital.deg_up]
    · dsimp only; omega
    · split_ifs at ht2 with h0
      · simp at ht2
      · simp only [List.mem_singleton] at ht2
        subst ht2
        dsimp only
        have hpos : 0 < b'.comp j := Nat.pos_of_ne_zero h0
        have hd := Orbital.deg_down_eq j b' hpos
        have hge : 1 ≤ b'.deg := by
          fin_cases j <;> simp [Orbital.comp, Orbital.deg] at hpos ⊢ <;> omega
        simp only [Orbital.deg_up]
        omega
  cases compute_tau with
  | false =>
    constructor <;> intro t ht <;> simp only [getVirialATerms, getVirialBTerms, Bool.not_false, ↓reduceIte] at ht
    · have ⟨h1, h2⟩ := hva a b t ht
      simp only [processGetLDiffs, Bool.true_or, ↓reduceIte, Bool.false_eq_true]; omega
    · have ⟨h1, h2⟩ := hvb a b t ht
      simp only [processGetLDiffs, Bool.true_or, ↓reduceIte, Bool.false_eq_true]; omega
  | true =>
    constructor <;> intro t ht <;>
      simp only [getVirialATerms, getVirialBTerms, Bool.not_true, Bool.false_eq_true, ↓reduceIte] at ht
    · have ⟨h1, h2⟩ := tauCombine_bounds _ 2 0 a b ζa ζb hva t ht
      simp only [processGetLDiffs, Bool.true_or, ↓reduceIte]; omega
    · have ⟨h1, h2⟩ := tauCombine_bounds _ 2 0 a b ζa ζb hvb t ht
      simp only [processGetLDiffs, Bool.true_or, ↓reduceIte]; omega

end CP2K.Grid
