/-
  CP2K: A general program to perform molecular dynamics simulations
  Copyright 2000-2026 CP2K developers group <https://cp2k.org>

  SPDX-License-Identifier: BSD-3-Clause
-/
import CP2K.Grid.Basic

/-!
# Formal Verification of `grid_prepare_pab.h`

Models all `GRID_FUNC_*` transformations in `src/grid/common/grid_prepare_pab.h` as
explicit lists of `(a', b', coeff)` updates to `cab[b'][a']`, and proves two main
theorems:
1. `preparePab_correct`: Evaluating the prepared `cab` entries against `pgf_a * pgf_b`
   equals the exact analytical differential operator applied to `pgf_a` and `pgf_b`.
2. `preparePab_ldiffs_bounds`: Every `(a', b')` written by `preparePab` lies within the
   shell range `[la_min + la_min_diff, la_max + la_max_diff] × [lb_min + lb_min_diff, lb_max + lb_max_diff]`
   returned by `prepare_get_ldiffs`.
-/

namespace CP2K.Grid

/-- All transformation modes from `enum grid_func` in `src/grid/common/grid_constants.h`. -/
inductive GridFunc where
  | AB
  | DADB
  | ADBmDAB (idir : Fin 3)
  | ARDBmDARB (idir ir : Fin 3)
  | DABpADB (idir : Fin 3)
  | DAB (idir : Fin 3)
  | ADB (idir : Fin 3)
  | CORE (idir : Fin 3)
  | Di (ider : Fin 3)
  | DiDj (ider : Fin 3) -- 0 => (0,1), 1 => (1,2), 2 => (2,0)
  | Di2 (ider : Fin 3)
  deriving DecidableEq, Repr

/-- Second derivative axis for `GRID_FUNC_{DXDY,DYDZ,DZDX}` matching `oneterm_dijdij`. -/
def nextAxis : Fin 3 → Fin 3
  | ⟨0, _⟩ => ⟨1, by decide⟩
  | ⟨1, _⟩ => ⟨2, by decide⟩
  | ⟨2, _⟩ => ⟨0, by decide⟩

theorem nextAxis_ne (i : Fin 3) : i ≠ nextAxis i := by
  fin_cases i <;> decide

/-- A single `cab_add(cab, a', b', value)` term. -/
structure CabTerm where
  a : Orbital
  b : Orbital
  coeff : ℝ

/-- Evaluate a list of `cab_add` terms against a bilinear kernel `K : Orbital → Orbital → ℝ`. -/
def evalTerms (K : Orbital → Orbital → ℝ) (ts : List CabTerm) : ℝ :=
  (ts.map fun t => t.coeff * K t.a t.b).sum

@[simp] theorem evalTerms_nil (K : Orbital → Orbital → ℝ) : evalTerms K [] = 0 := rfl

@[simp] theorem evalTerms_cons (K : Orbital → Orbital → ℝ) (t : CabTerm) (ts : List CabTerm) :
    evalTerms K (t :: ts) = t.coeff * K t.a t.b + evalTerms K ts := rfl

theorem evalTerms_append (K : Orbital → Orbital → ℝ) (ts₁ ts₂ : List CabTerm) :
    evalTerms K (ts₁ ++ ts₂) = evalTerms K ts₁ + evalTerms K ts₂ := by
  simp [evalTerms, List.map_append, List.sum_append]

/-- Helper matching `oneterm_dijdij` in `grid_prepare_pab.h`. -/
def onetermDiDj (idir : Fin 3) (func_a : ℝ) (a b : Orbital) (ζb : ℝ) : List CabTerm :=
  let i1 := idir
  let i2 := nextAxis idir
  [ ⟨a, (b.down i2).down i1, (b.comp i1 : ℝ) * (b.comp i2 : ℝ) * func_a⟩,
    ⟨a, (b.down i2).up i1, -2 * ζb * (b.comp i2 : ℝ) * func_a⟩,
    ⟨a, (b.up i2).down i1, -2 * ζb * (b.comp i1 : ℝ) * func_a⟩,
    ⟨a, (b.up i2).up i1, 4 * ζb ^ 2 * func_a⟩ ]

/-- Helper matching `oneterm_diidii` in `grid_prepare_pab.h`. -/
def onetermDi2 (idir : Fin 3) (func_a : ℝ) (a b : Orbital) (ζb : ℝ) : List CabTerm :=
  [ ⟨a, (b.down idir).down idir, (b.comp idir : ℝ) * ((b.comp idir - 1 : ℕ) : ℝ) * func_a⟩,
    ⟨a, b, -2 * ζb * (2 * (b.comp idir : ℝ) + 1) * func_a⟩,
    ⟨a, (b.up idir).up idir, 4 * ζb ^ 2 * func_a⟩ ]

/-- Exact model of `prepare_pab` in `src/grid/common/grid_prepare_pab.h`. -/
def preparePab (func : GridFunc) (a b : Orbital) (ζa ζb pab_val : ℝ) : List CabTerm :=
  match func with
  | .AB =>
    [ ⟨a, b, pab_val⟩ ]
  | .DADB =>
    (List.finRange 3).flatMap fun i =>
      [ ⟨a.down i, b.down i, 0.5 * (a.comp i : ℝ) * (b.comp i : ℝ) * pab_val⟩,
        ⟨a.down i, b.up i, -(a.comp i : ℝ) * ζb * pab_val⟩,
        ⟨a.up i, b.down i, -ζa * (b.comp i : ℝ) * pab_val⟩,
        ⟨a.up i, b.up i, 2 * ζa * ζb * pab_val⟩ ]
  | .ADBmDAB idir =>
    [ ⟨a, b.down idir, (b.comp idir : ℝ) * pab_val⟩,
      ⟨a, b.up idir, -2 * ζb * pab_val⟩,
      ⟨a.down idir, b, -(a.comp idir : ℝ) * pab_val⟩,
      ⟨a.up idir, b, 2 * ζa * pab_val⟩ ]
  | .ARDBmDARB idir ir =>
    [ ⟨a, (b.up ir).down idir, (b.comp idir : ℝ) * pab_val⟩,
      ⟨a, (b.up ir).up idir, -2 * ζb * pab_val⟩,
      ⟨a.down idir, b.up ir, -(a.comp idir : ℝ) * pab_val⟩,
      ⟨a.up idir, b.up ir, 2 * ζa * pab_val⟩ ]
  | .DABpADB idir =>
    [ ⟨a, b.down idir, (b.comp idir : ℝ) * pab_val⟩,
      ⟨a, b.up idir, -2 * ζb * pab_val⟩,
      ⟨a.down idir, b, (a.comp idir : ℝ) * pab_val⟩,
      ⟨a.up idir, b, -2 * ζa * pab_val⟩ ]
  | .DAB idir =>
    [ ⟨a.down idir, b, -(a.comp idir : ℝ) * pab_val⟩,
      ⟨a.up idir, b, 2 * ζa * pab_val⟩ ]
  | .ADB idir =>
    [ ⟨a, b.down idir, -(b.comp idir : ℝ) * pab_val⟩,
      ⟨a, b.up idir, 2 * ζb * pab_val⟩ ]
  | .CORE idir =>
    [ ⟨a, b.down idir, 0⟩,
      ⟨a, b.up idir, 0⟩,
      ⟨a.down idir, b, 0⟩,
      ⟨a.up idir, b, 2 * ζa * pab_val⟩ ]
  | .Di ider =>
    [ ⟨a.down ider, b.down ider, (a.comp ider : ℝ) * (b.comp ider : ℝ) * pab_val⟩,
      ⟨a.down ider, b.up ider, -2 * (a.comp ider : ℝ) * ζb * pab_val⟩,
      ⟨a.up ider, b.down ider, -2 * ζa * (b.comp ider : ℝ) * pab_val⟩,
      ⟨a.up ider, b.up ider, 4 * ζa * ζb * pab_val⟩ ]
  | .DiDj ider =>
    let i2 := nextAxis ider
    onetermDiDj ider ((a.comp ider : ℝ) * (a.comp i2 : ℝ) * pab_val) ((a.down i2).down ider) b ζb ++
    onetermDiDj ider (-2 * ζa * (a.comp i2 : ℝ) * pab_val) ((a.down i2).up ider) b ζb ++
    onetermDiDj ider (-2 * ζa * (a.comp ider : ℝ) * pab_val) ((a.up i2).down ider) b ζb ++
    onetermDiDj ider (4 * ζa ^ 2 * pab_val) ((a.up i2).up ider) b ζb
  | .Di2 ider =>
    onetermDi2 ider ((a.comp ider : ℝ) * ((a.comp ider - 1 : ℕ) : ℝ) * pab_val)
      ((a.down ider).down ider) b ζb ++
    onetermDi2 ider (-2 * ζa * (2 * (a.comp ider : ℝ) + 1) * pab_val) a b ζb ++
    onetermDi2 ider (4 * ζa ^ 2 * pab_val) ((a.up ider).up ider) b ζb

/-- Analytical differential operator specification for each `GridFunc`. -/
noncomputable def gridFuncSpec (func : GridFunc) (Ra Rb : Fin 3 → ℝ) (ζa ζb : ℝ)
    (a b : Orbital) (r : Fin 3 → ℝ) : ℝ :=
  match func with
  | .AB =>
    pgf Ra ζa a r * pgf Rb ζb b r
  | .DADB =>
    0.5 * ∑ i : Fin 3, partialDeriv i (pgf Ra ζa a) r * partialDeriv i (pgf Rb ζb b) r
  | .ADBmDAB idir =>
    pgf Ra ζa a r * partialDeriv idir (pgf Rb ζb b) r -
      partialDeriv idir (pgf Ra ζa a) r * pgf Rb ζb b r
  | .ARDBmDARB idir ir =>
    (r ir - Rb ir) *
      (pgf Ra ζa a r * partialDeriv idir (pgf Rb ζb b) r -
        partialDeriv idir (pgf Ra ζa a) r * pgf Rb ζb b r)
  | .DABpADB idir =>
    pgf Ra ζa a r * partialDeriv idir (pgf Rb ζb b) r +
      partialDeriv idir (pgf Ra ζa a) r * pgf Rb ζb b r
  | .DAB idir =>
    partialDeriv idir (fun c => pgf c ζa a r) Ra * pgf Rb ζb b r
  | .ADB idir =>
    pgf Ra ζa a r * partialDeriv idir (fun c => pgf c ζb b r) Rb
  | .CORE idir =>
    2 * ζa * (r idir - Ra idir) * pgf Ra ζa a r * pgf Rb ζb b r
  | .Di ider =>
    partialDeriv ider (pgf Ra ζa a) r * partialDeriv ider (pgf Rb ζb b) r
  | .DiDj ider =>
    let i2 := nextAxis ider
    partialDeriv ider (partialDeriv i2 (pgf Ra ζa a)) r *
      partialDeriv ider (partialDeriv i2 (pgf Rb ζb b)) r
  | .Di2 ider =>
    partialDeriv ider (partialDeriv ider (pgf Ra ζa a)) r *
      partialDeriv ider (partialDeriv ider (pgf Rb ζb b)) r

/-- For s-type core orbitals (`a.comp idir = 0`), `GRID_FUNC_CORE` equals the nuclear derivative. -/
theorem gridFuncSpec_core_eq_dab (Ra Rb : Fin 3 → ℝ) (ζa ζb : ℝ) (a b : Orbital)
    (idir : Fin 3) (ha : a.comp idir = 0) (r : Fin 3 → ℝ) :
    gridFuncSpec (.CORE idir) Ra Rb ζa ζb a b r =
      gridFuncSpec (.DAB idir) Ra Rb ζa ζb a b r := by
  simp only [gridFuncSpec, partialDeriv_pgf_center, ha, Nat.cast_zero, neg_zero, zero_mul,
    zero_add]
  rw [show 2 * ζa * (r idir - Ra idir) * pgf Ra ζa a r =
        2 * ζa * ((r idir - Ra idir) * pgf Ra ζa a r) by ring,
      mul_disp_pgf]

private theorem down_up_comm_of_pos (idir ir : Fin 3) (b : Orbital) (h : 0 < b.comp idir) :
    (b.up ir).down idir = (b.down idir).up ir := by
  fin_cases idir <;> fin_cases ir <;>
    simp [Orbital.up, Orbital.down, Orbital.comp] at h ⊢ <;> omega

private theorem evalTerms_onetermDiDj (Ra Rb : Fin 3 → ℝ) (ζa ζb func_a : ℝ)
    (a' b : Orbital) (idir : Fin 3) (r : Fin 3 → ℝ) :
    evalTerms (fun x y => pgf Ra ζa x r * pgf Rb ζb y r)
        (onetermDiDj idir func_a a' b ζb) =
      func_a * pgf Ra ζa a' r *
        partialDeriv idir (partialDeriv (nextAxis idir) (pgf Rb ζb b)) r := by
  rw [partialDeriv2_pgf_diff Rb ζb b (nextAxis_ne idir) r]
  simp only [onetermDiDj, evalTerms_cons, evalTerms_nil, add_zero]
  ring

private theorem evalTerms_onetermDi2 (Ra Rb : Fin 3 → ℝ) (ζa ζb func_a : ℝ)
    (a' b : Orbital) (idir : Fin 3) (r : Fin 3 → ℝ) :
    evalTerms (fun x y => pgf Ra ζa x r * pgf Rb ζb y r)
        (onetermDi2 idir func_a a' b ζb) =
      func_a * pgf Ra ζa a' r *
        partialDeriv idir (partialDeriv idir (pgf Rb ζb b)) r := by
  rw [partialDeriv2_pgf_same Rb ζb b idir r]
  simp only [onetermDi2, evalTerms_cons, evalTerms_nil, add_zero]
  ring

/-- **Main correctness theorem for `grid_prepare_pab.h`**:
    For every `GridFunc`, collocating the `cab` entries produced by `preparePab`
    yields `pab_val` times the exact analytical differential operator applied to `pgf_a` and `pgf_b`. -/
theorem preparePab_correct (func : GridFunc) (Ra Rb : Fin 3 → ℝ) (ζa ζb pab_val : ℝ)
    (a b : Orbital) (r : Fin 3 → ℝ) :
    evalTerms (fun x y => pgf Ra ζa x r * pgf Rb ζb y r)
        (preparePab func a b ζa ζb pab_val) =
      pab_val * gridFuncSpec func Ra Rb ζa ζb a b r := by
  cases func with
  | AB =>
    simp [preparePab, gridFuncSpec, evalTerms]
  | DADB =>
    have hfr : List.finRange 3 = [0, 1, 2] := by decide
    simp only [preparePab, gridFuncSpec, hfr, List.flatMap_cons, List.flatMap_nil, List.append_nil,
      evalTerms_append, evalTerms_cons, evalTerms_nil, add_zero, Fin.sum_univ_three,
      partialDeriv_pgf]
    ring
  | ADBmDAB idir =>
    simp only [preparePab, gridFuncSpec, evalTerms_cons, evalTerms_nil, add_zero, partialDeriv_pgf]
    ring
  | ARDBmDARB idir ir =>
    simp only [preparePab, gridFuncSpec, evalTerms_cons, evalTerms_nil, add_zero, partialDeriv_pgf]
    have h1 : (b.comp idir : ℝ) * pab_val * (pgf Ra ζa a r * pgf Rb ζb ((b.up ir).down idir) r) =
        (b.comp idir : ℝ) * pab_val * (pgf Ra ζa a r * ((r ir - Rb ir) * pgf Rb ζb (b.down idir) r)) := by
      rcases Nat.eq_zero_or_pos (b.comp idir) with h0 | hpos
      · simp [h0]
      · rw [down_up_comm_of_pos idir ir b hpos, mul_disp_pgf]
    have hcomm : (b.up ir).up idir = (b.up idir).up ir := by
      fin_cases idir <;> fin_cases ir <;> simp [Orbital.up]
    rw [h1, hcomm, ← mul_disp_pgf Rb ζb (b.up idir) ir r, ← mul_disp_pgf Rb ζb b ir r]
    ring
  | DABpADB idir =>
    simp only [preparePab, gridFuncSpec, evalTerms_cons, evalTerms_nil, add_zero, partialDeriv_pgf]
    ring
  | DAB idir =>
    simp only [preparePab, gridFuncSpec, evalTerms_cons, evalTerms_nil, add_zero,
      partialDeriv_pgf_center]
    ring
  | ADB idir =>
    simp only [preparePab, gridFuncSpec, evalTerms_cons, evalTerms_nil, add_zero,
      partialDeriv_pgf_center]
    ring
  | CORE idir =>
    simp only [preparePab, gridFuncSpec, evalTerms_cons, evalTerms_nil, add_zero, zero_mul,
      zero_add]
    rw [← mul_disp_pgf Ra ζa a idir r]
    ring
  | Di ider =>
    simp only [preparePab, gridFuncSpec, evalTerms_cons, evalTerms_nil, add_zero, partialDeriv_pgf]
    ring
  | DiDj ider =>
    simp only [preparePab, gridFuncSpec, evalTerms_append]
    rw [evalTerms_onetermDiDj, evalTerms_onetermDiDj, evalTerms_onetermDiDj, evalTerms_onetermDiDj,
        partialDeriv2_pgf_diff Ra ζa a (nextAxis_ne ider) r]
    ring
  | Di2 ider =>
    simp only [preparePab, gridFuncSpec, evalTerms_append]
    rw [evalTerms_onetermDi2, evalTerms_onetermDi2, evalTerms_onetermDi2,
        partialDeriv2_pgf_same Ra ζa a ider r]
    ring

/-! ## Shell Bounds (`prepare_get_ldiffs`) -/

/-- Exact model of `prepare_ldiffs` in `src/grid/common/grid_prepare_pab.h`. -/
structure LDiffs where
  la_max_diff : ℕ
  la_min_drop : ℕ -- `la_min_diff = -la_min_drop`
  lb_max_diff : ℕ
  lb_min_drop : ℕ -- `lb_min_diff = -lb_min_drop`

/-- Exact model of `prepare_get_ldiffs` in `src/grid/common/grid_prepare_pab.h`. -/
def prepareGetLDiffs : GridFunc → LDiffs
  | .AB => ⟨0, 0, 0, 0⟩
  | .DADB | .ADBmDAB _ | .DABpADB _ | .DAB _ | .ADB _ | .CORE _ | .Di _ => ⟨1, 1, 1, 1⟩
  | .ARDBmDARB _ _ => ⟨1, 1, 2, 1⟩
  | .DiDj _ | .Di2 _ => ⟨2, 2, 2, 2⟩

private theorem deg_down_ge_sub_one (i : Fin 3) (a : Orbital) : a.deg - 1 ≤ (a.down i).deg := by
  fin_cases i <;> simp [Orbital.down, Orbital.deg] <;> omega

/-- **Shell-bound safety theorem for `prepare_pab`**:
    Every `(a', b')` touched by `preparePab` stays within the `cab` bounds allocated
    from `prepareGetLDiffs`. -/
theorem preparePab_ldiffs_bounds (func : GridFunc) (la_min la_max lb_min lb_max : ℕ)
    (a b : Orbital) (ha_min : la_min ≤ a.deg) (ha_max : a.deg ≤ la_max)
    (hb_min : lb_min ≤ b.deg) (hb_max : b.deg ≤ lb_max)
    (ζa ζb pab_val : ℝ) :
    let d := prepareGetLDiffs func
    ∀ t ∈ preparePab func a b ζa ζb pab_val,
      la_min - d.la_min_drop ≤ t.a.deg ∧ t.a.deg ≤ la_max + d.la_max_diff ∧
      lb_min - d.lb_min_drop ≤ t.b.deg ∧ t.b.deg ≤ lb_max + d.lb_max_diff := by
  have hdown_le := Orbital.deg_down_le
  have hdown_ge := deg_down_ge_sub_one
  dsimp only
  cases func with
  | AB =>
    intro t ht
    simp only [preparePab, List.mem_singleton] at ht
    subst ht
    simp only [prepareGetLDiffs, Nat.sub_zero, Nat.add_zero]
    exact ⟨ha_min, ha_max, hb_min, hb_max⟩
  | DADB =>
    intro t ht
    simp only [preparePab, List.mem_flatMap, List.mem_finRange, true_and, List.mem_cons,
      List.not_mem_nil, or_false] at ht
    rcases ht with ⟨i, rfl | rfl | rfl | rfl⟩ <;>
      simp only [prepareGetLDiffs, Orbital.deg_up]
    · exact ⟨by have := hdown_ge i a; omega, by have := hdown_le i a; omega,
             by have := hdown_ge i b; omega, by have := hdown_le i b; omega⟩
    · exact ⟨by have := hdown_ge i a; omega, by have := hdown_le i a; omega,
             by omega, by omega⟩
    · exact ⟨by omega, by omega,
             by have := hdown_ge i b; omega, by have := hdown_le i b; omega⟩
    · exact ⟨by omega, by omega, by omega, by omega⟩
  | ADBmDAB idir | DABpADB idir | CORE idir | Di idir =>
    intro t ht
    simp only [preparePab, List.mem_cons, List.not_mem_nil, or_false] at ht
    have ha1 := hdown_le idir a; have ha2 := hdown_ge idir a
    have hb1 := hdown_le idir b; have hb2 := hdown_ge idir b
    rcases ht with rfl | rfl | rfl | rfl <;>
      simp only [prepareGetLDiffs, Orbital.deg_up] <;>
      exact ⟨by omega, by omega, by omega, by omega⟩
  | ARDBmDARB idir ir =>
    intro t ht
    simp only [preparePab, List.mem_cons, List.not_mem_nil, or_false] at ht
    rcases ht with rfl | rfl | rfl | rfl <;>
      simp only [prepareGetLDiffs, Orbital.deg_up]
    · have h1 := hdown_le idir (b.up ir)
      have h2 := hdown_ge idir (b.up ir)
      simp only [Orbital.deg_up] at h1 h2
      exact ⟨by omega, by omega, by omega, by omega⟩
    · exact ⟨by omega, by omega, by omega, by omega⟩
    · have h1 := hdown_le idir a; have h2 := hdown_ge idir a
      exact ⟨by omega, by omega, by omega, by omega⟩
    · exact ⟨by omega, by omega, by omega, by omega⟩
  | DAB idir =>
    intro t ht
    simp only [preparePab, List.mem_cons, List.not_mem_nil, or_false] at ht
    rcases ht with rfl | rfl <;> simp only [prepareGetLDiffs, Orbital.deg_up]
    · have h1 := hdown_le idir a; have h2 := hdown_ge idir a
      exact ⟨by omega, by omega, by omega, by omega⟩
    · exact ⟨by omega, by omega, by omega, by omega⟩
  | ADB idir =>
    intro t ht
    simp only [preparePab, List.mem_cons, List.not_mem_nil, or_false] at ht
    rcases ht with rfl | rfl <;> simp only [prepareGetLDiffs, Orbital.deg_up]
    · have h1 := hdown_le idir b; have h2 := hdown_ge idir b
      exact ⟨by omega, by omega, by omega, by omega⟩
    · exact ⟨by omega, by omega, by omega, by omega⟩
  | DiDj ider =>
    intro t ht
    simp only [preparePab, onetermDiDj, List.mem_append, List.mem_cons, List.not_mem_nil,
      or_false] at ht
    have ha_dd_le := hdown_le ider (a.down (nextAxis ider))
    have ha_dd_ge := hdown_ge ider (a.down (nextAxis ider))
    have ha_d1_le := hdown_le (nextAxis ider) a
    have ha_d1_ge := hdown_ge (nextAxis ider) a
    have ha_du_le := hdown_le ider (a.up (nextAxis ider))
    have ha_du_ge := hdown_ge ider (a.up (nextAxis ider))
    have hb_dd_le := hdown_le ider (b.down (nextAxis ider))
    have hb_dd_ge := hdown_ge ider (b.down (nextAxis ider))
    have hb_d1_le := hdown_le (nextAxis ider) b
    have hb_d1_ge := hdown_ge (nextAxis ider) b
    have hb_du_le := hdown_le ider (b.up (nextAxis ider))
    have hb_du_ge := hdown_ge ider (b.up (nextAxis ider))
    simp only [Orbital.deg_up] at ha_du_le ha_du_ge hb_du_le hb_du_ge
    rcases ht with (((rfl | rfl | rfl | rfl) | (rfl | rfl | rfl | rfl)) |
      (rfl | rfl | rfl | rfl)) | (rfl | rfl | rfl | rfl) <;>
      simp only [prepareGetLDiffs, Orbital.deg_up] <;>
      exact ⟨by omega, by omega, by omega, by omega⟩
  | Di2 ider =>
    intro t ht
    simp only [preparePab, onetermDi2, List.mem_append, List.mem_cons, List.not_mem_nil,
      or_false] at ht
    have ha_dd_le := hdown_le ider (a.down ider)
    have ha_dd_ge := hdown_ge ider (a.down ider)
    have ha_d1_le := hdown_le ider a
    have ha_d1_ge := hdown_ge ider a
    have hb_dd_le := hdown_le ider (b.down ider)
    have hb_dd_ge := hdown_ge ider (b.down ider)
    have hb_d1_le := hdown_le ider b
    have hb_d1_ge := hdown_ge ider b
    rcases ht with ((rfl | rfl | rfl) | (rfl | rfl | rfl)) | (rfl | rfl | rfl) <;>
      simp only [prepareGetLDiffs, Orbital.deg_up] <;>
      exact ⟨by omega, by omega, by omega, by omega⟩

end CP2K.Grid
