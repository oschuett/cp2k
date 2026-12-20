/-
  CP2K: A general program to perform molecular dynamics simulations
  Copyright 2000-2026 CP2K developers group <https://cp2k.org>

  SPDX-License-Identifier: BSD-3-Clause
-/
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Data.Nat.Choose.Basic
import Mathlib.Data.Int.ModEq
import Mathlib.Tactic

/-!
# Basic Grid Primitives and Primitive Cartesian Gaussians

Formalizes the core indexing primitives from `src/grid/common/grid_common.h`
(`ncoset`, `coset`, `orbital`, `up`, `down`, `modulo`) and proves the
analytical derivative identities for primitive Cartesian Gaussians (PGFs).
-/

namespace CP2K.Grid

/-- Cartesian orbital angular momentum `(lx, ly, lz)`, matching `orbital` in `grid_common.h`. -/
@[ext]
structure Orbital where
  lx : ℕ
  ly : ℕ
  lz : ℕ
  deriving DecidableEq, Repr

namespace Orbital

/-- Total angular momentum `lx + ly + lz`. -/
def deg (a : Orbital) : ℕ := a.lx + a.ly + a.lz

/-- Component accessor `a.l[i]` for `i ∈ {0, 1, 2}`. -/
def comp (a : Orbital) : Fin 3 → ℕ
  | ⟨0, _⟩ => a.lx
  | ⟨1, _⟩ => a.ly
  | ⟨2, _⟩ => a.lz

/-- Increase the `i`-th angular momentum component by 1 (`up` in `grid_common.h`). -/
def up (i : Fin 3) (a : Orbital) : Orbital :=
  match i with
  | ⟨0, _⟩ => ⟨a.lx + 1, a.ly, a.lz⟩
  | ⟨1, _⟩ => ⟨a.lx, a.ly + 1, a.lz⟩
  | ⟨2, _⟩ => ⟨a.lx, a.ly, a.lz + 1⟩

/-- Decrease the `i`-th angular momentum component by 1, clamped at 0 (`down` in `grid_common.h`). -/
def down (i : Fin 3) (a : Orbital) : Orbital :=
  match i with
  | ⟨0, _⟩ => ⟨a.lx - 1, a.ly, a.lz⟩
  | ⟨1, _⟩ => ⟨a.lx, a.ly - 1, a.lz⟩
  | ⟨2, _⟩ => ⟨a.lx, a.ly, a.lz - 1⟩

@[simp] theorem deg_up (i : Fin 3) (a : Orbital) : (up i a).deg = a.deg + 1 := by
  fin_cases i <;> simp [up, deg] <;> omega

theorem deg_down_le (i : Fin 3) (a : Orbital) : (down i a).deg ≤ a.deg := by
  fin_cases i <;> simp [down, deg]

theorem deg_down_eq (i : Fin 3) (a : Orbital) (h : 0 < a.comp i) :
    (down i a).deg = a.deg - 1 := by
  fin_cases i <;> simp [down, deg, comp] at h ⊢ <;> omega

theorem deg_down_eq_of_zero (i : Fin 3) (a : Orbital) (h : a.comp i = 0) :
    down i a = a := by
  fin_cases i <;> simp [down, comp] at h ⊢ <;> ext <;> simp [h]

@[simp] theorem comp_up_same (i : Fin 3) (a : Orbital) : (up i a).comp i = a.comp i + 1 := by
  fin_cases i <;> rfl

theorem comp_up_ne {i j : Fin 3} (h : i ≠ j) (a : Orbital) : (up i a).comp j = a.comp j := by
  fin_cases i <;> fin_cases j <;> simp_all [up, comp]

@[simp] theorem comp_down_same (i : Fin 3) (a : Orbital) : (down i a).comp i = a.comp i - 1 := by
  fin_cases i <;> rfl

theorem comp_down_ne {i j : Fin 3} (h : i ≠ j) (a : Orbital) : (down i a).comp j = a.comp j := by
  fin_cases i <;> fin_cases j <;> simp_all [down, comp]

end Orbital

/-! ## `ncoset` and `coset` bijection (`grid_common.h`) -/

private theorem two_dvd_mul_succ (n : ℕ) : 2 ∣ n * (n + 1) :=
  (Nat.even_mul_succ_self n).two_dvd

private theorem two_mul_tri (n : ℕ) : 2 * (n * (n + 1) / 2) = n * (n + 1) :=
  Nat.mul_div_cancel' (two_dvd_mul_succ n)

private theorem six_dvd_three_consec (k : ℕ) : 6 ∣ (k + 1) * (k + 2) * (k + 3) := by
  induction k with
  | zero => decide
  | succ m ih =>
    have h2 : 2 ∣ (m + 2) * (m + 3) := two_dvd_mul_succ (m + 2)
    have h6 : 6 ∣ 3 * ((m + 2) * (m + 3)) := by
      rcases h2 with ⟨q, hq⟩
      exact ⟨q, by linarith⟩
    have heq : (m + 2) * (m + 3) * (m + 4) =
        (m + 1) * (m + 2) * (m + 3) + 3 * ((m + 2) * (m + 3)) := by ring
    rw [heq]
    exact dvd_add ih h6

/-- Number of Cartesian orbitals of angular momentum `≤ l`: `C(l + 3, 3)`. -/
def ncoset (l : ℕ) : ℕ := (l + 1) * (l + 2) * (l + 3) / 6

/-- Number of Cartesian orbitals of angular momentum `< l` (`ncoset(l - 1)` in C, `0` for `l = 0`). -/
def ncosetPrev (l : ℕ) : ℕ :=
  match l with
  | 0 => 0
  | l' + 1 => ncoset l'

/-- Number of Cartesian orbitals of exact angular momentum `l`: `(l + 1) * (l + 2) / 2`. -/
def nco (l : ℕ) : ℕ := (l + 1) * (l + 2) / 2

theorem six_mul_ncoset (l : ℕ) : 6 * ncoset l = (l + 1) * (l + 2) * (l + 3) :=
  Nat.mul_div_cancel' (six_dvd_three_consec l)

theorem ncoset_succ_eq (l : ℕ) : ncoset l = ncosetPrev l + nco l := by
  cases l with
  | zero => rfl
  | succ k =>
    have h1 := six_mul_ncoset (k + 1)
    have h2 := six_mul_ncoset k
    have h3 : 2 * nco (k + 1) = (k + 2) * (k + 3) := two_mul_tri (k + 2)
    simp only [ncosetPrev]
    nlinarith

/-- Closed-form binomial identity `ncoset l = Nat.choose (l + 3) 3`. -/
theorem ncoset_eq_choose (l : ℕ) : ncoset l = Nat.choose (l + 3) 3 := by
  induction l with
  | zero => rfl
  | succ k ih =>
    have h1 : Nat.choose (k + 4) 3 = Nat.choose (k + 3) 3 + Nat.choose (k + 3) 2 := by
      rw [show (3 : ℕ) = 2 + 1 from rfl, Nat.choose_succ_succ (k + 3) 2]
      ring
    have h2 : Nat.choose (k + 3) 2 = nco (k + 1) := by
      rw [Nat.choose_two_right]
      unfold nco
      have : k + 3 - 1 = k + 2 := by omega
      rw [this, mul_comm]
    rw [ncoset_succ_eq (k + 1)]
    simp only [ncosetPrev]
    rw [ih, ← h2, ← h1]

/-- Verification that `ncoset` matches the exact lookup table in `grid_common.h` for `l = -1..18`. -/
theorem ncoset_table_matches_c :
    0 :: (List.range 19).map ncoset =
      [0, 1, 4, 10, 20, 35, 56, 84, 120, 165, 220, 286, 364, 455, 560, 680, 816, 969, 1140, 1330] := by
  decide

theorem ncoset_mono {l₁ l₂ : ℕ} (h : l₁ ≤ l₂) : ncoset l₁ ≤ ncoset l₂ := by
  rw [ncoset_eq_choose, ncoset_eq_choose]
  exact Nat.choose_le_choose 3 (by omega)

/-- Maps `(lx, ly, lz)` to a 0-based index, matching `coset(lx, ly, lz)` in `grid_common.h`. -/
def coset (a : Orbital) : ℕ :=
  if a.deg = 0 then 0
  else ncosetPrev a.deg + ((a.deg - a.lx) * (a.deg - a.lx + 1)) / 2 + a.lz

theorem coset_ge_ncosetPrev (a : Orbital) : ncosetPrev a.deg ≤ coset a := by
  unfold coset
  split_ifs with h
  · simp [h, ncosetPrev]
  · omega

theorem coset_lt_ncoset (a : Orbital) : coset a < ncoset a.deg := by
  unfold coset
  split_ifs with h
  · simp [h, ncoset]
  · rw [ncoset_succ_eq]
    unfold nco
    have hsum : a.deg - a.lx = a.ly + a.lz := by unfold Orbital.deg; omega
    rw [hsum]
    set s := a.ly + a.lz
    have hs : s ≤ a.deg := by unfold Orbital.deg; omega
    have ht1 := two_mul_tri s
    have ht2 : 2 * ((s + 1) * (s + 2) / 2) = (s + 1) * (s + 2) := by
      simpa [Nat.add_assoc] using two_mul_tri (s + 1)
    have hzl : a.lz ≤ s := by omega
    have h1 : s * (s + 1) / 2 + a.lz < (s + 1) * (s + 2) / 2 := by nlinarith
    have h2 : (s + 1) * (s + 2) / 2 ≤ (a.deg + 1) * (a.deg + 2) / 2 :=
      Nat.div_le_div_right (Nat.mul_le_mul (by omega) (by omega))
    omega

theorem coset_lt_of_deg_le {a : Orbital} {l : ℕ} (h : a.deg ≤ l) : coset a < ncoset l :=
  lt_of_lt_of_le (coset_lt_ncoset a) (ncoset_mono h)

/-- Helper: triangular-number encoding `(s, z) ↦ s*(s+1)/2 + z` is injective for `z ≤ s`. -/
private theorem tri_injective {s₁ s₂ z₁ z₂ : ℕ} (hz₁ : z₁ ≤ s₁) (hz₂ : z₂ ≤ s₂)
    (heq : s₁ * (s₁ + 1) / 2 + z₁ = s₂ * (s₂ + 1) / 2 + z₂) :
    s₁ = s₂ ∧ z₁ = z₂ := by
  have ht1 := two_mul_tri s₁
  have ht2 := two_mul_tri s₂
  have hs_eq : s₁ = s₂ := by
    by_contra hne
    rcases Nat.lt_or_gt_of_ne hne with hlt | hgt
    · have : (s₁ + 1) * (s₁ + 2) ≤ s₂ * (s₂ + 1) :=
        Nat.mul_le_mul (by omega) (by omega)
      nlinarith
    · have : (s₂ + 1) * (s₂ + 2) ≤ s₁ * (s₁ + 1) :=
        Nat.mul_le_mul (by omega) (by omega)
      nlinarith
  subst hs_eq
  exact ⟨rfl, by omega⟩

/-- `coset` is injective on all Cartesian orbitals. -/
theorem coset_injective : Function.Injective coset := by
  intro a b heq
  have hdeg : a.deg = b.deg := by
    by_contra hne
    rcases Nat.lt_or_gt_of_ne hne with hlt | hgt
    · have h1 : coset a < ncoset a.deg := coset_lt_ncoset a
      have h2 : ncoset a.deg ≤ ncosetPrev b.deg := by
        cases hb : b.deg with
        | zero => omega
        | succ k =>
          simp only [ncosetPrev]
          exact ncoset_mono (by omega)
      have h3 : ncosetPrev b.deg ≤ coset b := coset_ge_ncosetPrev b
      omega
    · have h1 : coset b < ncoset b.deg := coset_lt_ncoset b
      have h2 : ncoset b.deg ≤ ncosetPrev a.deg := by
        cases ha : a.deg with
        | zero => omega
        | succ k =>
          simp only [ncosetPrev]
          exact ncoset_mono (by omega)
      have h3 : ncosetPrev a.deg ≤ coset a := coset_ge_ncosetPrev a
      omega
  by_cases h0 : a.deg = 0
  · have hb0 : b.deg = 0 := hdeg ▸ h0
    ext <;> unfold Orbital.deg at h0 hb0 <;> omega
  · have hb0 : b.deg ≠ 0 := by omega
    unfold coset at heq
    simp only [h0, hb0, ↓reduceIte] at heq
    rw [hdeg] at heq
    have htri : (b.deg - a.lx) * (b.deg - a.lx + 1) / 2 + a.lz =
                (b.deg - b.lx) * (b.deg - b.lx + 1) / 2 + b.lz := by omega
    have hza : a.lz ≤ b.deg - a.lx := by
      have : a.lx + a.ly + a.lz = b.deg := hdeg
      omega
    have hzb : b.lz ≤ b.deg - b.lx := by unfold Orbital.deg; omega
    obtain ⟨hs, hz⟩ := tri_injective hza hzb htri
    have halx : a.lx ≤ b.deg := by
      have : a.lx + a.ly + a.lz = b.deg := hdeg
      omega
    have hblx : b.lx ≤ b.deg := by unfold Orbital.deg; omega
    have hlx : a.lx = b.lx := by omega
    ext
    · exact hlx
    · have ha : a.lx + a.ly + a.lz = b.deg := hdeg
      have hb : b.lx + b.ly + b.lz = b.deg := rfl
      omega
    · exact hz

/-- Helper: every `r < (l + 1) * (l + 2) / 2` decomposes as `s * (s + 1) / 2 + z` with `z ≤ s ≤ l`. -/
private theorem tri_surjective (l r : ℕ) (hr : r < (l + 1) * (l + 2) / 2) :
    ∃ s z, z ≤ s ∧ s ≤ l ∧ s * (s + 1) / 2 + z = r := by
  induction l with
  | zero =>
    refine ⟨0, 0, le_rfl, le_rfl, ?_⟩
    have : (0 + 1) * (0 + 2) / 2 = 1 := rfl
    omega
  | succ k ih =>
    by_cases hlt : r < (k + 1) * (k + 2) / 2
    · obtain ⟨s, z, hzs, hsl, heq⟩ := ih hlt
      exact ⟨s, z, hzs, by omega, heq⟩
    · refine ⟨k + 1, r - (k + 1) * (k + 2) / 2, ?_, le_rfl, ?_⟩
      · have hr' : r < (k + 2) * (k + 3) / 2 := by simpa [Nat.add_assoc] using hr
        have ht1 : 2 * ((k + 1) * (k + 2) / 2) = (k + 1) * (k + 2) := by
          simpa [Nat.add_assoc] using two_mul_tri (k + 1)
        have ht2 : 2 * ((k + 2) * (k + 3) / 2) = (k + 2) * (k + 3) := by
          simpa [Nat.add_assoc] using two_mul_tri (k + 2)
        have hstep : (k + 1) * (k + 2) / 2 + (k + 2) = (k + 2) * (k + 3) / 2 := by nlinarith
        omega
      · have heq : (k + 1) * (k + 1 + 1) / 2 = (k + 1) * (k + 2) / 2 := by simp [Nat.add_assoc]
        rw [heq]
        omega

/-- Every index `n < ncoset l` is hit by some orbital of degree `≤ l`. -/
theorem coset_surjective_le (l n : ℕ) (hn : n < ncoset l) :
    ∃ a : Orbital, a.deg ≤ l ∧ coset a = n := by
  induction l with
  | zero =>
    refine ⟨⟨0, 0, 0⟩, le_rfl, ?_⟩
    have h0 : ncoset 0 = 1 := rfl
    simp only [coset, Orbital.deg, ↓reduceIte]
    omega
  | succ k ih =>
    by_cases hlt : n < ncoset k
    · obtain ⟨a, hdeg, heq⟩ := ih hlt
      exact ⟨a, by omega, heq⟩
    · rw [ncoset_succ_eq] at hn
      simp only [ncosetPrev, nco] at hn
      have hn' : n < ncoset k + (k + 2) * (k + 3) / 2 := by simpa [Nat.add_assoc] using hn
      have hr : n - ncoset k < (k + 2) * (k + 3) / 2 := by omega
      obtain ⟨s, z, hzs, hsl, htri⟩ := tri_surjective (k + 1) (n - ncoset k) hr
      refine ⟨⟨k + 1 - s, s - z, z⟩, ?_, ?_⟩
      · show (k + 1 - s) + (s - z) + z ≤ k + 1; omega
      · have hdeg : (Orbital.mk (k + 1 - s) (s - z) z).deg = k + 1 := by
          show (k + 1 - s) + (s - z) + z = k + 1; omega
        unfold coset
        rw [hdeg]
        simp only [Nat.add_eq_zero_iff, one_ne_zero, and_false, ↓reduceIte, ncosetPrev]
        have hsub : k + 1 - (k + 1 - s) = s := by omega
        rw [hsub, Nat.add_assoc, htri]
        omega

/-- `coset` is surjective onto `ℕ`. -/
theorem coset_surjective : Function.Surjective coset := by
  intro n
  have hle : n < ncoset n := by
    induction n with
    | zero => decide
    | succ k ih =>
      rw [ncoset_succ_eq]
      simp only [ncosetPrev, nco]
      have ht : 2 * ((k + 2) * (k + 3) / 2) = (k + 2) * (k + 3) := by
        simpa [Nat.add_assoc] using two_mul_tri (k + 2)
      have h1 : 1 ≤ (k + 2) * (k + 3) / 2 := by nlinarith
      have heq : (k + 1 + 1) * (k + 1 + 2) / 2 = (k + 2) * (k + 3) / 2 := by
        simp [Nat.add_assoc]
      rw [heq]
      omega
  obtain ⟨a, _, heq⟩ := coset_surjective_le n n hle
  exact ⟨a, heq⟩

/-- `coset` is a bijection `Orbital ≃ ℕ`. -/
theorem coset_bijective : Function.Bijective coset :=
  ⟨coset_injective, coset_surjective⟩

/-! ## Fortran-style `modulo` (`grid_common.h`) -/

/-- Equivalent of C `((a % m + m) % m)` using C's truncated remainder `Int.tmod`. -/
def cModulo (a m : ℤ) : ℤ := Int.tmod (Int.tmod a m + m) m

private theorem tmod_bounds_of_pos (a : ℤ) {m : ℤ} (hm : 0 < m) :
    -m < Int.tmod a m ∧ Int.tmod a m < m := by
  have hlt : Int.tmod a m < m := Int.tmod_lt_of_pos a hm
  have hgt : -m < Int.tmod a m := by
    have h1 := Int.tmod_lt_of_pos (-a) hm
    rw [Int.neg_tmod] at h1
    omega
  exact ⟨hgt, hlt⟩

theorem cModulo_bounds {a m : ℤ} (hm : 0 < m) :
    0 ≤ cModulo a m ∧ cModulo a m < m := by
  unfold cModulo
  have ⟨h1, _⟩ := tmod_bounds_of_pos a hm
  have hle : 0 ≤ Int.tmod a m + m := by omega
  rw [Int.tmod_eq_emod_of_nonneg hle]
  exact ⟨Int.emod_nonneg _ (by omega), Int.emod_lt_of_pos _ hm⟩

theorem cModulo_eq_emod {a m : ℤ} (hm : 0 < m) : cModulo a m = a % m := by
  unfold cModulo
  have ⟨h1, _⟩ := tmod_bounds_of_pos a hm
  have hnonneg : 0 ≤ Int.tmod a m + m := by omega
  rw [Int.tmod_eq_emod_of_nonneg hnonneg, Int.add_emod_right]
  have hdiv : m ∣ (a - Int.tmod a m) := by
    refine ⟨Int.tdiv a m, ?_⟩
    have := Int.mul_tdiv_add_tmod a m
    linarith
  have hmod : (a - Int.tmod a m) % m = 0 := Int.emod_eq_zero_of_dvd hdiv
  have hsub := Int.sub_emod a (Int.tmod a m) m
  have ha0 : 0 ≤ a % m := Int.emod_nonneg a (by omega)
  have ha1 : a % m < m := Int.emod_lt_of_pos a hm
  have hb0 : 0 ≤ Int.tmod a m % m := Int.emod_nonneg _ (by omega)
  have hb1 : Int.tmod a m % m < m := Int.emod_lt_of_pos _ hm
  rw [hmod] at hsub
  have hdvd : m ∣ (a % m - Int.tmod a m % m) := Int.dvd_of_emod_eq_zero hsub.symm
  rcases hdvd with ⟨q, hq⟩
  have hq0 : q = 0 := by nlinarith
  rw [hq0, mul_zero] at hq
  omega

/-! ## Primitive Cartesian Gaussians and Analytical Partial Derivatives -/

/-- 1D Cartesian primitive Gaussian factor `(x - R)^l * exp(-ζ * (x - R)^2)`. -/
noncomputable def pgf1D (R ζ : ℝ) (l : ℕ) (x : ℝ) : ℝ :=
  (x - R) ^ l * Real.exp (-ζ * (x - R) ^ 2)

/-- 3D Cartesian primitive Gaussian `pgf(R, ζ, a, r) = ∏_i (r_i - R_i)^{a_i} exp(-ζ |r - R|^2)`. -/
noncomputable def pgf (R : Fin 3 → ℝ) (ζ : ℝ) (a : Orbital) (r : Fin 3 → ℝ) : ℝ :=
  pgf1D (R 0) ζ a.lx (r 0) * pgf1D (R 1) ζ a.ly (r 1) * pgf1D (R 2) ζ a.lz (r 2)

theorem pgf_eq_monomial_exp (R : Fin 3 → ℝ) (ζ : ℝ) (a : Orbital) (r : Fin 3 → ℝ) :
    pgf R ζ a r =
      (r 0 - R 0) ^ a.lx * (r 1 - R 1) ^ a.ly * (r 2 - R 2) ^ a.lz *
        Real.exp (-ζ * ((r 0 - R 0) ^ 2 + (r 1 - R 1) ^ 2 + (r 2 - R 2) ^ 2)) := by
  unfold pgf pgf1D
  have hexp :
      Real.exp (-ζ * (r 0 - R 0) ^ 2) * Real.exp (-ζ * (r 1 - R 1) ^ 2) *
          Real.exp (-ζ * (r 2 - R 2) ^ 2) =
        Real.exp (-ζ * ((r 0 - R 0) ^ 2 + (r 1 - R 1) ^ 2 + (r 2 - R 2) ^ 2)) := by
    rw [← Real.exp_add, ← Real.exp_add]
    congr 1
    ring
  calc
    (r 0 - R 0) ^ a.lx * Real.exp (-ζ * (r 0 - R 0) ^ 2) *
        ((r 1 - R 1) ^ a.ly * Real.exp (-ζ * (r 1 - R 1) ^ 2)) *
        ((r 2 - R 2) ^ a.lz * Real.exp (-ζ * (r 2 - R 2) ^ 2))
      = (r 0 - R 0) ^ a.lx * (r 1 - R 1) ^ a.ly * (r 2 - R 2) ^ a.lz *
          (Real.exp (-ζ * (r 0 - R 0) ^ 2) * Real.exp (-ζ * (r 1 - R 1) ^ 2) *
            Real.exp (-ζ * (r 2 - R 2) ^ 2)) := by ring
    _ = _ := by rw [hexp]

/-- Spatial derivative of `pgf1D`:
    `d/dx [(x - R)^l exp(-ζ (x - R)^2)] = l * pgf1D(l - 1) - 2 ζ * pgf1D(l + 1)`. -/
theorem hasDerivAt_pgf1D (R ζ : ℝ) (l : ℕ) (x : ℝ) :
    HasDerivAt (pgf1D R ζ l)
      ((l : ℝ) * pgf1D R ζ (l - 1) x - 2 * ζ * pgf1D R ζ (l + 1) x) x := by
  unfold pgf1D
  have hsub : HasDerivAt (fun t : ℝ => t - R) 1 x := (hasDerivAt_id x).sub_const R
  have hpow : HasDerivAt (fun t : ℝ => (t - R) ^ l) ((l : ℝ) * (x - R) ^ (l - 1) * 1) x :=
    hsub.pow l
  have hsq : HasDerivAt (fun t : ℝ => -ζ * (t - R) ^ 2) (-ζ * (2 * (x - R) ^ (2 - 1) * 1)) x :=
    (hsub.pow 2).const_mul (-ζ)
  have hexp : HasDerivAt (fun t : ℝ => Real.exp (-ζ * (t - R) ^ 2))
      (Real.exp (-ζ * (x - R) ^ 2) * (-ζ * (2 * (x - R) ^ (2 - 1) * 1))) x :=
    hsq.exp
  have hmul := hpow.mul hexp
  convert hmul using 1
  cases l with
  | zero => simp [pow_succ]; ring
  | succ k => simp [pow_succ]; ring

/-- Nuclear-center derivative of `pgf1D`: `d/dR pgf1D(R, ζ, l, x) = -d/dx pgf1D(R, ζ, l, x)`. -/
theorem hasDerivAt_pgf1D_center (ζ : ℝ) (l : ℕ) (x R : ℝ) :
    HasDerivAt (fun c : ℝ => pgf1D c ζ l x)
      (-(l : ℝ) * pgf1D R ζ (l - 1) x + 2 * ζ * pgf1D R ζ (l + 1) x) R := by
  have heq : (fun c : ℝ => pgf1D c ζ l x) = fun c => pgf1D 0 ζ l (x - c) := by
    ext c; simp [pgf1D]
  rw [heq]
  have hinner : HasDerivAt (fun c : ℝ => x - c) (-1) R := (hasDerivAt_id R).const_sub x
  have hcomp : HasDerivAt (fun c : ℝ => pgf1D 0 ζ l (x - c))
      ((↑l * pgf1D 0 ζ (l - 1) (x - R) - 2 * ζ * pgf1D 0 ζ (l + 1) (x - R)) * (-1)) R :=
    HasDerivAt.comp R (hasDerivAt_pgf1D 0 ζ l (x - R)) hinner
  convert hcomp using 1
  simp only [pgf1D, sub_zero]
  ring

/-- Second spatial derivative of `pgf1D`:
    `d²/dx² pgf1D(l) = l(l-1) pgf1D(l-2) - 2ζ(2l+1) pgf1D(l) + 4ζ² pgf1D(l+2)`. -/
theorem hasDerivAt_pgf1D_second (R ζ : ℝ) (l : ℕ) (x : ℝ) :
    HasDerivAt (fun t => deriv (pgf1D R ζ l) t)
      (((l : ℝ) * ((l - 1 : ℕ) : ℝ)) * pgf1D R ζ (l - 2) x
        - 2 * ζ * (2 * (l : ℝ) + 1) * pgf1D R ζ l x
        + 4 * ζ ^ 2 * pgf1D R ζ (l + 2) x) x := by
  have hderiv : (fun t => deriv (pgf1D R ζ l) t) =
      fun t => (l : ℝ) * pgf1D R ζ (l - 1) t - 2 * ζ * pgf1D R ζ (l + 1) t := by
    ext t
    exact (hasDerivAt_pgf1D R ζ l t).deriv
  rw [hderiv]
  have h1 := (hasDerivAt_pgf1D R ζ (l - 1) x).const_mul (l : ℝ)
  have h2 := (hasDerivAt_pgf1D R ζ (l + 1) x).const_mul (2 * ζ)
  convert h1.sub h2 using 1
  cases l with
  | zero =>
    simp only [Nat.cast_zero, zero_mul, Nat.zero_sub, mul_zero]
    ring
  | succ k =>
    have hsub2 : k + 1 - 1 - 1 = k + 1 - 2 := by omega
    have hsub1 : k + 1 - 1 + 1 = k + 1 := by omega
    have hadd1 : k + 1 + 1 - 1 = k + 1 := by omega
    have hadd2 : k + 1 + 1 + 1 = k + 1 + 2 := by omega
    rw [hsub2, hsub1, hadd1, hadd2]
    push_cast
    ring

/-- Partial derivative along coordinate `i ∈ {0, 1, 2}`. -/
noncomputable def partialDeriv (i : Fin 3) (f : (Fin 3 → ℝ) → ℝ) (r : Fin 3 → ℝ) : ℝ :=
  deriv (fun t => f (Function.update r i t)) (r i)

theorem differentiableAt_pgf_coord (R : Fin 3 → ℝ) (ζ : ℝ) (a : Orbital) (i : Fin 3)
    (r : Fin 3 → ℝ) :
    DifferentiableAt ℝ (fun t => pgf R ζ a (Function.update r i t)) (r i) := by
  fin_cases i <;> dsimp
  · have hf : (fun t => pgf R ζ a (Function.update r 0 t)) =
        fun t => pgf1D (R 0) ζ a.lx t * (pgf1D (R 1) ζ a.ly (r 1) * pgf1D (R 2) ζ a.lz (r 2)) := by
      ext t; simp [pgf, mul_assoc]
    rw [hf]
    exact ((hasDerivAt_pgf1D (R 0) ζ a.lx (r 0)).mul_const _).differentiableAt
  · have hf : (fun t => pgf R ζ a (Function.update r 1 t)) =
        fun t => pgf1D (R 1) ζ a.ly t * (pgf1D (R 0) ζ a.lx (r 0) * pgf1D (R 2) ζ a.lz (r 2)) := by
      ext t; simp [pgf]; ring
    rw [hf]
    exact ((hasDerivAt_pgf1D (R 1) ζ a.ly (r 1)).mul_const _).differentiableAt
  · have hf : (fun t => pgf R ζ a (Function.update r 2 t)) =
        fun t => pgf1D (R 2) ζ a.lz t * (pgf1D (R 0) ζ a.lx (r 0) * pgf1D (R 1) ζ a.ly (r 1)) := by
      ext t; simp [pgf]; ring
    rw [hf]
    exact ((hasDerivAt_pgf1D (R 2) ζ a.lz (r 2)).mul_const _).differentiableAt

/-- Partial derivative of a 3D primitive Cartesian Gaussian with respect to `r_i`. -/
theorem partialDeriv_pgf (R : Fin 3 → ℝ) (ζ : ℝ) (a : Orbital) (i : Fin 3) (r : Fin 3 → ℝ) :
    partialDeriv i (pgf R ζ a) r =
      (a.comp i : ℝ) * pgf R ζ (a.down i) r - 2 * ζ * pgf R ζ (a.up i) r := by
  unfold partialDeriv
  fin_cases i <;> dsimp
  · have hfun : (fun t => pgf R ζ a (Function.update r 0 t)) =
        fun t => pgf1D (R 0) ζ a.lx t * (pgf1D (R 1) ζ a.ly (r 1) * pgf1D (R 2) ζ a.lz (r 2)) := by
      ext t; simp [pgf, mul_assoc]
    rw [hfun]
    have hd := (hasDerivAt_pgf1D (R 0) ζ a.lx (r 0)).mul_const
      (pgf1D (R 1) ζ a.ly (r 1) * pgf1D (R 2) ζ a.lz (r 2))
    rw [hd.deriv]
    simp [pgf, Orbital.comp, Orbital.down, Orbital.up]
    ring
  · have hfun : (fun t => pgf R ζ a (Function.update r 1 t)) =
        fun t => pgf1D (R 1) ζ a.ly t * (pgf1D (R 0) ζ a.lx (r 0) * pgf1D (R 2) ζ a.lz (r 2)) := by
      ext t; simp [pgf]; ring
    rw [hfun]
    have hd := (hasDerivAt_pgf1D (R 1) ζ a.ly (r 1)).mul_const
      (pgf1D (R 0) ζ a.lx (r 0) * pgf1D (R 2) ζ a.lz (r 2))
    rw [hd.deriv]
    simp [pgf, Orbital.comp, Orbital.down, Orbital.up]
    ring
  · have hfun : (fun t => pgf R ζ a (Function.update r 2 t)) =
        fun t => pgf1D (R 2) ζ a.lz t * (pgf1D (R 0) ζ a.lx (r 0) * pgf1D (R 1) ζ a.ly (r 1)) := by
      ext t; simp [pgf]; ring
    rw [hfun]
    have hd := (hasDerivAt_pgf1D (R 2) ζ a.lz (r 2)).mul_const
      (pgf1D (R 0) ζ a.lx (r 0) * pgf1D (R 1) ζ a.ly (r 1))
    rw [hd.deriv]
    simp [pgf, Orbital.comp, Orbital.down, Orbital.up]
    ring

/-- Partial derivative of a 3D primitive Cartesian Gaussian with respect to nuclear center `R_i`. -/
theorem partialDeriv_pgf_center (ζ : ℝ) (a : Orbital) (i : Fin 3) (r R : Fin 3 → ℝ) :
    partialDeriv i (fun c => pgf c ζ a r) R =
      -(a.comp i : ℝ) * pgf R ζ (a.down i) r + 2 * ζ * pgf R ζ (a.up i) r := by
  unfold partialDeriv
  fin_cases i <;> dsimp
  · have hfun : (fun t => pgf (Function.update R 0 t) ζ a r) =
        fun t => pgf1D t ζ a.lx (r 0) * (pgf1D (R 1) ζ a.ly (r 1) * pgf1D (R 2) ζ a.lz (r 2)) := by
      ext t; simp [pgf, mul_assoc]
    rw [hfun]
    have hd := (hasDerivAt_pgf1D_center ζ a.lx (r 0) (R 0)).mul_const
      (pgf1D (R 1) ζ a.ly (r 1) * pgf1D (R 2) ζ a.lz (r 2))
    rw [hd.deriv]
    simp [pgf, Orbital.comp, Orbital.down, Orbital.up]
    ring
  · have hfun : (fun t => pgf (Function.update R 1 t) ζ a r) =
        fun t => pgf1D t ζ a.ly (r 1) * (pgf1D (R 0) ζ a.lx (r 0) * pgf1D (R 2) ζ a.lz (r 2)) := by
      ext t; simp [pgf]; ring
    rw [hfun]
    have hd := (hasDerivAt_pgf1D_center ζ a.ly (r 1) (R 1)).mul_const
      (pgf1D (R 0) ζ a.lx (r 0) * pgf1D (R 2) ζ a.lz (r 2))
    rw [hd.deriv]
    simp [pgf, Orbital.comp, Orbital.down, Orbital.up]
    ring
  · have hfun : (fun t => pgf (Function.update R 2 t) ζ a r) =
        fun t => pgf1D t ζ a.lz (r 2) * (pgf1D (R 0) ζ a.lx (r 0) * pgf1D (R 1) ζ a.ly (r 1)) := by
      ext t; simp [pgf]; ring
    rw [hfun]
    have hd := (hasDerivAt_pgf1D_center ζ a.lz (r 2) (R 2)).mul_const
      (pgf1D (R 0) ζ a.lx (r 0) * pgf1D (R 1) ζ a.ly (r 1))
    rw [hd.deriv]
    simp [pgf, Orbital.comp, Orbital.down, Orbital.up]
    ring

/-- Multiplying a PGF by displacement `(r_i - R_i)` raises the `i`-th angular momentum. -/
theorem mul_disp_pgf (R : Fin 3 → ℝ) (ζ : ℝ) (a : Orbital) (i : Fin 3) (r : Fin 3 → ℝ) :
    (r i - R i) * pgf R ζ a r = pgf R ζ (a.up i) r := by
  fin_cases i <;> simp [pgf, pgf1D, Orbital.up, pow_succ] <;> ring

/-- Center-shift identity `(r_i - R_{b,i}) = (r_i - R_{a,i}) - (R_{b,i} - R_{a,i})` for PGF products.
    Used in `get_force_b_normal` and `get_virial_b_normal` to avoid raising `b`. -/
theorem pgf_prod_up_b (Ra Rb : Fin 3 → ℝ) (ζa ζb : ℝ) (a b : Orbital) (i : Fin 3)
    (r : Fin 3 → ℝ) :
    pgf Ra ζa a r * pgf Rb ζb (b.up i) r =
      pgf Ra ζa (a.up i) r * pgf Rb ζb b r -
        (Rb i - Ra i) * (pgf Ra ζa a r * pgf Rb ζb b r) := by
  rw [← mul_disp_pgf Rb ζb b i r, ← mul_disp_pgf Ra ζa a i r]
  ring

/-- Second partial derivative `∂²/∂r_i² pgf` along the same axis `i`. -/
theorem partialDeriv2_pgf_same (R : Fin 3 → ℝ) (ζ : ℝ) (a : Orbital) (i : Fin 3) (r : Fin 3 → ℝ) :
    partialDeriv i (partialDeriv i (pgf R ζ a)) r =
      ((a.comp i : ℝ) * ((a.comp i - 1 : ℕ) : ℝ)) * pgf R ζ ((a.down i).down i) r
        - 2 * ζ * (2 * (a.comp i : ℝ) + 1) * pgf R ζ a r
        + 4 * ζ ^ 2 * pgf R ζ ((a.up i).up i) r := by
  have h1 : partialDeriv i (pgf R ζ a) =
      fun x => (a.comp i : ℝ) * pgf R ζ (a.down i) x - 2 * ζ * pgf R ζ (a.up i) x := by
    ext x; exact partialDeriv_pgf R ζ a i x
  rw [h1]
  unfold partialDeriv
  dsimp only
  have hd1 := differentiableAt_pgf_coord R ζ (a.down i) i r
  have hd2 := differentiableAt_pgf_coord R ζ (a.up i) i r
  rw [deriv_fun_sub (hd1.const_mul _) (hd2.const_mul _),
      deriv_const_mul _ hd1, deriv_const_mul _ hd2]
  change (a.comp i : ℝ) * partialDeriv i (pgf R ζ (a.down i)) r -
      2 * ζ * partialDeriv i (pgf R ζ (a.up i)) r = _
  rw [partialDeriv_pgf, partialDeriv_pgf, Orbital.comp_down_same, Orbital.comp_up_same]
  have hup_down : (a.up i).down i = a := by
    fin_cases i <;> simp [Orbital.up, Orbital.down]
  rw [hup_down]
  cases hci : a.comp i with
  | zero =>
    simp only [Nat.cast_zero, zero_mul, Nat.zero_sub, mul_zero]
    ring
  | succ k =>
    have hdown_up : (a.down i).up i = a := by
      fin_cases i <;> simp [Orbital.comp] at hci <;> ext <;> simp [Orbital.down, Orbital.up, hci]
    rw [hdown_up]
    push_cast
    ring

/-- Mixed second partial derivative `∂/∂r_i (∂/∂r_j pgf)` for distinct axes `i ≠ j`. -/
theorem partialDeriv2_pgf_diff (R : Fin 3 → ℝ) (ζ : ℝ) (a : Orbital) {i j : Fin 3} (hij : i ≠ j)
    (r : Fin 3 → ℝ) :
    partialDeriv i (partialDeriv j (pgf R ζ a)) r =
      (a.comp i : ℝ) * (a.comp j : ℝ) * pgf R ζ ((a.down j).down i) r
        - 2 * ζ * (a.comp j : ℝ) * pgf R ζ ((a.down j).up i) r
        - 2 * ζ * (a.comp i : ℝ) * pgf R ζ ((a.up j).down i) r
        + 4 * ζ ^ 2 * pgf R ζ ((a.up j).up i) r := by
  have h1 : partialDeriv j (pgf R ζ a) =
      fun x => (a.comp j : ℝ) * pgf R ζ (a.down j) x - 2 * ζ * pgf R ζ (a.up j) x := by
    ext x; exact partialDeriv_pgf R ζ a j x
  rw [h1]
  unfold partialDeriv
  dsimp only
  have hd1 := differentiableAt_pgf_coord R ζ (a.down j) i r
  have hd2 := differentiableAt_pgf_coord R ζ (a.up j) i r
  rw [deriv_fun_sub (hd1.const_mul _) (hd2.const_mul _),
      deriv_const_mul _ hd1, deriv_const_mul _ hd2]
  change (a.comp j : ℝ) * partialDeriv i (pgf R ζ (a.down j)) r -
      2 * ζ * partialDeriv i (pgf R ζ (a.up j)) r = _
  rw [partialDeriv_pgf, partialDeriv_pgf,
      Orbital.comp_down_ne hij.symm, Orbital.comp_up_ne hij.symm]
  ring

end CP2K.Grid
