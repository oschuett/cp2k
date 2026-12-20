/-
  CP2K: A general program to perform molecular dynamics simulations
  Copyright 2000-2026 CP2K developers group <https://cp2k.org>

  SPDX-License-Identifier: BSD-3-Clause
-/
import CP2K.Grid.Basic
import Mathlib.Data.Nat.Choose.Sum

/-!
# Formal Verification of `src/grid/ref/grid_ref_collint.h` and `grid_ref_task_list.c`

Proves the mathematical correctness of the refactored `REF` collocation and
integration pipeline against the textbook primitive Cartesian Gaussian product:
1. Gaussian product theorem and `cab_to_cxyz` binomial re-centering.
2. Orthorhombic 1D-staged contraction (`ortho_cxyz_to_cxy` → `ortho_cxy_to_cx` → `ortho_cx_to_grid`)
   with direct 1D `pol` tables.
3. General-cell iterative linear-form lattice transform (`poly_mul_linear_form` /
   `general_cxyz_to_cijk`), Mathieu's 2D-table Gaussian factorization, and the
   `exp_table_num_squarings` overflow bound (`|exponent| ≤ 230`).
4. General 1D-staged contraction (`general_cijk_to_cij` → `general_cij_to_ci` → `general_ci_to_grid`).
5. Exact linear adjointness between `collocate` and `integrate`.
6. Correctness of the direct parallel OpenMP grid reduction in `grid_ref_task_list.c`.
-/

namespace CP2K.Grid

/-- Dot product in `ℝ³`. -/
def dot3 (u v : Fin 3 → ℝ) : ℝ := u 0 * v 0 + u 1 * v 1 + u 2 * v 2

/-- Squared Euclidean norm in `ℝ³`. -/
def normSq3 (u : Fin 3 → ℝ) : ℝ := dot3 u u

/-- Cartesian monomial `v_0^{a.lx} * v_1^{a.ly} * v_2^{a.lz}`. -/
def monomial3 (v : Fin 3 → ℝ) (a : Orbital) : ℝ :=
  (v 0) ^ a.lx * (v 1) ^ a.ly * (v 2) ^ a.lz

/-- Finite set of all orbitals of degree `≤ lp`. -/
def orbitalsLe (lp : ℕ) : Finset Orbital :=
  ((Finset.range (lp + 1) ×ˢ (Finset.range (lp + 1) ×ˢ Finset.range (lp + 1))).image
    (fun t => Orbital.mk t.1 t.2.1 t.2.2)).filter (fun a => a.deg ≤ lp)

theorem mem_orbitalsLe {lp : ℕ} {a : Orbital} : a ∈ orbitalsLe lp ↔ a.deg ≤ lp := by
  unfold orbitalsLe
  simp only [Finset.mem_filter, Finset.mem_image, Finset.mem_product, Finset.mem_range]
  constructor
  · exact fun h => h.2
  · intro hdeg
    refine ⟨⟨(a.lx, a.ly, a.lz), ⟨?_, ?_, ?_⟩, rfl⟩, hdeg⟩ <;> dsimp only <;>
      unfold Orbital.deg at hdeg <;> omega

/-- Finite set of all orbitals of exact total degree `d`. -/
def orbitalsEq (d : ℕ) : Finset Orbital :=
  (orbitalsLe d).filter (fun a => a.deg = d)

theorem mem_orbitalsEq {d : ℕ} {a : Orbital} : a ∈ orbitalsEq d ↔ a.deg = d := by
  unfold orbitalsEq
  simp only [Finset.mem_filter, mem_orbitalsLe]
  exact ⟨fun h => h.2, fun h => ⟨le_of_eq h, h⟩⟩

/-- Nested-loop sum over `lz ≤ lp`, `ly ≤ lp - lz`, `lx ≤ lp - lz - ly` equals sum over `orbitalsLe lp`. -/
theorem sum_orbitalsLe_eq_nested (lp : ℕ) (f : Orbital → ℝ) :
    ∑ p ∈ orbitalsLe lp, f p =
      ∑ lz ∈ Finset.range (lp + 1),
        ∑ ly ∈ Finset.range (lp - lz + 1),
          ∑ lx ∈ Finset.range (lp - lz - ly + 1),
            f ⟨lx, ly, lz⟩ := by
  let S := (Finset.range (lp + 1)).sigma fun lz =>
    (Finset.range (lp - lz + 1)).sigma fun ly =>
      Finset.range (lp - lz - ly + 1)
  have hsigma :
      ∑ lz ∈ Finset.range (lp + 1),
        ∑ ly ∈ Finset.range (lp - lz + 1),
          ∑ lx ∈ Finset.range (lp - lz - ly + 1),
            f ⟨lx, ly, lz⟩ =
      ∑ t ∈ S, f ⟨t.2.2, t.2.1, t.1⟩ := by
    simp only [S, Finset.sum_sigma']
  rw [hsigma]
  apply Finset.sum_nbij' (fun p => (⟨p.lz, ⟨p.ly, p.lx⟩⟩ : (_ : ℕ) × (_ : ℕ) × ℕ))
    (fun t => Orbital.mk t.2.2 t.2.1 t.1)
  · intro p hp
    rw [mem_orbitalsLe] at hp
    simp only [S, Finset.mem_sigma, Finset.mem_range]
    unfold Orbital.deg at hp
    omega
  · intro t ht
    simp only [S, Finset.mem_sigma, Finset.mem_range] at ht
    rw [mem_orbitalsLe]
    unfold Orbital.deg
    dsimp only
    omega
  · intro _ _; rfl
  · intro t _
    rcases t with ⟨z, ⟨y, x⟩⟩
    rfl
  · intro _ _; rfl

/-- Double-loop sum over `kl ≤ d`, `jl ≤ d - kl`, `il = d - kl - jl` equals sum over `orbitalsEq d`. -/
theorem sum_orbitalsEq_eq_nested (d : ℕ) (f : Orbital → ℝ) :
    ∑ q ∈ orbitalsEq d, f q =
      ∑ kl ∈ Finset.range (d + 1),
        ∑ jl ∈ Finset.range (d - kl + 1),
          f ⟨d - kl - jl, jl, kl⟩ := by
  let S := (Finset.range (d + 1)).sigma fun kl => Finset.range (d - kl + 1)
  have hsigma :
      ∑ kl ∈ Finset.range (d + 1),
        ∑ jl ∈ Finset.range (d - kl + 1),
          f ⟨d - kl - jl, jl, kl⟩ =
      ∑ t ∈ S, f ⟨d - t.1 - t.2, t.2, t.1⟩ := by
    simp only [S, Finset.sum_sigma']
  rw [hsigma]
  apply Finset.sum_nbij' (fun q => (⟨q.lz, q.ly⟩ : (_ : ℕ) × ℕ))
    (fun t => Orbital.mk (d - t.1 - t.2) t.2 t.1)
  · intro q hq
    rw [mem_orbitalsEq] at hq
    simp only [S, Finset.mem_sigma, Finset.mem_range]
    unfold Orbital.deg at hq
    omega
  · intro t ht
    simp only [S, Finset.mem_sigma, Finset.mem_range] at ht
    rw [mem_orbitalsEq]
    unfold Orbital.deg
    dsimp only
    omega
  · intro q hq
    rw [mem_orbitalsEq] at hq
    ext
    · unfold Orbital.deg at hq; dsimp; omega
    · rfl
    · rfl
  · intro t _
    rcases t with ⟨k, j⟩
    rfl
  · intro q hq
    rw [mem_orbitalsEq] at hq
    congr 1
    ext
    · unfold Orbital.deg at hq; dsimp; omega
    · rfl
    · rfl

/-! ## 1. Gaussian Product Theorem and `cab_to_cxyz` -/

/-- **Gaussian Product Theorem** (exponential part):
    `exp(-ζa |r - Ra|²) * exp(-ζb |r - Rb|²) = exp(-ζa * f * |Rb - Ra|²) * exp(-(ζa + ζb) |r - Rp|²)`
    where `f = ζb / (ζa + ζb)` and `Rp = Ra + f * (Rb - Ra)`. -/
theorem gaussian_product_exp (Ra Rb r : Fin 3 → ℝ) (ζa ζb : ℝ) (hζ : ζa + ζb ≠ 0) :
    let zetp := ζa + ζb
    let f := ζb / zetp
    let rab := fun i => Rb i - Ra i
    let rp := fun i => Ra i + f * rab i
    Real.exp (-ζa * normSq3 (fun i => r i - Ra i)) *
        Real.exp (-ζb * normSq3 (fun i => r i - Rb i)) =
      Real.exp (-ζa * f * normSq3 rab) *
        Real.exp (-zetp * normSq3 (fun i => r i - rp i)) := by
  intro zetp f rab rp
  rw [← Real.exp_add, ← Real.exp_add]
  congr 1
  simp only [normSq3, dot3, zetp, f, rab, rp]
  field_simp [hζ]
  ring

/-- 1D polynomial shift coefficient `alpha[lxb][lxa][ls]` from `cab_to_cxyz` in `grid_ref_collint.h`. -/
def alpha1D (drpa drpb : ℝ) (lxa lxb ls : ℕ) : ℝ :=
  ∑ k ∈ Finset.range (lxa + 1), ∑ l ∈ Finset.range (lxb + 1),
    if (lxa - k) + (lxb - l) = ls then
      (Nat.choose lxa k : ℝ) * (Nat.choose lxb l : ℝ) * drpa ^ k * drpb ^ l
    else 0

/-- 1D binomial re-centering identity used in `cab_to_cxyz`:
    `(x - Ra)^lxa * (x - Rb)^lxb = ∑_{ls = 0}^{lxa + lxb} alpha1D(Rp - Ra, Rp - Rb, lxa, lxb, ls) * (x - Rp)^ls`. -/
theorem binomial_shift_1D (Ra Rb Rp x : ℝ) (lxa lxb : ℕ) :
    (x - Ra) ^ lxa * (x - Rb) ^ lxb =
      ∑ ls ∈ Finset.range (lxa + lxb + 1),
        alpha1D (Rp - Ra) (Rp - Rb) lxa lxb ls * (x - Rp) ^ ls := by
  have ha : (x - Ra) ^ lxa =
      ∑ k ∈ Finset.range (lxa + 1), (Nat.choose lxa k : ℝ) * (Rp - Ra) ^ k * (x - Rp) ^ (lxa - k) := by
    have hsplit : x - Ra = (Rp - Ra) + (x - Rp) := by ring
    rw [hsplit, add_pow]
    apply Finset.sum_congr rfl
    intro k _
    ring
  have hb : (x - Rb) ^ lxb =
      ∑ l ∈ Finset.range (lxb + 1), (Nat.choose lxb l : ℝ) * (Rp - Rb) ^ l * (x - Rp) ^ (lxb - l) := by
    have hsplit : x - Rb = (Rp - Rb) + (x - Rp) := by ring
    rw [hsplit, add_pow]
    apply Finset.sum_congr rfl
    intro l _
    ring
  rw [ha, hb, Finset.sum_mul]
  simp_rw [Finset.mul_sum]
  calc
    ∑ k ∈ Finset.range (lxa + 1), ∑ l ∈ Finset.range (lxb + 1),
        (Nat.choose lxa k : ℝ) * (Rp - Ra) ^ k * (x - Rp) ^ (lxa - k) *
        ((Nat.choose lxb l : ℝ) * (Rp - Rb) ^ l * (x - Rp) ^ (lxb - l))
      = ∑ k ∈ Finset.range (lxa + 1), ∑ l ∈ Finset.range (lxb + 1),
          ∑ ls ∈ Finset.range (lxa + lxb + 1),
            (if (lxa - k) + (lxb - l) = ls then
              (Nat.choose lxa k : ℝ) * (Nat.choose lxb l : ℝ) * (Rp - Ra) ^ k * (Rp - Rb) ^ l
            else 0) * (x - Rp) ^ ls := by
        apply Finset.sum_congr rfl
        intro k hk
        apply Finset.sum_congr rfl
        intro l hl
        have hmem : (lxa - k) + (lxb - l) ∈ Finset.range (lxa + lxb + 1) := by
          simp only [Finset.mem_range] at hk hl ⊢; omega
        rw [Finset.sum_eq_single ((lxa - k) + (lxb - l))]
        · simp only [↓reduceIte, pow_add]; ring
        · intro ls _ hne; simp [hne.symm]
        · intro hnot; exact absurd hmem hnot
    _ = ∑ ls ∈ Finset.range (lxa + lxb + 1),
          alpha1D (Rp - Ra) (Rp - Rb) lxa lxb ls * (x - Rp) ^ ls := by
        simp_rw [Finset.sum_comm (s := Finset.range (lxb + 1))]
        rw [Finset.sum_comm]
        apply Finset.sum_congr rfl
        intro ls _
        unfold alpha1D
        rw [Finset.sum_mul]
        apply Finset.sum_congr rfl
        intro k _
        rw [Finset.sum_mul]

/-- Exact model of `cab_to_cxyz` in `src/grid/ref/grid_ref_collint.h`. -/
def cabToCxyz (la_max lb_max : ℕ) (prefactor : ℝ) (Ra Rb Rp : Fin 3 → ℝ)
    (cab : Orbital → Orbital → ℝ) (p : Orbital) : ℝ :=
  ∑ a ∈ orbitalsLe la_max, ∑ b ∈ orbitalsLe lb_max,
    cab a b *
      (alpha1D (Rp 0 - Ra 0) (Rp 0 - Rb 0) a.lx b.lx p.lx *
       alpha1D (Rp 1 - Ra 1) (Rp 1 - Rb 1) a.ly b.ly p.ly *
       alpha1D (Rp 2 - Ra 2) (Rp 2 - Rb 2) a.lz b.lz p.lz * prefactor)

private theorem alpha1D_eq_zero_of_gt (drpa drpb : ℝ) {lxa lxb ls : ℕ} (h : lxa + lxb < ls) :
    alpha1D drpa drpb lxa lxb ls = 0 := by
  unfold alpha1D
  apply Finset.sum_eq_zero
  intro k _
  apply Finset.sum_eq_zero
  intro l _
  have hne : (lxa - k) + (lxb - l) ≠ ls := by omega
  simp [hne]

/-- **Main correctness theorem for `cab_to_cxyz`**:
    Evaluating `cabToCxyz` at `(r - Rp)` times `exp(-zetp |r - Rp|²)` equals the exact
    textbook primitive Cartesian Gaussian product sum `rscale * ∑_{a,b} cab(a,b) pgf_a(r) pgf_b(r)`. -/
theorem cabToCxyz_correct (la_max lb_max : ℕ) (rscale ζa ζb : ℝ) (hζ : ζa + ζb ≠ 0)
    (Ra Rb r : Fin 3 → ℝ) (cab : Orbital → Orbital → ℝ) :
    let zetp := ζa + ζb
    let f := ζb / zetp
    let rab := fun i => Rb i - Ra i
    let rp := fun i => Ra i + f * rab i
    let prefactor := rscale * Real.exp (-ζa * f * normSq3 rab)
    let cxyz := cabToCxyz la_max lb_max prefactor Ra Rb rp cab
    (∑ p ∈ orbitalsLe (la_max + lb_max),
        cxyz p * monomial3 (fun i => r i - rp i) p) *
        Real.exp (-zetp * normSq3 (fun i => r i - rp i)) =
      rscale * ∑ a ∈ orbitalsLe la_max, ∑ b ∈ orbitalsLe lb_max,
        cab a b * (pgf Ra ζa a r * pgf Rb ζb b r) := by
  intro zetp f rab rp prefactor cxyz
  have hpoly : ∀ a ∈ orbitalsLe la_max, ∀ b ∈ orbitalsLe lb_max,
      ∑ p ∈ orbitalsLe (la_max + lb_max),
        (alpha1D (rp 0 - Ra 0) (rp 0 - Rb 0) a.lx b.lx p.lx *
         alpha1D (rp 1 - Ra 1) (rp 1 - Rb 1) a.ly b.ly p.ly *
         alpha1D (rp 2 - Ra 2) (rp 2 - Rb 2) a.lz b.lz p.lz) *
        monomial3 (fun i => r i - rp i) p =
      monomial3 (fun i => r i - Ra i) a * monomial3 (fun i => r i - Rb i) b := by
    intro a ha b hb
    rw [mem_orbitalsLe] at ha hb
    let box := ((Finset.range (a.lx + b.lx + 1) ×ˢ
      (Finset.range (a.ly + b.ly + 1) ×ˢ Finset.range (a.lz + b.lz + 1))).image
      (fun t => Orbital.mk t.1 t.2.1 t.2.2))
    have hsub : box ⊆ orbitalsLe (la_max + lb_max) := by
      intro p hp
      simp only [box, Finset.mem_image, Finset.mem_product, Finset.mem_range] at hp
      rcases hp with ⟨⟨x, y, z⟩, ⟨hx, hy, hz⟩, rfl⟩
      rw [mem_orbitalsLe]
      unfold Orbital.deg at ha hb ⊢
      dsimp only at hx hy hz ⊢
      omega
    have hzero : ∀ p ∈ orbitalsLe (la_max + lb_max), p ∉ box →
        (alpha1D (rp 0 - Ra 0) (rp 0 - Rb 0) a.lx b.lx p.lx *
         alpha1D (rp 1 - Ra 1) (rp 1 - Rb 1) a.ly b.ly p.ly *
         alpha1D (rp 2 - Ra 2) (rp 2 - Rb 2) a.lz b.lz p.lz) *
        monomial3 (fun i => r i - rp i) p = 0 := by
      intro p _ hnot
      have hgt : a.lx + b.lx < p.lx ∨ a.ly + b.ly < p.ly ∨ a.lz + b.lz < p.lz := by
        by_contra hall
        push Not at hall
        apply hnot
        simp only [box, Finset.mem_image, Finset.mem_product, Finset.mem_range]
        exact ⟨(p.lx, p.ly, p.lz), ⟨by dsimp; omega, by dsimp; omega, by dsimp; omega⟩, rfl⟩
      rcases hgt with h | h | h
      · rw [alpha1D_eq_zero_of_gt _ _ h]; ring
      · rw [alpha1D_eq_zero_of_gt _ _ h]; ring
      · rw [alpha1D_eq_zero_of_gt _ _ h]; ring
    rw [← Finset.sum_subset hsub hzero]
    rw [Finset.sum_image]
    · simp only [Finset.sum_product, monomial3]
      calc
        ∑ x ∈ Finset.range (a.lx + b.lx + 1),
          ∑ y ∈ Finset.range (a.ly + b.ly + 1),
            ∑ z ∈ Finset.range (a.lz + b.lz + 1),
              alpha1D (rp 0 - Ra 0) (rp 0 - Rb 0) a.lx b.lx x *
              alpha1D (rp 1 - Ra 1) (rp 1 - Rb 1) a.ly b.ly y *
              alpha1D (rp 2 - Ra 2) (rp 2 - Rb 2) a.lz b.lz z *
              ((r 0 - rp 0) ^ x * (r 1 - rp 1) ^ y * (r 2 - rp 2) ^ z)
          = (∑ x ∈ Finset.range (a.lx + b.lx + 1),
              alpha1D (rp 0 - Ra 0) (rp 0 - Rb 0) a.lx b.lx x * (r 0 - rp 0) ^ x) *
            ((∑ y ∈ Finset.range (a.ly + b.ly + 1),
              alpha1D (rp 1 - Ra 1) (rp 1 - Rb 1) a.ly b.ly y * (r 1 - rp 1) ^ y) *
            (∑ z ∈ Finset.range (a.lz + b.lz + 1),
              alpha1D (rp 2 - Ra 2) (rp 2 - Rb 2) a.lz b.lz z * (r 2 - rp 2) ^ z)) := by
            rw [Finset.sum_mul]
            apply Finset.sum_congr rfl; intro x _
            rw [Finset.sum_mul, Finset.mul_sum]
            apply Finset.sum_congr rfl; intro y _
            rw [Finset.mul_sum, Finset.mul_sum]
            apply Finset.sum_congr rfl; intro z _
            ring
        _ = ((r 0 - Ra 0) ^ a.lx * (r 0 - Rb 0) ^ b.lx) *
            (((r 1 - Ra 1) ^ a.ly * (r 1 - Rb 1) ^ b.ly) *
            ((r 2 - Ra 2) ^ a.lz * (r 2 - Rb 2) ^ b.lz)) := by
            rw [← binomial_shift_1D, ← binomial_shift_1D, ← binomial_shift_1D]
        _ = _ := by ring
    · intro t₁ _ t₂ _ heq
      rcases t₁ with ⟨x₁, y₁, z₁⟩
      rcases t₂ with ⟨x₂, y₂, z₂⟩
      injection heq with hx hy hz
      exact Prod.ext hx (Prod.ext hy hz)
  -- Expand `cxyz`, swap sums, apply `hpoly` and `gaussian_product_exp`
  have hexp := gaussian_product_exp Ra Rb r ζa ζb hζ
  simp only [cxyz, cabToCxyz, Finset.sum_mul]
  rw [Finset.sum_comm]
  conv_lhs =>
    arg 2; ext a
    rw [Finset.sum_comm]
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro a ha
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro b hb
  have hinner :
      ∑ p ∈ orbitalsLe (la_max + lb_max),
        cab a b *
          (alpha1D (rp 0 - Ra 0) (rp 0 - Rb 0) a.lx b.lx p.lx *
           alpha1D (rp 1 - Ra 1) (rp 1 - Rb 1) a.ly b.ly p.ly *
           alpha1D (rp 2 - Ra 2) (rp 2 - Rb 2) a.lz b.lz p.lz * prefactor) *
          monomial3 (fun i => r i - rp i) p *
          Real.exp (-zetp * normSq3 (fun i => r i - rp i)) =
      cab a b * prefactor * Real.exp (-zetp * normSq3 (fun i => r i - rp i)) *
        ∑ p ∈ orbitalsLe (la_max + lb_max),
          (alpha1D (rp 0 - Ra 0) (rp 0 - Rb 0) a.lx b.lx p.lx *
           alpha1D (rp 1 - Ra 1) (rp 1 - Rb 1) a.ly b.ly p.ly *
           alpha1D (rp 2 - Ra 2) (rp 2 - Rb 2) a.lz b.lz p.lz) *
          monomial3 (fun i => r i - rp i) p := by
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro p _
    ring
  rw [hinner, hpoly a ha b hb, pgf_eq_monomial_exp, pgf_eq_monomial_exp]
  simp only [prefactor, monomial3]
  have hexp' :
      Real.exp (-ζa * ((r 0 - Ra 0) ^ 2 + (r 1 - Ra 1) ^ 2 + (r 2 - Ra 2) ^ 2)) *
        Real.exp (-ζb * ((r 0 - Rb 0) ^ 2 + (r 1 - Rb 1) ^ 2 + (r 2 - Rb 2) ^ 2)) =
      Real.exp (-ζa * f * normSq3 rab) *
        Real.exp (-zetp * normSq3 (fun i => r i - rp i)) := by
    simpa only [normSq3, dot3, pow_two] using hexp
  calc
    cab a b * (rscale * Real.exp (-ζa * f * normSq3 rab)) *
        Real.exp (-zetp * normSq3 (fun i => r i - rp i)) *
        ((r 0 - Ra 0) ^ a.lx * (r 1 - Ra 1) ^ a.ly * (r 2 - Ra 2) ^ a.lz *
         ((r 0 - Rb 0) ^ b.lx * (r 1 - Rb 1) ^ b.ly * (r 2 - Rb 2) ^ b.lz))
      = rscale * (cab a b *
          (((r 0 - Ra 0) ^ a.lx * (r 1 - Ra 1) ^ a.ly * (r 2 - Ra 2) ^ a.lz) *
           ((r 0 - Rb 0) ^ b.lx * (r 1 - Rb 1) ^ b.ly * (r 2 - Rb 2) ^ b.lz) *
           (Real.exp (-ζa * f * normSq3 rab) *
            Real.exp (-zetp * normSq3 (fun i => r i - rp i))))) := by ring
    _ = rscale * (cab a b *
          (((r 0 - Ra 0) ^ a.lx * (r 1 - Ra 1) ^ a.ly * (r 2 - Ra 2) ^ a.lz *
            Real.exp (-ζa * ((r 0 - Ra 0) ^ 2 + (r 1 - Ra 1) ^ 2 + (r 2 - Ra 2) ^ 2))) *
           ((r 0 - Rb 0) ^ b.lx * (r 1 - Rb 1) ^ b.ly * (r 2 - Rb 2) ^ b.lz *
            Real.exp (-ζb * ((r 0 - Rb 0) ^ 2 + (r 1 - Rb 1) ^ 2 + (r 2 - Rb 2) ^ 2))))) := by
        rw [← hexp']; ring

/-! ## 2. Orthorhombic 1D-Staged Contraction (`ortho_*` in `grid_ref_collint.h`) -/

/-- Direct 1D table entry `pol[idir][icoef][ig] = rpg^icoef * exp(-zetp * rpg^2)`
    from our refactored `ortho_cxyz_to_grid`. -/
noncomputable def orthoPol (zetp rpg : ℝ) (icoef : ℕ) : ℝ :=
  rpg ^ icoef * Real.exp (-zetp * rpg ^ 2)

/-- Stage 1: `ortho_cxyz_to_cxy` fixes `k` (`z` displacement `dz`). -/
noncomputable def orthoCxyzToCxy (lp : ℕ) (zetp dz : ℝ) (cxyz : Orbital → ℝ)
    (lxp lyp : ℕ) : ℝ :=
  ∑ lzp ∈ Finset.range (lp - lyp - lxp + 1),
    cxyz ⟨lxp, lyp, lzp⟩ * orthoPol zetp dz lzp

/-- Stage 2: `ortho_cxy_to_cx` fixes `j` (`y` displacement `dy`). -/
noncomputable def orthoCxyToCx (lp : ℕ) (zetp dy : ℝ) (cxy : ℕ → ℕ → ℝ) (lxp : ℕ) : ℝ :=
  ∑ lyp ∈ Finset.range (lp - lxp + 1), cxy lxp lyp * orthoPol zetp dy lyp

/-- Stage 3: `ortho_cx_to_grid` fixes `i` (`x` displacement `dx`). -/
noncomputable def orthoCxToGrid (lp : ℕ) (zetp dx : ℝ) (cx : ℕ → ℝ) : ℝ :=
  ∑ lxp ∈ Finset.range (lp + 1), cx lxp * orthoPol zetp dx lxp

/-- **Orthorhombic staged contraction theorem**:
    The 3-stage contraction `ortho_cxyz_to_cxy → ortho_cxy_to_cx → ortho_cx_to_grid`
    equals the direct 3D polynomial × Gaussian sum `∑_{deg p ≤ lp} cxyz(p) Δr^p exp(-zetp |Δr|²)`. -/
theorem ortho_staged_eq_direct (lp : ℕ) (zetp : ℝ) (dr : Fin 3 → ℝ) (cxyz : Orbital → ℝ) :
    orthoCxToGrid lp zetp (dr 0)
      (orthoCxyToCx lp zetp (dr 1)
        (orthoCxyzToCxy lp zetp (dr 2) cxyz)) =
    (∑ p ∈ orbitalsLe lp, cxyz p * monomial3 dr p) * Real.exp (-zetp * normSq3 dr) := by
  have hpol_prod : ∀ lx ly lz : ℕ,
      orthoPol zetp (dr 0) lx * orthoPol zetp (dr 1) ly * orthoPol zetp (dr 2) lz =
      monomial3 dr ⟨lx, ly, lz⟩ * Real.exp (-zetp * normSq3 dr) := by
    intro lx ly lz
    unfold orthoPol monomial3 normSq3 dot3
    have hexp :
        Real.exp (-zetp * dr 0 ^ 2) * Real.exp (-zetp * dr 1 ^ 2) * Real.exp (-zetp * dr 2 ^ 2) =
        Real.exp (-zetp * (dr 0 * dr 0 + dr 1 * dr 1 + dr 2 * dr 2)) := by
      rw [← Real.exp_add, ← Real.exp_add]; congr 1; ring
    calc
      dr 0 ^ lx * Real.exp (-zetp * dr 0 ^ 2) *
          (dr 1 ^ ly * Real.exp (-zetp * dr 1 ^ 2)) *
          (dr 2 ^ lz * Real.exp (-zetp * dr 2 ^ 2))
        = (dr 0 ^ lx * dr 1 ^ ly * dr 2 ^ lz) *
          (Real.exp (-zetp * dr 0 ^ 2) * Real.exp (-zetp * dr 1 ^ 2) * Real.exp (-zetp * dr 2 ^ 2)) := by ring
      _ = _ := by rw [hexp]
  unfold orthoCxToGrid orthoCxyToCx orthoCxyzToCxy
  simp_rw [Finset.sum_mul]
  -- Convert the `(lx, ly, lz)` nested sum to `orbitalsLe lp` via a bijection
  let T := (Finset.range (lp + 1)).sigma fun lx =>
    (Finset.range (lp - lx + 1)).sigma fun ly =>
      Finset.range (lp - ly - lx + 1)
  have hT :
      ∑ lx ∈ Finset.range (lp + 1),
        ∑ ly ∈ Finset.range (lp - lx + 1),
          ∑ lz ∈ Finset.range (lp - ly - lx + 1),
            cxyz ⟨lx, ly, lz⟩ * orthoPol zetp (dr 2) lz *
              orthoPol zetp (dr 1) ly * orthoPol zetp (dr 0) lx =
      ∑ t ∈ T,
        cxyz ⟨t.1, t.2.1, t.2.2⟩ *
          (orthoPol zetp (dr 0) t.1 * orthoPol zetp (dr 1) t.2.1 * orthoPol zetp (dr 2) t.2.2) := by
    simp only [T, Finset.sum_sigma']
    apply Finset.sum_congr rfl; intro t _; ring
  rw [hT]
  apply Finset.sum_nbij' (fun t => Orbital.mk t.1 t.2.1 t.2.2)
    (fun p => (⟨p.lx, ⟨p.ly, p.lz⟩⟩ : (_ : ℕ) × (_ : ℕ) × ℕ))
  · intro t ht
    simp only [T, Finset.mem_sigma, Finset.mem_range] at ht
    rw [mem_orbitalsLe]; unfold Orbital.deg; dsimp only; omega
  · intro p hp
    rw [mem_orbitalsLe] at hp
    simp only [T, Finset.mem_sigma, Finset.mem_range]
    unfold Orbital.deg at hp; omega
  · intro t _
    rcases t with ⟨x, ⟨y, z⟩⟩; rfl
  · intro _ _; rfl
  · intro t _
    rw [hpol_prod]
    ring

/-! ## 3. General-Cell Iterative Lattice Transform (`general_cxyz_to_cijk`) -/

/-- Exact model of `poly_mul_linear_form` in our refactored `grid_ref_collint.h`:
    multiplies a homogeneous polynomial of degree `deg` in `(u, v, w)` by `(h0 * u + h1 * v + h2 * w)`. -/
def polyMulLinearForm (deg : ℕ) (h0 h1 h2 : ℝ) (src : Orbital → ℝ) (q : Orbital) : ℝ :=
  ∑ s ∈ orbitalsEq deg,
    ((if q = s.up 0 then h0 * src s else 0) +
     (if q = s.up 1 then h1 * src s else 0) +
     (if q = s.up 2 then h2 * src s else 0))

/-- Evaluating `polyMulLinearForm` at `(u, v, w)` multiplies the polynomial's value by
    `(h0 * u + h1 * v + h2 * w)`. -/
theorem polyMulLinearForm_eval (deg : ℕ) (h0 h1 h2 : ℝ) (src : Orbital → ℝ) (d : Fin 3 → ℝ) :
    ∑ q ∈ orbitalsEq (deg + 1), polyMulLinearForm deg h0 h1 h2 src q * monomial3 d q =
      (h0 * d 0 + h1 * d 1 + h2 * d 2) * ∑ s ∈ orbitalsEq deg, src s * monomial3 d s := by
  unfold polyMulLinearForm
  simp_rw [Finset.sum_mul]
  rw [Finset.sum_comm, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro s hs
  rw [mem_orbitalsEq] at hs
  have hmem : ∀ i : Fin 3, s.up i ∈ orbitalsEq (deg + 1) := by
    intro i; rw [mem_orbitalsEq, Orbital.deg_up, hs]
  have hsum_i : ∀ (i : Fin 3) (c : ℝ),
      ∑ q ∈ orbitalsEq (deg + 1), (if q = s.up i then c * src s else 0) * monomial3 d q =
      c * src s * monomial3 d (s.up i) := by
    intro i c
    rw [Finset.sum_eq_single (s.up i)]
    · simp
    · intro q _ hne; simp [hne]
    · intro hnot; exact absurd (hmem i) hnot
  have hsplit :
      ∑ q ∈ orbitalsEq (deg + 1),
        ((if q = s.up 0 then h0 * src s else 0) +
         (if q = s.up 1 then h1 * src s else 0) +
         (if q = s.up 2 then h2 * src s else 0)) * monomial3 d q =
      (∑ q ∈ orbitalsEq (deg + 1), (if q = s.up 0 then h0 * src s else 0) * monomial3 d q) +
      (∑ q ∈ orbitalsEq (deg + 1), (if q = s.up 1 then h1 * src s else 0) * monomial3 d q) +
      (∑ q ∈ orbitalsEq (deg + 1), (if q = s.up 2 then h2 * src s else 0) * monomial3 d q) := by
    simp only [add_mul, Finset.sum_add_distrib]
  rw [hsplit, hsum_i 0 h0, hsum_i 1 h1, hsum_i 2 h2]
  simp only [monomial3, Orbital.up, pow_succ]
  ring

/-- Iterated linear-form expansion of a single Cartesian monomial `x^lx * y^ly * z^lz`
    into lattice monomials `u^il * v^jl * w^kl`, matching the nested `poly_z` / `poly_yz` /
    `poly_xyz` loops of `general_cxyz_to_cijk`. -/
def expandMonomial (dh : Fin 3 → Fin 3 → ℝ) : ℕ → ℕ → ℕ → (Orbital → ℝ)
  | 0, 0, 0 => fun q => if q = ⟨0, 0, 0⟩ then 1 else 0
  | 0, 0, lz + 1 => polyMulLinearForm lz (dh 0 2) (dh 1 2) (dh 2 2) (expandMonomial dh 0 0 lz)
  | 0, ly + 1, lz => polyMulLinearForm (lz + ly) (dh 0 1) (dh 1 1) (dh 2 1) (expandMonomial dh 0 ly lz)
  | lx + 1, ly, lz => polyMulLinearForm (lx + ly + lz) (dh 0 0) (dh 1 0) (dh 2 0) (expandMonomial dh lx ly lz)

/-- Cartesian vector `r = d_0 * dh[0,:] + d_1 * dh[1,:] + d_2 * dh[2,:]`. -/
def latticeToCart (dh : Fin 3 → Fin 3 → ℝ) (d : Fin 3 → ℝ) : Fin 3 → ℝ :=
  fun coord => d 0 * dh 0 coord + d 1 * dh 1 coord + d 2 * dh 2 coord

/-- `expandMonomial dh lx ly lz` evaluates to `(H d)_0^lx * (H d)_1^ly * (H d)_2^lz`. -/
theorem expandMonomial_eval (dh : Fin 3 → Fin 3 → ℝ) (d : Fin 3 → ℝ) (lx ly lz : ℕ) :
    ∑ q ∈ orbitalsEq (lx + ly + lz), expandMonomial dh lx ly lz q * monomial3 d q =
      monomial3 (latticeToCart dh d) ⟨lx, ly, lz⟩ := by
  induction lx with
  | zero =>
    induction ly with
    | zero =>
      induction lz with
      | zero =>
        simp only [Nat.zero_add, expandMonomial]
        have hmem : (⟨0, 0, 0⟩ : Orbital) ∈ orbitalsEq 0 := by rw [mem_orbitalsEq]; rfl
        rw [Finset.sum_eq_single ⟨0, 0, 0⟩]
        · simp [monomial3]
        · intro q _ hne; simp [hne]
        · intro hnot; exact absurd hmem hnot
      | succ kz ihz =>
        simp only [Nat.zero_add, expandMonomial]
        rw [polyMulLinearForm_eval]
        simp only [Nat.zero_add] at ihz
        rw [ihz]
        simp only [monomial3, latticeToCart, pow_succ]
        ring
    | succ ky ihy =>
      have hdeg : 0 + (ky + 1) + lz = (lz + ky) + 1 := by omega
      rw [hdeg]
      simp only [expandMonomial]
      rw [polyMulLinearForm_eval]
      have hdeg' : lz + ky = 0 + ky + lz := by omega
      rw [hdeg', ihy]
      simp only [monomial3, latticeToCart, pow_succ]
      ring
  | succ kx ihx =>
    have hdeg : kx + 1 + ly + lz = (kx + ly + lz) + 1 := by omega
    rw [hdeg]
    simp only [expandMonomial]
    rw [polyMulLinearForm_eval, ihx]
    simp only [monomial3, latticeToCart, pow_succ]
    ring

/-- Exact model of `general_cxyz_to_cijk` in our refactored `grid_ref_collint.h`. -/
def generalCxyzToCijk (lp : ℕ) (dh : Fin 3 → Fin 3 → ℝ) (cxyz : Orbital → ℝ) (q : Orbital) : ℝ :=
  ∑ p ∈ orbitalsLe lp,
    if p.deg = q.deg then cxyz p * expandMonomial dh p.lx p.ly p.lz q else 0

/-- **Main correctness theorem for `general_cxyz_to_cijk`**:
    Evaluating `cijk` on lattice displacement `d = (i - gp_0, j - gp_1, k - gp_2)` equals
    evaluating `cxyz` on Cartesian displacement `H d`. -/
theorem generalCxyzToCijk_eval (lp : ℕ) (dh : Fin 3 → Fin 3 → ℝ) (cxyz : Orbital → ℝ)
    (d : Fin 3 → ℝ) :
    ∑ q ∈ orbitalsLe lp, generalCxyzToCijk lp dh cxyz q * monomial3 d q =
      ∑ p ∈ orbitalsLe lp, cxyz p * monomial3 (latticeToCart dh d) p := by
  unfold generalCxyzToCijk
  simp_rw [Finset.sum_mul]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro p hp
  rw [mem_orbitalsLe] at hp
  have hsub : orbitalsEq p.deg ⊆ orbitalsLe lp := by
    intro q hq; rw [mem_orbitalsEq] at hq; rw [mem_orbitalsLe]; omega
  rw [← Finset.sum_subset hsub]
  · have hinner :
        ∑ q ∈ orbitalsEq p.deg,
          (if p.deg = q.deg then cxyz p * expandMonomial dh p.lx p.ly p.lz q else 0) *
            monomial3 d q =
        cxyz p * ∑ q ∈ orbitalsEq (p.lx + p.ly + p.lz),
          expandMonomial dh p.lx p.ly p.lz q * monomial3 d q := by
      rw [Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro q hq
      rw [mem_orbitalsEq] at hq
      simp only [hq.symm, ↓reduceIte]
      ring
    rw [hinner, expandMonomial_eval]
  · intro q _ hnot
    rw [mem_orbitalsEq] at hnot
    have hne : p.deg ≠ q.deg := fun h => hnot h.symm
    simp [hne]

/-! ## 4. Mathieu's 2D-Table Factorization, `exp_table_num_squarings`, and General Contraction -/

/-- **Mathieu's 2D-table Gaussian factorization with `2^n` squarings** (`grid_ref_collint.h`):
    For `a = di * h0`, `b = dj * h1`, `c = dk * h2`, and `zetp_tab = zetp / 2^n`:
    `(exp(-zetp_tab (a·a + 2 a·b)) * exp(-zetp_tab (b·b + 2 b·c)) * exp(-zetp_tab (c·c + 2 c·a)))^(2^n)
     = exp(-zetp |a + b + c|²)`. -/
theorem mathieu_exp_factorization (a b c : Fin 3 → ℝ) (zetp : ℝ) (n : ℕ) :
    let zetp_tab := zetp / (2 : ℝ) ^ n
    let e_ab := Real.exp (-zetp_tab * (dot3 a a + 2 * dot3 a b))
    let e_bc := Real.exp (-zetp_tab * (dot3 b b + 2 * dot3 b c))
    let e_ca := Real.exp (-zetp_tab * (dot3 c c + 2 * dot3 c a))
    (e_ab * e_bc * e_ca) ^ (2 ^ n) =
      Real.exp (-zetp * normSq3 (fun i => a i + b i + c i)) := by
  intro zetp_tab e_ab e_bc e_ca
  simp only [e_ab, e_bc, e_ca]
  rw [← Real.exp_add, ← Real.exp_add, ← Real.exp_natCast_mul]
  congr 1
  simp only [zetp_tab, normSq3, dot3]
  have h2n : (2 : ℝ) ^ n ≠ 0 := by positivity
  push_cast
  field_simp [h2n]
  ring

/-- **Overflow-safety theorem for `exp_table_num_squarings`** (`src/grid/common/grid_common.h`):
    If `|di| ≤ D_i`, `|dj| ≤ D_j`, `zetp ≥ 0`, and `n` is chosen so that
    `zetp * (max(h_ii D_i², h_jj D_j²) + 2 |h_ij| D_i D_j) / 2^n ≤ 230`,
    then every entry's exponent in `general_fill_exp_table` satisfies `|exponent| ≤ 230`
    (so `exp(exponent) ∈ [exp(-230), exp(230)] ⊂ [1e-100, 1e100]`, never overflowing `double`). -/
theorem exp_table_exponent_bound (zetp di dj Di Dj h_ii h_jj h_ij : ℝ) (n : ℕ)
    (hζ : 0 ≤ zetp) (hii : 0 ≤ h_ii) (hdi : |di| ≤ Di) (hdj : |dj| ≤ Dj)
    (hbound : zetp * (max (h_ii * Di ^ 2) (h_jj * Dj ^ 2) + 2 * |h_ij| * Di * Dj) / (2 : ℝ) ^ n ≤ 230) :
    |-(zetp / (2 : ℝ) ^ n) * (di * di * h_ii + 2 * di * dj * h_ij)| ≤ 230 := by
  have h2n : (0 : ℝ) < (2 : ℝ) ^ n := by positivity
  have hDi : 0 ≤ Di := le_trans (abs_nonneg di) hdi
  have hDj : 0 ≤ Dj := le_trans (abs_nonneg dj) hdj
  have hsq : di * di * h_ii ≤ h_ii * Di ^ 2 := by
    have h1 : di ^ 2 ≤ Di ^ 2 := sq_le_sq.mpr (by rw [abs_of_nonneg hDi]; exact hdi)
    nlinarith
  have hsq_nonneg : 0 ≤ di * di * h_ii := mul_nonneg (mul_self_nonneg di) hii
  have hcross : |2 * di * dj * h_ij| ≤ 2 * |h_ij| * Di * Dj := by
    have h1 : |2 * di * dj * h_ij| = 2 * |h_ij| * |di| * |dj| := by
      rw [abs_mul, abs_mul, abs_mul, abs_of_nonneg (by norm_num : (0 : ℝ) ≤ 2)]
      ring
    rw [h1]
    have h2 : |di| * |dj| ≤ Di * Dj := mul_le_mul hdi hdj (abs_nonneg dj) hDi
    have h3 : 0 ≤ 2 * |h_ij| := by positivity
    nlinarith
  have hsum : |di * di * h_ii + 2 * di * dj * h_ij| ≤
      max (h_ii * Di ^ 2) (h_jj * Dj ^ 2) + 2 * |h_ij| * Di * Dj := by
    calc
      |di * di * h_ii + 2 * di * dj * h_ij|
        ≤ |di * di * h_ii| + |2 * di * dj * h_ij| := abs_add_le _ _
      _ = di * di * h_ii + |2 * di * dj * h_ij| := by rw [abs_of_nonneg hsq_nonneg]
      _ ≤ h_ii * Di ^ 2 + 2 * |h_ij| * Di * Dj := by linarith
      _ ≤ max (h_ii * Di ^ 2) (h_jj * Dj ^ 2) + 2 * |h_ij| * Di * Dj := by
          linarith [le_max_left (h_ii * Di ^ 2) (h_jj * Dj ^ 2)]
  rw [abs_mul, abs_neg, abs_of_nonneg (div_nonneg hζ (le_of_lt h2n))]
  calc
    zetp / (2 : ℝ) ^ n * |di * di * h_ii + 2 * di * dj * h_ij|
      ≤ zetp / (2 : ℝ) ^ n * (max (h_ii * Di ^ 2) (h_jj * Dj ^ 2) + 2 * |h_ij| * Di * Dj) := by
        exact mul_le_mul_of_nonneg_left hsum (div_nonneg hζ (le_of_lt h2n))
    _ = zetp * (max (h_ii * Di ^ 2) (h_jj * Dj ^ 2) + 2 * |h_ij| * Di * Dj) / (2 : ℝ) ^ n := by
        ring
    _ ≤ 230 := hbound

/-- Stage 1 of general contraction: `general_cijk_to_cij` fixes `dk`. -/
def generalCijkToCij (lp : ℕ) (dk : ℝ) (cijk : Orbital → ℝ) (il jl : ℕ) : ℝ :=
  ∑ kl ∈ Finset.range (lp - jl - il + 1), cijk ⟨il, jl, kl⟩ * dk ^ kl

/-- Stage 2 of general contraction: `general_cij_to_ci` fixes `dj`. -/
def generalCijToCi (lp : ℕ) (dj : ℝ) (cij : ℕ → ℕ → ℝ) (il : ℕ) : ℝ :=
  ∑ jl ∈ Finset.range (lp - il + 1), cij il jl * dj ^ jl

/-- Stage 3 of general contraction: `general_ci_to_grid` fixes `di` and multiplies by `gaussian`. -/
def generalCiToGrid (lp : ℕ) (di gaussian : ℝ) (ci : ℕ → ℝ) : ℝ :=
  ∑ il ∈ Finset.range (lp + 1), ci il * (gaussian * di ^ il)

/-- **General-cell staged contraction theorem**:
    Composing `generalCxyzToCijk` with `generalCijkToCij → generalCijToCi → generalCiToGrid`
    and Mathieu's 2D-table Gaussian equals the direct 3D Cartesian polynomial × Gaussian sum! -/
theorem general_staged_eq_direct (lp : ℕ) (zetp : ℝ) (n : ℕ) (dh : Fin 3 → Fin 3 → ℝ)
    (d : Fin 3 → ℝ) (cxyz : Orbital → ℝ) :
    let a := fun coord => d 0 * dh 0 coord
    let b := fun coord => d 1 * dh 1 coord
    let c := fun coord => d 2 * dh 2 coord
    let zetp_tab := zetp / (2 : ℝ) ^ n
    let gaussian :=
      (Real.exp (-zetp_tab * (dot3 a a + 2 * dot3 a b)) *
       Real.exp (-zetp_tab * (dot3 b b + 2 * dot3 b c)) *
       Real.exp (-zetp_tab * (dot3 c c + 2 * dot3 c a))) ^ (2 ^ n)
    let cijk := generalCxyzToCijk lp dh cxyz
    generalCiToGrid lp (d 0) gaussian
      (generalCijToCi lp (d 1)
        (generalCijkToCij lp (d 2) cijk)) =
    (∑ p ∈ orbitalsLe lp, cxyz p * monomial3 (latticeToCart dh d) p) *
      Real.exp (-zetp * normSq3 (latticeToCart dh d)) := by
  intro a b c zetp_tab gaussian cijk
  have hgauss : gaussian = Real.exp (-zetp * normSq3 (latticeToCart dh d)) :=
    mathieu_exp_factorization a b c zetp n
  rw [hgauss]
  -- First show the 3-stage contraction equals `(∑ q ∈ orbitalsLe lp, cijk q * monomial3 d q) * exp(...)`
  have hstage :
      generalCiToGrid lp (d 0) (Real.exp (-zetp * normSq3 (latticeToCart dh d)))
        (generalCijToCi lp (d 1) (generalCijkToCij lp (d 2) cijk)) =
      (∑ q ∈ orbitalsLe lp, cijk q * monomial3 d q) *
        Real.exp (-zetp * normSq3 (latticeToCart dh d)) := by
    unfold generalCiToGrid generalCijToCi generalCijkToCij
    simp_rw [Finset.sum_mul]
    let T := (Finset.range (lp + 1)).sigma fun il =>
      (Finset.range (lp - il + 1)).sigma fun jl =>
        Finset.range (lp - jl - il + 1)
    have hT :
        ∑ il ∈ Finset.range (lp + 1),
          ∑ jl ∈ Finset.range (lp - il + 1),
            ∑ kl ∈ Finset.range (lp - jl - il + 1),
              cijk ⟨il, jl, kl⟩ * d 2 ^ kl * d 1 ^ jl *
                (Real.exp (-zetp * normSq3 (latticeToCart dh d)) * d 0 ^ il) =
        ∑ t ∈ T,
          cijk ⟨t.1, t.2.1, t.2.2⟩ * monomial3 d ⟨t.1, t.2.1, t.2.2⟩ *
            Real.exp (-zetp * normSq3 (latticeToCart dh d)) := by
      simp only [T, Finset.sum_sigma', monomial3]
      apply Finset.sum_congr rfl; intro t _; ring
    rw [hT]
    apply Finset.sum_nbij' (fun t => Orbital.mk t.1 t.2.1 t.2.2)
      (fun q => (⟨q.lx, ⟨q.ly, q.lz⟩⟩ : (_ : ℕ) × (_ : ℕ) × ℕ))
    · intro t ht
      simp only [T, Finset.mem_sigma, Finset.mem_range] at ht
      rw [mem_orbitalsLe]; unfold Orbital.deg; dsimp only; omega
    · intro q hq
      rw [mem_orbitalsLe] at hq
      simp only [T, Finset.mem_sigma, Finset.mem_range]
      unfold Orbital.deg at hq; omega
    · intro t _
      rcases t with ⟨x, ⟨y, z⟩⟩; rfl
    · intro _ _; rfl
    · intro _ _; rfl
  rw [hstage, generalCxyzToCijk_eval]

/-! ## 5. Exact Collocate–Integrate Adjointness -/

/-- Collocate operator on a finite set of active cube points `pts`, accumulating into
    a periodic grid `G` via `gridIdx : α → G` with per-point basis evaluation `basis`. -/
def collocateLinear {α G I : Type*} [DecidableEq G]
    (pts : Finset α) (basisIdx : Finset I)
    (gridIdx : α → G) (basis : I → α → ℝ)
    (coeff : I → ℝ) (g : G) : ℝ :=
  ∑ x ∈ pts, if gridIdx x = g then ∑ i ∈ basisIdx, coeff i * basis i x else 0

/-- Integrate operator (dual of `collocateLinear`) on the same active cube points `pts`. -/
def integrateLinear {α G I : Type*}
    (pts : Finset α) (gridIdx : α → G) (basis : I → α → ℝ)
    (grid : G → ℝ) (i : I) : ℝ :=
  ∑ x ∈ pts, grid (gridIdx x) * basis i x

/-- **Exact Collocate–Integrate Adjointness Theorem**:
    For any finite set of active grid points `pts` (orthorhombic or general), any periodic
    mapping `gridIdx : pts → grid` (even with wrap-around / aliasing!), any basis `basis`
    (e.g., `pgf_a * pgf_b`), and any potential `V`:
    `⟨collocate(C), V⟩_grid = ⟨C, integrate(V)⟩_basis`. -/
theorem collocate_integrate_adjoint {α G I : Type*} [DecidableEq G]
    (pts : Finset α) (gridPts : Finset G) (basisIdx : Finset I)
    (gridIdx : α → G) (hmap : ∀ x ∈ pts, gridIdx x ∈ gridPts)
    (basis : I → α → ℝ) (coeff : I → ℝ) (V : G → ℝ) :
    ∑ g ∈ gridPts, collocateLinear pts basisIdx gridIdx basis coeff g * V g =
      ∑ i ∈ basisIdx, coeff i * integrateLinear pts gridIdx basis V i := by
  unfold collocateLinear integrateLinear
  simp_rw [Finset.sum_mul]
  rw [Finset.sum_comm]
  have hcollapse :
      ∑ x ∈ pts, ∑ g ∈ gridPts,
        (if gridIdx x = g then ∑ i ∈ basisIdx, coeff i * basis i x else 0) * V g =
      ∑ x ∈ pts, (∑ i ∈ basisIdx, coeff i * basis i x) * V (gridIdx x) := by
    apply Finset.sum_congr rfl
    intro x hx
    rw [Finset.sum_eq_single (gridIdx x)]
    · simp
    · intro g _ hne; simp [hne.symm]
    · intro hnot; exact absurd (hmap x hx) hnot
  rw [hcollapse]
  simp_rw [Finset.sum_mul]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro i _
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro x _
  ring

/-! ## 6. Direct OpenMP Parallel Grid Reduction (`grid_ref_task_list.c`) -/

/-- Exact model of the refactored direct parallel grid reduction in `collocate_one_grid_level`:
    each thread `t ∈ Fin nthreads` holds `threadLocal t i`, and the output grid is
    `grid[i] = ∑ t, threadLocal t i`. -/
def ompDirectReduction (nthreads : ℕ) (threadLocal : Fin nthreads → ℕ → ℝ) (i : ℕ) : ℝ :=
  ∑ t : Fin nthreads, threadLocal t i

/-- If tasks are partitioned across threads by an assignment `owner : Fin ntasks → Fin nthreads`
    so that each thread accumulates its own tasks into `threadLocal t`, then `ompDirectReduction`
    equals the sequential sum over all tasks! -/
theorem ompDirectReduction_eq_sequential (nthreads ntasks : ℕ)
    (owner : Fin ntasks → Fin nthreads) (taskGrid : Fin ntasks → ℕ → ℝ) (i : ℕ) :
    let threadLocal := fun t j => ∑ k : Fin ntasks, if owner k = t then taskGrid k j else 0
    ompDirectReduction nthreads threadLocal i = ∑ k : Fin ntasks, taskGrid k i := by
  intro threadLocal
  unfold ompDirectReduction
  simp only [threadLocal]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro k _
  rw [Finset.sum_eq_single (owner k)]
  · simp
  · intro t _ hne; simp [hne.symm]
  · intro hnot; exact absurd (Finset.mem_univ _) hnot

end CP2K.Grid
