/-
  CP2K: A general program to perform molecular dynamics simulations
  Copyright 2000-2026 CP2K developers group <https://cp2k.org>

  SPDX-License-Identifier: BSD-3-Clause
-/
import Mathlib.Basic.Real.Basic
import Mathlib.Tactic

/-!
# Exact-Real Model of AVX2/FMA Intrinsics Used in `src/grid/cpu`

Models the small subset of `<immintrin.h>` 256-bit double-precision intrinsics
(`__m256d`) used by `ortho_cx_to_grid_avx2` in `src/grid/cpu/grid_cpu_collint.h`.
-/

namespace CP2K.Grid.Avx2

/-- 256-bit vector of 4 `double`s modeled over exact `ℝ`: `(lane0, lane1, lane2, lane3)`. -/
abbrev Vec4d := ℝ × ℝ × ℝ × ℝ

def mm256_setzero_pd : Vec4d := (0, 0, 0, 0)

def mm256_set1_pd (x : ℝ) : Vec4d := (x, x, x, x)

def mm256_set_pd (e3 e2 e1 e0 : ℝ) : Vec4d := (e0, e1, e2, e3)

def mm256_add_pd (a b : Vec4d) : Vec4d :=
  (a.1 + b.1, a.2.1 + b.2.1, a.2.2.1 + b.2.2.1, a.2.2.2 + b.2.2.2)

def mm256_sub_pd (a b : Vec4d) : Vec4d :=
  (a.1 - b.1, a.2.1 - b.2.1, a.2.2.1 - b.2.2.1, a.2.2.2 - b.2.2.2)

def mm256_mul_pd (a b : Vec4d) : Vec4d :=
  (a.1 * b.1, a.2.1 * b.2.1, a.2.2.1 * b.2.2.1, a.2.2.2 * b.2.2.2)

def mm256_fmadd_pd (a b c : Vec4d) : Vec4d :=
  mm256_add_pd (mm256_mul_pd a b) c

/-- `_mm256_hadd_pd(a, b)`: horizontal adjacent pair sums within each 128-bit lane:
    `[a0+a1, b0+b1, a2+a3, b2+b3]`. -/
def mm256_hadd_pd (a b : Vec4d) : Vec4d :=
  (a.1 + a.2.1, b.1 + b.2.1, a.2.2.1 + a.2.2.2, b.2.2.1 + b.2.2.2)

/-- Helper selecting a 128-bit half from `(a, b)` according to Intel's 2-bit selector. -/
def selectHalf128 (a b : Vec4d) (sel : ℕ) : ℝ × ℝ :=
  match sel % 4 with
  | 0 => (a.1, a.2.1)
  | 1 => (a.2.2.1, a.2.2.2)
  | 2 => (b.1, b.2.1)
  | _ => (b.2.2.1, b.2.2.2)

/-- `_mm256_permute2f128_pd(a, b, imm8)`: selects low 128-bit half via `imm8[1:0]`
    and high 128-bit half via `imm8[5:4]`. For `imm8 = 0x21`, yields `[a2, a3, b0, b1]`. -/
def mm256_permute2f128_pd (a b : Vec4d) (imm8 : ℕ) : Vec4d :=
  let lo := selectHalf128 a b (imm8 % 4)
  let hi := selectHalf128 a b ((imm8 / 16) % 4)
  (lo.1, lo.2, hi.1, hi.2)

/-- `_mm256_blend_pd(a, b, imm8)`: per-lane blend using bits 0..3 of `imm8`. -/
def mm256_blend_pd (a b : Vec4d) (imm8 : ℕ) : Vec4d :=
  (if (imm8 / 1) % 2 = 1 then b.1 else a.1,
   if (imm8 / 2) % 2 = 1 then b.2.1 else a.2.1,
   if (imm8 / 4) % 2 = 1 then b.2.2.1 else a.2.2.1,
   if (imm8 / 8) % 2 = 1 then b.2.2.2 else a.2.2.2)

/-- `_mm256_loadu_pd(&arr[base])`: loads 4 contiguous elements starting at `base`. -/
def mm256_loadu_pd (arr : ℕ → ℝ) (base : ℕ) : Vec4d :=
  (arr base, arr (base + 1), arr (base + 2), arr (base + 3))

/-- `_mm256_storeu_pd(&arr[base], v)`: stores 4 contiguous elements starting at `base`. -/
def mm256_storeu_pd (arr : ℕ → ℝ) (base : ℕ) (v : Vec4d) : ℕ → ℝ :=
  fun k =>
    if k = base then v.1
    else if k = base + 1 then v.2.1
    else if k = base + 2 then v.2.2.1
    else if k = base + 3 then v.2.2.2
    else arr k

/-- Scalar add-in-place `arr[idx] += val`. -/
def addAt (arr : ℕ → ℝ) (idx : ℕ) (val : ℝ) : ℕ → ℝ :=
  fun k => if k = idx then arr k + val else arr k

/-- Flat-sum form of `addAt`, allowing `ring` to commute arbitrary aliased updates without case splitting. -/
theorem addAt_eval (arr : ℕ → ℝ) (idx : ℕ) (val : ℝ) (k : ℕ) :
    addAt arr idx val k = arr k + if k = idx then val else 0 := by
  simp only [addAt]
  split_ifs <;> ring

/-- Key aliasing-safe lemma: `_mm256_storeu_pd(p, _mm256_add_pd(_mm256_loadu_pd(p), v))`
    equals adding each of the 4 lanes of `v` into `base + 0..3`. -/
theorem storeu_add_loadu_eq_addAt (arr : ℕ → ℝ) (base : ℕ) (v : Vec4d) :
    mm256_storeu_pd arr base (mm256_add_pd (mm256_loadu_pd arr base) v) =
      addAt (addAt (addAt (addAt arr base v.1) (base + 1) v.2.1) (base + 2) v.2.2.1)
        (base + 3) v.2.2.2 := by
  funext k
  simp only [mm256_storeu_pd, mm256_add_pd, mm256_loadu_pd, addAt]
  by_cases h0 : k = base
  · subst h0; simp
  · by_cases h1 : k = base + 1
    · subst h1; simp
    · by_cases h2 : k = base + 2
      · subst h2; simp
      · by_cases h3 : k = base + 3
        · subst h3; simp
        · simp [h0, h1, h2, h3]

/-- Order of two `addAt` updates commutes even when `i = j` (arbitrary aliasing!). -/
theorem addAt_comm (arr : ℕ → ℝ) (i j : ℕ) (x y : ℝ) :
    addAt (addAt arr i x) j y = addAt (addAt arr j y) i x := by
  funext k
  simp only [addAt]
  split_ifs <;> ring

end CP2K.Grid.Avx2
