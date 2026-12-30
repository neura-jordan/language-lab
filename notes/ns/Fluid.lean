import Mathlib.Analysis.ODE.Gronwall
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- These are real-variable reductions, conditional on the indicated analytic bounds.
   There is no formalization of existence or PDE estimates in this file. -/
namespace Fluid
variable {m : ℝ → ℝ}

theorem input_bound (r N : ℝ) (hr : 0 < r) (hN : 0 < N)
    (pos : ∀ x, 0 < x → 0 < m x)
    (mono : ∀ x y, 0 < x → x ≤ y → m x ≤ m y)
    (loss : ∀ x y, 0 < x → x ≤ y → x * m y ≤ y * m x) :
    m r ≤ m N * (1 + r^2/N^2) := by
  have p := pos N hN
  by_cases a : r ≤ N
  · have b : 0 ≤ m N * (r^2/N^2) := by positivity
    nlinarith [mono r N hr a]
  · have b := le_of_not_ge a
    have c : m r * N^2 ≤ m N * r^2 := by
      calc
        _ = N * (N * m r) := by ring
        _ ≤ N * (r * m N) := mul_le_mul_of_nonneg_left (loss N r hN b) hN.le
        _ ≤ r * (r * m N) := mul_le_mul_of_nonneg_right b (by positivity)
        _ = _ := by ring
    have e := (le_div_iff₀ (show 0 < N^2 by positivity)).2 c
    rw [mul_add,mul_one,← mul_div_assoc]
    exact e.trans (le_add_of_nonneg_left p.le)

theorem shift_bound (r K w : ℝ) (hr : 0 < r) (hK : 0 < K)
    (freq : |w| ≤ r / K)
    (pos : ∀ x, 0 < x → 0 < m x)
    (mono : ∀ x y, 0 < x → x ≤ y → m x ≤ m y)
    (loss : ∀ x y, 0 < x → x ≤ y → x * m y ≤ y * m x) :
    4 * Real.sin (w/2)^2 ≤ 4 * m r / m K := by
  have p := pos K hK
  by_cases a : r ≤ K
  · have c : |Real.sin (w/2)| ≤ r / K / 2 := by
      refine (Real.abs_sin_le_abs).trans ?_
      rw [abs_div,abs_of_pos (by norm_num : (0:ℝ)<2)]
      exact div_le_div_of_nonneg_right freq (by norm_num)
    have d : (r/K) ≤ 1 := (div_le_one hK).mpr a
    have e : 0 ≤ r/K := by positivity
    have f : r/K ≤ m r/m K := by
      rw [div_le_div_iff₀ hK p]
      simpa [mul_comm] using loss r K hr a
    have h : Real.sin (w/2)^2 ≤ (r/K/2)^2 := by
      rw [←sq_abs]
      exact pow_le_pow_left₀ (abs_nonneg _) c 2
    rw [mul_div_assoc]
    nlinarith
  · have c := (le_div_iff₀ p).mpr (show 1 * m K ≤ m r by simpa using mono K r hK (le_of_not_ge a))
    have d := Real.sin_le_one (w/2)
    have e := Real.neg_one_le_sin (w/2)
    rw [mul_div_assoc]
    nlinarith

-- Uniform choice of a frequency slab after discarding the low and high tails.
theorem slab (s low high total mid : ℝ)
    (base : 2*s ≤ total) (lo : low ≤ s/2) (hi : high ≤ s/2)
    (split : total ≤ low + 2*mid + high) : s/2 ≤ mid := by linarith

-- An elementary first exit argument. Continuity is only used for the IVT.
theorem barrier {T : ℝ} (e : ℝ → ℝ)
    (c : ContinuousOn e (Set.Icc 0 T)) (e0 : e 0 < 1)
    (first : ∀ t ∈ Set.Icc 0 T, e t = 1 → e t < 1/2) :
    ∀ t ∈ Set.Icc 0 T, e t < 1 := by
  intro t ht
  by_contra h
  have inc : Set.Icc 0 t ⊆ Set.Icc 0 T := Set.Icc_subset_Icc_right ht.2
  obtain ⟨s,hs,hv⟩ := intermediate_value_Icc ht.1 (c.mono inc)
      (show (1:ℝ) ∈ Set.Icc (e 0) (e t) from ⟨e0.le,le_of_not_gt h⟩)
  linarith [first s (inc hs) hv]

-- For three independent profiles, the two-cycle and determinant conditions
-- force one column of the zero-diagonal matrix to be zero.
theorem sink (a b c d e f : ℝ) (ab : a*b=0) (cd : c*d=0) (ef : e*f=0)
    (det : a*c*e + b*d*f = 0) :
    (b=0 ∧ e=0) ∨ (a=0 ∧ d=0) ∨ (c=0 ∧ f=0) := by
  rcases mul_eq_zero.mp ab with ha|hb <;>
    rcases mul_eq_zero.mp cd with hc|hd <;>
    rcases mul_eq_zero.mp ef with he|hf <;>
    simp_all [mul_eq_zero] <;> tauto

open Set Filter
open scoped Topology

-- Actual scalar bootstrap. Once a comparison function stays below one,
-- the quadratic term can be absorbed at each possible contact.
theorem quadratic {T C R δ σ : ℝ} (e v : ℝ → ℝ) (hp : 0 ≤ C) (slack : 0 < σ)
    (c : ContinuousOn e (Icc 0 T)) (e0 : e 0 ≤ δ)
    (nn : ∀ t ∈ Icc 0 T, 0 ≤ e t)
    (slope : ∀ t ∈ Ico 0 T, ∀ r, v t < r →
       ∃ᶠ z in 𝓝[>] t, (z-t)⁻¹ * (e z - e t) < r)
    (energy : ∀ t ∈ Ico 0 T, e t ≤ 1 → v t ≤ C * (e t + (e t)^2 + R))
    (small : ∀ t ∈ Icc 0 T, gronwallBound δ (2*C) (C*R+σ) t < 1) :
    ∀ t ∈ Icc 0 T, e t ≤ gronwallBound δ (2*C) (C*R+σ) t := by
  intro t ht
  apply image_le_of_liminf_slope_right_lt_deriv_boundary c slope
  · rwa [gronwallBound_x0]
  · exact fun x => hasDerivAt_gronwallBound δ (2*C) (C*R+σ) x
  · intro x hx heq
    have hx' : x ∈ Icc (0:ℝ) T := ⟨hx.1,hx.2.le⟩
    have h : e x ≤ 1 := heq.le.trans (small x hx').le
    have sq : (e x)^2 ≤ e x := by nlinarith [nn x hx']
    rw [← heq]
    nlinarith [energy x hx h,mul_le_mul_of_nonneg_left sq hp]
  · exact ht

#print axioms quadratic

#print axioms input_bound
#print axioms shift_bound
#print axioms barrier
#print axioms slab
#print axioms sink
end Fluid
