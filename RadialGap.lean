import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.MeasureTheory.Integral.IntervalIntegral.AbsolutelyContinuousFun
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

/-!
The Newtonian radial gap from Section 2, for absolutely continuous tests
with integrable energy densities and vanishing boundary flux. The ODE
relations and boundary behavior are hypotheses of this partial result.
-/

open Set Filter Topology MeasureTheory

namespace RadialGap

private theorem square_estimate {x z p V n : ℝ} (u du dz : ℝ)
    (hx : 0 < x) (hz : 0 < z) (hp : 0 ≤ p)
    (hV : z / 3 ≤ V) (hn : 0 < n) (hn' : n < 3) :
    0 ≤ p * du ^ 2 - (1 + (3 / n - 1) / 3) * (u ^ 2 / x ^ 2) -
      (((-(z + (3 / n - 1) * V) / x ^ 2) * u ^ 2 +
        p * dz * (2 * u * du)) * z - p * dz * u ^ 2 * dz) / z ^ 2 := by
  have hc : 0 ≤ 3 / n - 1 := sub_nonneg.mpr ((le_div_iff₀ hn).mpr (by linarith))
  have h1 := mul_nonneg hp (sq_nonneg (du - u * dz / z))
  have h2 := div_nonneg
    (mul_nonneg (mul_nonneg hc (sub_nonneg.mpr hV)) (sq_nonneg u))
    (mul_nonneg (sq_nonneg x) hz.le)
  convert add_nonneg h1 h2 using 1
  field_simp
  ring

private theorem compare_limits {X : ℝ} (hX : 0 < X)
    {f : ℝ → ℝ} {l r : ℝ}
    (h₀ : Tendsto f (𝓝[>] 0) (𝓝 l)) (h₁ : Tendsto f (𝓝[<] X) (𝓝 r))
    (hac : ∀ a b, uIcc a b ⊆ Ioo 0 X → AbsolutelyContinuousOnInterval f a b)
    (hd : ∀ᵐ x, x ∈ Ioo 0 X → 0 ≤ deriv f x) : l ≤ r := by
  have hmono : MonotoneOn f (Ioo 0 X) := by
    intro a ha b hb hab
    have sub : uIcc a b ⊆ Ioo 0 X := by
      rw [uIcc_of_le hab]
      exact fun x hx => ⟨ha.1.trans_le hx.1, hx.2.trans_lt hb.2⟩
    have sub' : Icc a b ⊆ Ioo 0 X := (uIcc_of_le hab) ▸ sub
    rw [← sub_nonneg, ← (hac a b sub).integral_deriv_eq_sub]
    apply intervalIntegral.integral_nonneg_of_ae_restrict hab
    apply (ae_restrict_iff' measurableSet_Icc).mpr
    filter_upwards [hd] with x hx hz
    exact hx (sub' hz)
  apply ge_of_tendsto h₁
  filter_upwards [Ioo_mem_nhdsLT hX] with y hy
  apply le_of_tendsto h₀
  filter_upwards [Ioo_mem_nhdsGT hy.1] with x hx
  exact hmono ⟨hx.1, hx.2.trans hy.2⟩ hy hx.2.le

private noncomputable def prim (f : ℝ → ℝ) (x : ℝ) : ℝ := ∫ t in (0 : ℝ)..x, f t

private theorem prim_facts {f : ℝ → ℝ} {X : ℝ} (hX : 0 < X)
    (hf : IntervalIntegrable f volume 0 X) :
    Tendsto (prim f) (𝓝[>] 0) (𝓝 0) ∧
    Tendsto (prim f) (𝓝[<] X) (𝓝 (prim f X)) ∧
    AbsolutelyContinuousOnInterval (prim f) 0 X := by
  have hac : AbsolutelyContinuousOnInterval (prim f) 0 X :=
    hf.absolutelyContinuousOnInterval_intervalIntegral (by simp)
  have h : ContinuousOn (prim f) (Icc 0 X) := by
    rw [← uIcc_of_le hX.le]
    exact hac.continuousOn
  have h₀ : Tendsto (prim f) (𝓝[>] 0) (𝓝 (prim f 0)) :=
    (h 0 (left_mem_Icc.mpr hX.le)).mono_of_mem_nhdsWithin (Icc_mem_nhdsGT hX)
  have h₁ : Tendsto (prim f) (𝓝[<] X) (𝓝 (prim f X)) :=
    (h X (right_mem_Icc.mpr hX.le)).mono_of_mem_nhdsWithin (Icc_mem_nhdsLT hX)
  have hzero : prim f 0 = 0 := intervalIntegral.integral_same
  rw [hzero] at h₀
  exact ⟨h₀, h₁, hac⟩

/-- Section 2, inequality (5), for absolutely continuous test functions.
The logarithmic flux coefficient need only be smooth in the open interval. -/
theorem integrated_gap {n X : ℝ} (hn : 0 < n) (hn' : n < 3) (hX : 0 < X)
    (p z dz V u : ℝ → ℝ)
    (hp : ∀ x ∈ Ioo (0 : ℝ) X, 0 ≤ p x)
    (hz : ∀ x ∈ Ioo (0 : ℝ) X, 0 < z x)
    (hV : ∀ x ∈ Ioo (0 : ℝ) X, z x / 3 ≤ V x)
    (hu : AbsolutelyContinuousOnInterval u 0 X)
    (hdz : ∀ x ∈ Ioo (0 : ℝ) X, HasDerivAt z (dz x) x)
    (hODE : ∀ x ∈ Ioo (0 : ℝ) X, HasDerivAt (fun y => p y * dz y)
      (-(z x + (3 / n - 1) * V x) / x ^ 2) x)
    (hcoef : ContDiffOn ℝ 1 (fun y => p y * dz y / z y) (Ioo 0 X))
    (hei : IntervalIntegrable (fun y => p y * deriv u y ^ 2) volume 0 X)
    (hfi : IntervalIntegrable (fun y => u y ^ 2 / y ^ 2) volume 0 X)
    (hl : Tendsto (fun x => p x * dz x * u x ^ 2 / z x) (𝓝[>] 0) (𝓝 0))
    (hr : Tendsto (fun x => p x * dz x * u x ^ 2 / z x) (𝓝[<] X) (𝓝 0)) :
    (1 + (3 / n - 1) / 3) * (∫ x in (0 : ℝ)..X, u x ^ 2 / x ^ 2) ≤
      ∫ x in (0 : ℝ)..X, p x * deriv u x ^ 2 := by
  obtain ⟨el, er, ea⟩ := prim_facts hX hei
  obtain ⟨fl, fr, fa⟩ := prim_facts hX hfi
  let c := 1 + (3 / n - 1) / 3
  have left := (el.sub (fl.const_mul c)).sub hl
  have right := (er.sub (fr.const_mul c)).sub hr
  have res := compare_limits hX left right
  suffices h : 0 ≤ prim (fun y => p y * deriv u y ^ 2) X -
      c * prim (fun y => u y ^ 2 / y ^ 2) X from sub_nonneg.mp h
  simp only [mul_zero, sub_zero] at res
  have sub : Ioo 0 X ⊆ uIcc 0 X := by
    rw [uIcc_of_le hX.le]
    exact Ioo_subset_Icc_self
  apply res
  · intro a b hab
    apply ((ea.sub (fa.const_mul c)).mono (hab.trans sub)).sub
    have hur := hu.mono (hab.trans sub)
    have flux := (hcoef.mono hab).absolutelyContinuousOnInterval.fun_mul (hur.fun_mul hur)
    simp only [pow_two, div_mul_eq_mul_div] at flux ⊢
    exact flux
  · filter_upwards [hei.ae_hasDerivAt_integral, hfi.ae_hasDerivAt_integral,
      hu.ae_differentiableAt] with x ed fd hud hx
    have hsq : HasDerivAt (fun y => u y ^ 2) (2 * u x * deriv u x) x := by
      simp only [pow_two]
      have d := (hud (sub hx)).hasDerivAt
      convert d.mul d using 1
      ring
    have hflux := ((hODE x hx).mul hsq).div (hdz x hx) (hz x hx).ne'
    have ed' := ed (sub hx) 0 (by simp)
    have fd' := fd (sub hx) 0 (by simp)
    have hder := (ed'.sub (fd'.const_mul c)).sub hflux
    exact hder.deriv.symm ▸ square_estimate (u x) (deriv u x) (dz x) hx.1 (hz x hx)
      (hp x hx) (hV x hx) hn hn'

#print axioms integrated_gap

end RadialGap
