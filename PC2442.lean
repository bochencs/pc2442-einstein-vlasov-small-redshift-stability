import Mathlib.Analysis.SpecialFunctions.Trigonometric.DerivHyp
import Mathlib.Analysis.SpecialFunctions.Trigonometric.ArctanDeriv
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/-!
Partial formalization of the small-redshift argument. We verify the algebraic
field remainder, a real-variable barrier lemma, the characteristic excursion
estimate with two exterior envelopes, and the simultaneous continuity argument.
The Einstein–Vlasov local theory, derivation of the Green bound, and nonlinear
density compactness theorem are analytical inputs, not formalized here.
-/
open Set Real
namespace PC2442

/-- The pointwise remainder in the integration by parts in §3, divided by a.
b = exp(-λ₀), u = b - exp(-λ), db and du are radial derivatives, l = μ₀'. -/
theorem field_remainder (r b u db du l : ℝ) (hb : 0 < b) (hs : 0 < b - u) :
    ((b*u - u^2/2) + r*(db*u + b*du - u*du))/(b-u) +
      (r*b^2*l-r*b*db)*(1/(b-u)-1/b) =
    u + r*du + r*l*u + (1+2*r*l)*u^2/(2*(b-u)) := by
  field_simp
  ring

/-- A first hitting time excludes a loss of the bound on an arbitrary
compact interval as soon as the provisional bound improves at its endpoint. -/
theorem barrier {f : ℝ → ℝ} {a b c : ℝ} (hf : ContinuousOn f (Icc a b))
    (start : f a < c)
    (step : ∀ t ∈ Icc a b, (∀ s ∈ Icc a t, f s ≤ c) → f t < c) :
    ∀ t ∈ Icc a b, f t < c := by
  intro t ht
  by_contra! h
  let K := Icc a b ∩ f ⁻¹' Ici c
  have closed : IsClosed K := hf.preimage_isClosed_of_isClosed isClosed_Icc isClosed_Ici
  have compact : IsCompact K := isCompact_Icc.of_isClosed_subset closed inter_subset_left
  obtain ⟨u,hu,least⟩ := compact.exists_isLeast ⟨t,ht,h⟩
  have hu' : c ≤ f u := hu.2
  have huo := hu.1
  have before : ∀ s ∈ Icc a u, f s ≤ c := by
    intro s hs
    by_contra! hs'
    obtain ⟨v,hv,hvc⟩ := intermediate_value_Icc hs.1
      (hf.mono (Icc_subset_Icc_right (hs.2.trans huo.2)))
      (show c ∈ Icc (f a) (f s) from ⟨start.le,hs'.le⟩)
    have hvu : u ≤ v := least (show v ∈ K from
      ⟨⟨hv.1, hv.2.trans (hs.2.trans huo.2)⟩, show c ≤ f v by rw [hvc]⟩)
    have : v = s := le_antisymm hv.2 (hs.2.trans hvu)
    exact hs'.ne (this ▸ hvc.symm : c = f s)
  exact (step u huo before).not_ge hu'

/-- The two barriers are B - b₀ and the maximum particle energy minus 2P.
The hypotheses identify the scalar functionals from (6), (9) and the
kinetic estimate on each provisional interval. -/
theorem simultaneous_bounds {B G Q : ℝ → ℝ} {T P b η H penalty : ℝ}
    (hc : ContinuousOn B (Icc 0 T)) (hq : ContinuousOn Q (Icc 0 T))
    (hp : 0 < P) (heta : 0 < η) (hb : B 0 < b) (hi : Q 0 < P)
    (small : H + penalty < η*b)
    (identity : ∀ t ∈ Icc 0 T, B t - G t = H)
    (coercive : ∀ t ∈ Icc 0 T, B t ≤ b → Q t ≤ 2*P →
      G t ≤ (1-η)*B t + penalty)
    (kinetic : ∀ t ∈ Icc 0 T, (∀ s ∈ Icc 0 t, B s ≤ b ∧ Q s ≤ 2*P) →
      Q t ≤ 3*P/2) :
    ∀ t ∈ Icc 0 T, B t < b ∧ Q t < 2*P := by
  let f := fun t => max (B t - b) (Q t - 2*P)
  have hfc : ContinuousOn f (Icc 0 T) :=
    (hc.sub continuousOn_const).sup (hq.sub continuousOn_const)
  have hfi : f 0 < 0 := max_lt (by linarith) (by linarith)
  have hfs : ∀ t ∈ Icc 0 T, (∀ s ∈ Icc 0 t, f s ≤ 0) → f t < 0 := by
    intro t ht prev
    have bounds : ∀ s ∈ Icc 0 t, B s ≤ b ∧ Q s ≤ 2*P := by
      intro s hs
      obtain ⟨h1,h2⟩ := max_le_iff.mp (prev s hs)
      exact ⟨sub_nonpos.mp h1, sub_nonpos.mp h2⟩
    obtain ⟨h1,h2⟩ := bounds t ⟨ht.1,le_rfl⟩
    have h3 := coercive t ht h1 h2
    have h4 := kinetic t ht bounds
    have h5 := identity t ht
    apply max_lt
    · apply sub_neg.mpr
      apply lt_of_mul_lt_mul_left _ heta.le
      linarith
    · linarith
  intro t ht
  obtain ⟨h1,h2⟩ := max_lt_iff.mp (barrier hfc hfi hfs t ht)
  exact ⟨sub_neg.mp h1, sub_neg.mp h2⟩

theorem boost_bounds {x : ℝ} (hx : |x| ≤ 1/100) :
    1 ≤ cosh x ∧ cosh x ≤ 51/50 ∧ |sinh x| ≤ 1/50 := by
  have aux : exp (1/100) ≤ 51/50 := by
    have h := exp_bound_div_one_sub_of_interval
      (show 0 ≤ (1:ℝ)/100 by norm_num) (by norm_num)
    exact h.trans (by norm_num)
  have hpos := (Real.exp_le_exp.mpr (abs_le.mp hx).2).trans aux
  have hneg := (Real.exp_le_exp.mpr (neg_le.mp (abs_le.mp hx).1)).trans aux
  rw [← cosh_add_sinh] at hpos
  rw [← cosh_sub_sinh] at hneg
  have low := Real.one_le_cosh x
  exact ⟨low,by linarith,abs_le.mpr ⟨by linarith,by linarith⟩⟩

/-- Sufficient version of the fundamental theorem for the comparisons below. -/
theorem increase {F : ℝ → ℝ} {a b : ℝ} (hab : a ≤ b)
    (h : ∀ t ∈ Icc a b, ∃ d : ℝ, HasDerivAt F d t ∧ 0 ≤ d) : F a ≤ F b := by
  have hc : ContinuousOn F (Icc a b) := by
    intro t ht
    obtain ⟨d,hd,_⟩ := h t ht
    exact hd.continuousAt.continuousWithinAt
  have hd : DifferentiableOn ℝ F (interior (Icc a b)) := by
    intro t ht
    obtain ⟨d,hd,_⟩ := h t (interior_subset ht)
    exact hd.differentiableAt.differentiableWithinAt
  have hn : ∀ t ∈ interior (Icc a b), 0 ≤ deriv F t := by
    intro t ht
    obtain ⟨d,hd,hn⟩ := h t (interior_subset ht)
    rwa [hd.deriv]
  exact monotoneOn_of_deriv_nonneg (convex_Icc a b) hc hd hn
    ⟨le_rfl,hab⟩ ⟨hab,le_rfl⟩ hab

/-- An antiderivative estimate replacing the dyadic sum in KINETIC §3.
X = rW/P, d = envelope length, m = a constant times its mass.
The bound m/(d²+X²) follows from |W/P| ≤ 3 and the two bounds (2). -/
theorem exterior_cost {F X : ℝ → ℝ} {a b d m : ℝ} (hab : a ≤ b)
    (hd : 0 < d) (hm : 0 ≤ m)
    (der : ∀ t ∈ Icc a b, ∃ v z : ℝ, HasDerivAt X v t ∧ HasDerivAt F z t ∧
      1/3 ≤ v ∧ z ≤ m/(d^2+(X t)^2)) :
    F b - F a ≤ (3*m/d)*Real.pi := by
  let J := fun t => (3*m/d)*arctan (X t/d) - F t
  have inc : J a ≤ J b := by
    apply increase hab
    intro t ht
    obtain ⟨v,z,hv,hz,hvl,hzu⟩ := der t ht
    refine ⟨_, (((hv.div_const d).arctan.const_mul (3*m/d)).fun_sub hz), ?_⟩
    have heq : 3*m/d * (1/(1+(X t/d)^2)*(v/d)) = 3*m*v/(d^2+(X t)^2) := by
      have hden : 0 < d^2+(X t)^2 := by positivity
      have hden' : 0 < 1+(X t/d)^2 := by positivity
      field_simp
    rw [heq]
    apply sub_nonneg.mpr
    exact hzu.trans (div_le_div_of_nonneg_right
      (by nlinarith [mul_nonneg hm (sub_nonneg.mpr hvl)]) (by positivity))
  have hdiff : arctan (X b/d) - arctan (X a/d) ≤ Real.pi := by
    linarith [arctan_lt_pi_div_two (X b/d), neg_pi_div_two_lt_arctan (X a/d)]
  dsimp [J] at inc
  linarith [mul_le_mul_of_nonneg_left hdiff (show 0 ≤ 3*m/d by positivity)]

/-- Boosted radial momentum and energy. The variables w and E in this
section have both been divided by the entry energy P. -/
noncomputable def momentum (w E A : ℝ → ℝ) (t : ℝ) := w t * cosh (A t) + E t * sinh (A t)
noncomputable def energy (w E A : ℝ → ℝ) (t : ℝ) := E t * cosh (A t) + w t * sinh (A t)

theorem boost_derivatives {w E A : ℝ → ℝ} {t a f : ℝ}
    (hw : HasDerivAt w (-a*E t + f) t) (he : HasDerivAt E (-a*w t) t)
    (ha : HasDerivAt A a t) :
    HasDerivAt (momentum w E A) (f*cosh (A t)) t ∧
    HasDerivAt (energy w E A) (f*sinh (A t)) t := by
  constructor
  · exact ((hw.fun_mul ha.cosh).fun_add (he.fun_mul ha.sinh)).congr_deriv (by ring)
  · exact ((he.fun_mul ha.cosh).fun_add (hw.fun_mul ha.sinh)).congr_deriv (by ring)

/-- Normalized characteristic data on a single excursion. The last pair
of bounds follow from r' w + r f = b(E - 1/(P² E)), r' E = b w with
P ≥ 2, 1/2 ≤ b ≤ 1 and 1 ≤ E ≤ 2. -/
def dynamics (w E A r : ℝ → ℝ) (t : ℝ) : Prop :=
    |w t| ≤ 2 ∧ 1 ≤ E t ∧ E t ≤ 2 ∧
    ∃ a f v : ℝ, HasDerivAt w (-a*E t + f) t ∧ HasDerivAt E (-a*w t) t ∧
      HasDerivAt A a t ∧ HasDerivAt r v t ∧ 0 ≤ f ∧
      3/8 ≤ v*w t + r t*f ∧ |v*E t| ≤ 2

theorem boost_progress {w E A r : ℝ → ℝ} {t : ℝ}
    (h : dynamics w E A r t) (ha : |A t| ≤ 1/100) :
    (∃ v : ℝ, HasDerivAt (fun s => r s * momentum w E A s) v t ∧ 1/3 ≤ v) ∧
    (∃ u : ℝ, HasDerivAt (fun s => momentum w E A s - 50*energy w E A s) u t ∧
      0 ≤ u) := by
  obtain ⟨_,_,_,a,f,v,hw,he,hA,hr,hf,hl,hv⟩ := h
  obtain ⟨hm,hb⟩ := boost_derivatives hw he hA
  obtain ⟨hc,_,hs⟩ := boost_bounds ha
  constructor
  · refine ⟨_,hr.fun_mul hm,?_⟩
    have hmix := mul_le_mul hv hs (abs_nonneg _) (by norm_num)
    rw [← abs_mul] at hmix
    have hlow := mul_le_mul hl hc (by norm_num) (by linarith)
    unfold momentum
    linarith [ (abs_le.mp hmix).1 ]
  · refine ⟨_, hm.fun_sub (hb.const_mul 50), ?_⟩
    have hdiff : 0 ≤ cosh (A t) - 50*sinh (A t) := by linarith [(abs_le.mp hs).2]
    linarith [mul_nonneg hf hdiff]

/-- The cost of one envelope in Green's formula is bounded by an increasing
comparison primitive. Constants from the exterior estimate are absorbed in m. -/
def envelope (F r : ℝ → ℝ) (m d t : ℝ) : Prop :=
  ∃ z : ℝ, HasDerivAt F z t ∧ z*d^2 ≤ m/10 ∧ z*(r t)^2 ≤ m/10

theorem weighted_cost {w E A r F : ℝ → ℝ} {m d x y : ℝ}
    (hxy : x ≤ y) (hd : 0 < d) (hm : 0 ≤ m)
    (dyn : ∀ t ∈ Icc x y, dynamics w E A r t)
    (angle : ∀ t ∈ Icc x y, |A t| ≤ 1/100)
    (env : ∀ t ∈ Icc x y, envelope F r m d t) :
    F y - F x ≤ (3*m/d)*Real.pi := by
  apply exterior_cost (X := fun t => r t * momentum w E A t) hxy hd hm
  intro t ht
  obtain ⟨v,hv,hv'⟩ := (boost_progress (dyn t ht) (angle t ht)).1
  obtain ⟨z,hz,h1,h2⟩ := env t ht
  refine ⟨v,z,hv,hz,hv',?_⟩
  have hden : 0 < d^2+(r t * momentum w E A t)^2 := by positivity
  apply (le_div_iff₀ hden).mpr
  obtain ⟨hw,he,he',_⟩ := dyn t ht
  obtain ⟨hc,hc',hs⟩ := boost_bounds (angle t ht)
  have hW : |momentum w E A t| ≤ 3 := by
    unfold momentum
    apply (abs_add_le _ _).trans
    rw [abs_mul,abs_mul,abs_of_nonneg (by linarith : 0 ≤ E t),
      abs_of_nonneg (by linarith : 0 ≤ cosh (A t))]
    linarith [mul_le_mul hw hc' (by linarith) (by norm_num),
      mul_le_mul he' hs (abs_nonneg _) (by norm_num)]
  have hW2 : (momentum w E A t)^2 ≤ 9 := by
    nlinarith [sq_abs (momentum w E A t), abs_nonneg (momentum w E A t)]
  have hu := mul_le_mul_of_nonneg_right h2 (sq_nonneg (momentum w E A t))
  have hvv := mul_le_mul_of_nonneg_left hW2 hm
  linarith

/-- Given the scalar Green inequality with two envelopes, the energy on
the excursion stays below 3/2 of the entry energy, uniformly in the time span. -/
theorem excursion {x y d₁ d₂ m₁ m₂ c : ℝ} {w E A r F₁ F₂ : ℝ → ℝ}
    (hxy : x ≤ y) (hA : A x = 0) (hE : E x = 1)
    (hd₁ : 0 < d₁) (hd₂ : 0 < d₂) (hm₁ : 0 ≤ m₁) (hm₂ : 0 ≤ m₂)
    (dyn : ∀ t ∈ Icc x y, dynamics w E A r t)
    (env₁ : ∀ t ∈ Icc x y, envelope F₁ r m₁ d₁ t)
    (env₂ : ∀ t ∈ Icc x y, envelope F₂ r m₂ d₂ t)
    (green : ∀ t ∈ Icc x y, |A t| ≤ c + (F₁ t - F₁ x) + (F₂ t - F₂ x))
    (small : c + (3*m₁/d₁)*Real.pi + (3*m₂/d₂)*Real.pi < 1/100) :
    E y ≤ 3/2 := by
  have hc : ContinuousOn A (Icc x y) := by
    intro t ht
    obtain ⟨_,_,_,_,_,_,_,_,ha,_⟩ := dyn t ht
    exact ha.continuousAt.continuousWithinAt
  have step : ∀ t ∈ Icc x y, (∀ s ∈ Icc x t, |A s| ≤ 1/100) → |A t| < 1/100 := by
    intro t ht prev
    have sub := Icc_subset_Icc_right (a₁ := y) (b := x) ht.2
    have h1 := weighted_cost ht.1 hd₁ hm₁ (fun s hs => dyn s (sub hs)) prev
      (fun s hs => env₁ s (sub hs))
    have h2 := weighted_cost ht.1 hd₂ hm₂ (fun s hs => dyn s (sub hs)) prev
      (fun s hs => env₂ s (sub hs))
    linarith [green t ht]
  have bd : ∀ t ∈ Icc x y, |A t| < 1/100 := barrier hc.abs (by rw [hA]; norm_num) step
  have inc : momentum w E A x - 50*energy w E A x ≤
      momentum w E A y - 50*energy w E A y :=
    increase (F := fun t => momentum w E A t - 50*energy w E A t) hxy
      (fun t ht => (boost_progress (dyn t ht) (bd t ht).le).2)
  have hx : x ∈ Icc x y := ⟨le_rfl,hxy⟩
  have hy : y ∈ Icc x y := ⟨hxy,le_rfl⟩
  obtain ⟨hw,he,he',_⟩ := dyn y hy
  obtain ⟨hl,hu,hs⟩ := boost_bounds (bd y hy).le
  have hwc := mul_le_mul hw hu (by linarith) (by norm_num)
  have hes := mul_le_mul he' hs (abs_nonneg _) (by norm_num)
  have hws := mul_le_mul hw hs (abs_nonneg _) (by norm_num)
  rw [← abs_mul] at hws
  simp only [momentum,energy,hA,hE,Real.sinh_zero,Real.cosh_zero,
    mul_zero,mul_one,add_zero] at inc
  have hxl := (abs_le.mp (dyn x hx).1).1
  have hwu := mul_le_mul_of_nonneg_right (le_abs_self (w y)) (Real.cosh_pos (A y)).le
  have heu := mul_le_mul_of_nonneg_left (le_abs_self (sinh (A y))) (by linarith : 0 ≤ E y)
  have hel := mul_le_mul_of_nonneg_left hl (by linarith : 0 ≤ E y)
  linarith [(abs_le.mp hws).1]

end PC2442

#print axioms PC2442.field_remainder
#print axioms PC2442.barrier
#print axioms PC2442.simultaneous_bounds
#print axioms PC2442.boost_bounds
#print axioms PC2442.increase
#print axioms PC2442.exterior_cost
#print axioms PC2442.boost_derivatives
#print axioms PC2442.boost_progress
#print axioms PC2442.weighted_cost
#print axioms PC2442.excursion
