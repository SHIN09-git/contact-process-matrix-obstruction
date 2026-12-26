import TimeChange

/-! A genuine countably infinite mixture and its Poisson generating function. -/
open MeasureTheory ProbabilityTheory Function
open scoped ENNReal NNReal
noncomputable section
namespace ClockLift

theorem clock_mix {X : Type} [MeasurableSpace X] (ν : Measure X)
    {μ : Measure Clock} {v : Time} (h : PoissonLaw v μ)
    (t : Time) (E : ℕ → Set X) (hm : ∀ k, MeasurableSet (E k)) :
    (ν.prod μ) {z | z.1 ∈ E (z.2.tick t)} =
      ∑' k, ν (E k) * poissonPMF (v*t) k := by
  haveI := h.prob
  let F := fun k : ℕ => {c : Clock | c.tick t = k}
  have hF (k) : MeasurableSet (F k) := meas_tick t (measurableSet_singleton k)
  have val (k) : μ (F k) = poissonPMF (v*t) k := by
    change μ ((fun c : Clock => c.tick t) ⁻¹' {k}) = _
    rw [← Measure.map_apply (meas_tick t) (measurableSet_singleton k), h.marginal, poissonMeasure,
       PMF.toMeasure_apply_singleton _ _ (measurableSet_singleton _)]
  have eq : {z : X × Clock | z.1 ∈ E (z.2.tick t)} = ⋃ k, E k ×ˢ F k := by
    ext z
    simp [F]
  have dis : Pairwise (Disjoint on (fun k => E k ×ˢ F k)) := by
    intro i j hij
    apply Set.disjoint_left.mpr
    intro z hi hj
    exact hij ((show z.2.tick t = i from hi.2).symm.trans hj.2)
  rw [eq, measure_iUnion dis (fun k => (hm k).prod (hF k))]
  exact tsum_congr fun i => by rw [Measure.prod_prod, val]

theorem poisson_pgf (x : ℝ≥0) (q : ℝ) (hq : 0 ≤ q) :
    (∑' k : ℕ, (ENNReal.ofReal q)^k * poissonPMF x k) =
      ENNReal.ofReal (Real.exp ((x : ℝ) * (q-1))) := by
  let y : ℝ≥0 := x * ⟨q,hq⟩
  let b := Real.exp ((x : ℝ) * (q-1))
  have hb : 0 ≤ b := (Real.exp_pos _).le
  have hy := (poissonPMFRealSum y).mul_left b
  rw [mul_one] at hy
  have eq (k : ℕ) : q^k * poissonPMFReal x k = b * poissonPMFReal y k := by
    have he : b * Real.exp (-(y : ℝ)) = Real.exp (-(x : ℝ)) := by
      unfold b
      rw [← Real.exp_add]
      change Real.exp ((x : ℝ)*(q-1) + -((x : ℝ)*q)) = _
      ring_nf
    unfold poissonPMFReal
    rw [← he, show (y : ℝ) = (x : ℝ)*q from rfl, mul_pow]
    ring
  change _ = ENNReal.ofReal b
  rw [← hy.tsum_eq, ENNReal.ofReal_tsum_of_nonneg
    (fun _ => mul_nonneg hb poissonPMFReal_nonneg) hy.summable]
  apply tsum_congr
  intro k
  change _ * ENNReal.ofReal (poissonPMFReal x k) = _
  rw [← ENNReal.ofReal_pow hq, ← ENNReal.ofReal_mul (pow_nonneg hq _), eq]

#print axioms clock_mix
#print axioms poisson_pgf
end ClockLift
