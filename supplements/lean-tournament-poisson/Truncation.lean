import TimeChange
import Mathlib.Analysis.SpecificLimits.Normed

/-!
Global count cutoff m (first omitted index). An event E may depend on the
entire trajectory and clock. In particular its observation grid need not be
fixed in advance. We drop the event N(T) ≥ m, without renormalizing.
-/
open MeasureTheory ProbabilityTheory Finset Filter
open scoped ENNReal NNReal Topology
noncomputable section
namespace ClockLift

def tail (x : ℝ≥0) (m : ℕ) : ℝ := 1 - ∑ k ∈ range m, poissonPMFReal x k
def keep (T : Time) (m : ℕ) : Set Clock := {c | c.tick T < m}

lemma meas_keep (T : Time) (m : ℕ) : MeasurableSet (keep T m) :=
  (meas_tick T) (Set.to_countable (Set.Iio m)).measurableSet

theorem poisson_tail {v : Time} {μ : Measure Clock} (h : PoissonLaw v μ)
    (T : Time) (m : ℕ) : (μ (keep T m)ᶜ).toReal = tail (v*T) m := by
  haveI := h.prob
  have he : μ (keep T m) = ∑ k ∈ range m, poissonPMF (v*T) k := by
    have hk : keep T m = (fun c : Clock => c.tick T) ⁻¹' (↑(range m) : Set ℕ) := by
      ext c; simp [keep]
    rw [hk, ← Measure.map_apply (meas_tick T) (Set.to_countable _).measurableSet, h.marginal,
        ← sum_measure_singleton]
    exact sum_congr rfl fun k _ =>
      PMF.toMeasure_apply_singleton _ _ (measurableSet_singleton _)
  rw [prob_compl_eq_one_sub (meas_keep T m),
    ENNReal.toReal_sub_of_le prob_le_one ENNReal.one_ne_top, ENNReal.toReal_one, he, tail]
  rw [ENNReal.toReal_sum (fun i _ => (poissonPMF _).apply_ne_top i)]
  congr 1
  exact sum_congr rfl fun _ _ => ENNReal.toReal_ofReal poissonPMFReal_nonneg

theorem tail_eq (x : ℝ≥0) (m : ℕ) :
    tail x m = ∑' i, poissonPMFReal x (i+m) := by
  have he := (poissonPMFRealSum x).summable.sum_add_tsum_nat_add m
  rw [(poissonPMFRealSum x).tsum_eq] at he
  unfold tail; exact sub_eq_iff_eq_add'.mpr he.symm

theorem tail_zero_limit (x : ℝ≥0) : Tendsto (tail x) atTop (𝓝 0) := by
  have ht := (poissonPMFRealSum x).summable.tendsto_sum_tsum_nat
  rw [(poissonPMFRealSum x).tsum_eq] at ht
  simpa [tail] using (tendsto_const_nhds (x := (1 : ℝ))).sub ht

lemma poisson_step (x : ℝ≥0) (k : ℕ) :
    poissonPMFReal x (k+1) = poissonPMFReal x k * ((x : ℝ) / (k+1 : ℕ)) := by
  simp only [poissonPMFReal, Nat.factorial_succ, pow_succ, Nat.cast_mul]
  field_simp

theorem geometric_tail (x : ℝ≥0) (m : ℕ) (h : (x : ℝ) < (m+1 : ℕ)) :
    tail x m ≤ poissonPMFReal x m / (1 - (x : ℝ) / (m+1 : ℕ)) := by
  let q := (x : ℝ) / (m+1 : ℕ)
  have hq : 0 ≤ q := by unfold q; positivity
  have hl : q < 1 := (div_lt_one (by positivity : (0 : ℝ) < (m+1 : ℕ))).mpr h
  have hh : ∀ i : ℕ, poissonPMFReal x (i+m) ≤ poissonPMFReal x m * q^i := by
    intro i
    induction i with
    | zero => simp
    | succ i ih =>
      rw [Nat.succ_add, poisson_step, pow_succ, ← mul_assoc]
      exact mul_le_mul ih
        (div_le_div_of_nonneg_left x.2 (by positivity) (by exact_mod_cast
          (show m + 1 ≤ i + m + 1 by omega))) (by positivity)
        (mul_nonneg poissonPMFReal_nonneg (pow_nonneg hq _))
  have hg := (hasSum_geometric_of_lt_one hq hl).mul_left (poissonPMFReal x m)
  rw [tail_eq, div_eq_mul_inv]
  exact (Summable.tsum_le_tsum hh (hg.summable.of_nonneg_of_le
      (fun _ => poissonPMFReal_nonneg) hh) hg.summable).trans_eq hg.tsum_eq

def accepted {X : Type} (T : Time) (m : ℕ) : Set (X × Clock) :=
  Prod.snd ⁻¹' keep T m

/-- At most one Poisson tail for ANY event on skeleton × clock. -/
theorem event_error {X : Type} [MeasurableSpace X] (ν : Measure X) [IsProbabilityMeasure ν]
    {v : Time} {μ : Measure Clock} (h : PoissonLaw v μ) (T : Time) (m : ℕ)
    (E : Set (X × Clock)) :
    0 ≤ (ν.prod μ).real E - (ν.prod μ).real (E ∩ accepted T m) ∧
    (ν.prod μ).real E - (ν.prod μ).real (E ∩ accepted T m) ≤ tail (v*T) m := by
  haveI := h.prob
  have hm : MeasurableSet (accepted (X := X) T m) := measurable_snd (meas_keep T m)
  have hsub : E ∩ (accepted T m)ᶜ ⊆ Prod.snd ⁻¹' (keep T m)ᶜ := Set.inter_subset_right
  have hk : (ν.prod μ) (Prod.snd ⁻¹' (keep T m)ᶜ) = μ (keep T m)ᶜ := by
    rw [← Measure.map_apply measurable_snd (meas_keep T m).compl, Measure.map_snd_prod,
        measure_univ, one_smul]
  have he : (ν.prod μ).real E =
      (ν.prod μ).real (E ∩ accepted T m) + (ν.prod μ).real (E ∩ (accepted T m)ᶜ) := by
    unfold Measure.real
    rw [← ENNReal.toReal_add (measure_ne_top _ _) (measure_ne_top _ _),
      ← Set.diff_eq, measure_inter_add_diff _ hm]
  rw [he, add_sub_cancel_left, ← poisson_tail h T m, ← hk]
  exact ⟨ENNReal.toReal_nonneg, ENNReal.toReal_mono (measure_ne_top _ _) (measure_mono hsub)⟩

/-- Conditional error given a positive retained mass b and a dropped mass d.
a and e are the corresponding masses also satisfying the test event. -/
theorem conditional_error {a b d e ε : ℝ}
    (hb : 0 < b) (ha : 0 ≤ a) (hab : a ≤ b) (he : 0 ≤ e) (hed : e ≤ d) (hd : d ≤ ε) :
    |(a+e)/(b+d) - a/b| ≤ ε/(b+d) := by
  have hd0 := he.trans hed
  have hbd : 0 < b+d := by positivity
  have hid : (a+e)/(b+d) - a/b = (e - (a/b)*d)/(b+d) := by field_simp; ring
  have h0 := mul_nonneg (div_nonneg ha hb.le) hd0
  have h1 := mul_le_mul_of_nonneg_right ((div_le_one hb).mpr hab) hd0
  rw [hid, abs_div, abs_of_pos hbd]
  exact div_le_div_of_nonneg_right (abs_le.mpr ⟨by linarith, by linarith⟩) hbd.le

#print axioms poisson_tail
#print axioms tail_zero_limit
#print axioms geometric_tail
#print axioms event_error
#print axioms conditional_error
end ClockLift
