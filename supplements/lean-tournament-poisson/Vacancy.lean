import FirstLaw

/-! Positive vacancy probability for every positive cap and recovery rate.
Follow just enough consecutive size-decreasing ticks. -/
open MeasureTheory ProbabilityTheory Tournament Function
open scoped NNReal ENNReal
noncomputable section
namespace ClockLift
variable {X : Type} [MeasurableSpace X]

theorem chain_succ (K : Kernel X X) [IsMarkovKernel K] (x : X) (n : ℕ)
    (E : Set X) (he : MeasurableSet E) :
    chain K x {w | w (n+1) ∈ E} = ∫⁻ z, K (z n) E ∂chain K x := by
  let f := fun w : ℕ → X => E.indicator (1 : X → ℝ≥0∞) (w (n+1))
  let g := fun w : ℕ → X => K (w n) E
  have hf : Measurable f := (measurable_const.indicator he).comp (measurable_pi_apply _)
  have hg : Measurable g := (K.measurable_coe he).comp (measurable_pi_apply _)
  have hd : ∀ z w : ℕ → X, (∀ i ≤ n+1, z i = w i) → f z = f w := by
    intro z w hz; unfold f; rw [hz _ le_rfl]
  have hd' : ∀ z w : ℕ → X, (∀ i ≤ n, z i = w i) → g z = g w := by
    intro z w hz; unfold g; rw [hz _ le_rfl]
  have eq : avg K n (n+1) f = g := by
    funext z
    rw [avg_next _ _ hf]
    simp only [f, g, update_self, lintegral_indicator_one he]
  have hs : MeasurableSet {w : ℕ → X | w (n+1) ∈ E} := (measurable_pi_apply _) he
  rw [← lintegral_indicator_one hs]
  have form : {w : ℕ → X | w (n+1) ∈ E}.indicator (1 : (ℕ → X) → ℝ≥0∞) = f := by
    funext w
    by_cases h : w (n+1) ∈ E <;> simp [f,h]
  rw [form, integral_upto K x _ _ hf hd, avg_succ _ _ hf, eq]
  exact (integral_upto K x n g hg hd').symm

def sizeSet (s : ℕ) : Set C := {c | c.1 = s}
variable {α : Type} [DecidableEq α] [Countable α] {L : List α}

theorem down_rate (A : Regular L) (r : ℝ≥0) (s : ℕ) (x : Micro L)
    (hs : (project x).1 = s+1) :
    speed L.length r * (physical A r x (project ⁻¹' sizeSet s)).toReal =
      (r : ℝ)*(s+1 : ℕ) := by
  change x.1.count.1 = s+1 at hs
  have h := generator_test A r x (project ⁻¹' sizeSet s)
    (flag (sizeSet s) ∘ State.count) (fun _ => rfl)
  have hc (k : ℤ) : coarse L.length k 0 (flag (sizeSet s)) x.val.count =
      k * (s+1 : ℕ) := by
    have hne : s+1+1 ≠ s := by omega
    simp [coarse, flag, sizeSet, hs, destination, hne]
    ring
  have he : flag (project ⁻¹' sizeSet s) x = 0 := by simp [flag, project, sizeSet, hs]
  rw [he, generator, one_step A.arc A.diag A.opp L A.nodup A.degree A.reg _ _ _ _ x.2,
      one_step A.arc A.diag A.opp L A.nodup A.degree A.reg _ _ _ _ x.2, hc, hc] at h
  simpa using h

theorem down_positive (A : Regular L) (r : ℝ≥0) (hr : 0 < r) (x : Micro L)
    (k s : ℕ) (h : (project x).1 = k+s) :
    0 < chain (physical A r) x {w | w k ∈ project ⁻¹' sizeSet s} := by
  induction k generalizing s with
  | zero =>
    let E : Set (Micro L) := project ⁻¹' sizeSet s
    have hm := (Set.to_countable E).measurableSet
    have hx : x ∈ E := by simpa using h
    have ht : chain (physical A r) x (stay E 0) = 1 := by
      rw [← lintegral_indicator_one (stay_meas hm 0)]
      have hf : Measurable ((stay E 0).indicator (1 : (ℕ → Micro L) → ℝ≥0∞)) :=
        measurable_const.indicator (stay_meas hm 0)
      rw [integral_upto _ _ 0 _ hf, avg, Kernel.lmarginalPartialTraj_le _ le_rfl hf]
      · simp [stay,hx]
      · intro z w he
        simp only [stay, Nat.le_zero, forall_eq, Set.indicator]
        by_cases hz : z 0 ∈ E
        · have hw : w 0 ∈ E := he 0 le_rfl ▸ hz
          simp [hz,hw]
        · have hw : w 0 ∉ E := he 0 le_rfl ▸ hz
          simp [hz,hw]
    exact zero_lt_one.trans_le (ht.ge.trans (measure_mono (fun _ hw => hw 0 le_rfl)))
  | succ k ih =>
    have hpre := ih (s+1) (by omega)
    let E : Set (Micro L) := project ⁻¹' sizeSet s
    let S : Set (ℕ → Micro L) := {w | w k ∈ project ⁻¹' sizeSet (s+1)}
    have hs : MeasurableSet S := (measurable_pi_apply k) (Set.to_countable _).measurableSet
    let d := ENNReal.ofReal ((r : ℝ)*(s+1 : ℕ)/speed L.length r)
    have hd : 0 < d := ENNReal.ofReal_pos.mpr
      (div_pos (mul_pos (by exact_mod_cast hr) (by positivity)) (speed_pos _ _))
    rw [chain_succ _ _ _ E (Set.to_countable E).measurableSet]
    have lower : ∀ z : ℕ → Micro L,
        S.indicator (fun _ => d) z ≤ physical A r (z k) E := by
      intro z
      by_cases hz : z ∈ S
      · rw [Set.indicator_of_mem hz]
        have eq := down_rate A r s (z k) hz
        have eq' : (physical A r (z k) E).toReal =
            (r : ℝ)*(s+1 : ℕ)/speed L.length r :=
          (eq_div_iff (speed_pos _ _).ne').mpr (by rw [mul_comm]; exact eq)
        unfold d
        rw [← eq', ENNReal.ofReal_toReal (measure_ne_top _ _)]
      · simp [hz]
    apply lt_of_lt_of_le _ (lintegral_mono lower)
    rw [lintegral_indicator_const hs]
    exact ENNReal.mul_pos hd.ne' hpre.ne'

theorem vacancy_positive (A : Regular L) (r : ℝ≥0) (hr : 0 < r) (x : Micro L)
    {μ : Measure Clock} (hμ : PoissonLaw (intensity L.length r) μ)
    (t : Time) (ht : 0 < t) : 0 < timed A r x μ (vacantAt t) := by
  let H := fun k : ℕ => {z : ℕ → C | (z k).1 = 0}
  have mh (k) : MeasurableSet (H k) :=
    (measurable_pi_apply (X := fun _ : ℕ => C) k) (Set.to_countable (sizeSet 0)).measurableSet
  rw [timed, Measure.map_apply meas_sample (meas_vacant t)]
  change 0 < ((counts A r x).prod μ) {z | z.1 ∈ H (z.2.tick t)}
  rw [clock_mix _ hμ t H mh]
  let s := (project x).1
  have hs : 0 < counts A r x (H s) := by
    rw [counts, Measure.map_apply (measurable_liftPath (measurable_of_countable _)) (mh s)]
    exact down_positive A r hr x s 0 rfl
  have hv : 0 < intensity L.length r := speed_pos L.length r
  have hw : 0 < poissonPMF (intensity L.length r * t) s :=
    ENNReal.ofReal_pos.mpr (poissonPMFReal_pos (mul_pos hv ht))
  exact lt_of_lt_of_le (ENNReal.mul_pos hs.ne' hw.ne') (ENNReal.le_tsum s)

#print axioms chain_succ
#print axioms down_rate
#print axioms down_positive
#print axioms vacancy_positive
end ClockLift
