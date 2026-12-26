import Removal

/-! Constant one-step survival on a set and its application to the first
pending removal. -/
open MeasureTheory ProbabilityTheory Tournament Function
open scoped ENNReal NNReal
noncomputable section
namespace ClockLift

variable {X : Type} [MeasurableSpace X]

def stay (E : Set X) (k : ℕ) : Set (ℕ → X) := {z | ∀ i ≤ k, z i ∈ E}

lemma stay_meas {E : Set X} (he : MeasurableSet E) (k : ℕ) : MeasurableSet (stay E k) := by
  unfold stay
  simp only [Set.setOf_forall]
  exact MeasurableSet.iInter fun i => MeasurableSet.iInter fun _ => (measurable_pi_apply i) he

theorem stay_prob (K : Kernel X X) [IsMarkovKernel K] {x : X}
    {E : Set X} (he : MeasurableSet E) (hx : x ∈ E) (q : ℝ≥0∞)
    (hk : ∀ y ∈ E, K y E = q) (n : ℕ) : chain K x (stay E n) = q^n := by
  let f := fun k => (stay E k).indicator (1 : (ℕ → X) → ℝ≥0∞)
  have hf (k) : Measurable (f k) := measurable_const.indicator (stay_meas he k)
  have dep (k) (z w : ℕ → X) (eq : ∀ i ≤ k, z i = w i) : f k z = f k w := by
    have hh : z ∈ stay E k ↔ w ∈ stay E k := by
      exact ⟨fun h i hi => eq i hi ▸ h i hi, fun h i hi => (eq i hi).symm ▸ h i hi⟩
    by_cases hz : z ∈ stay E k
    · simp [f, hz, hh.mp hz]
    · simp [f, hz, mt hh.mpr hz]
  have integ (k) : chain K x (stay E k) = avg K 0 k (f k) (fun _ => x) := by
    rw [← lintegral_indicator_one (stay_meas he k)]
    exact integral_upto K x k _ (hf k) (dep k)
  induction n with
  | zero =>
    rw [integ, avg, Kernel.lmarginalPartialTraj_le _ le_rfl (hf 0)]
    simp [f, stay, hx]
  | succ n ih =>
    have up (z : ℕ → X) (u : X) :
        update z (n+1) u ∈ stay E (n+1) ↔ z ∈ stay E n ∧ u ∈ E := by
      refine ⟨fun h => ⟨fun i hi => ?_, ?_⟩, ?_⟩
      · simpa [update_of_ne (show i ≠ n+1 by omega)] using h i (by omega)
      · simpa using h (n+1) le_rfl
      · rintro ⟨hz,hu⟩ i hi
        by_cases hi' : i = n+1
        · subst i; simpa using hu
        · rw [update_of_ne hi']; exact hz i (by omega)
    have step : avg K n (n+1) (f (n+1)) = fun z => q * f n z := by
      funext z
      rw [avg_next _ _ (hf _)]
      by_cases hz : z ∈ stay E n
      · have ht : (fun u => f (n+1) (update z (n+1) u)) =
            E.indicator (1 : X → ℝ≥0∞) := by
          funext u
          by_cases hu : u ∈ E
          · simp [f, (up z u).mpr ⟨hz,hu⟩, hu]
          · have h := mt (up z u).mp (show ¬(z ∈ stay E n ∧ u ∈ E) from fun a => hu a.2)
            simp [f, h, hu]
        rw [ht, lintegral_indicator_one he, hk _ (hz n le_rfl)]
        simp [f, hz]
      · have hz' (u) : update z (n+1) u ∉ stay E (n+1) := fun a => hz ((up z u).mp a).1
        simp [f, hz', hz]
    rw [integ, avg_succ _ _ (hf _), step, pow_succ', ← ih, integ]
    unfold avg Kernel.lmarginalPartialTraj
    exact lintegral_const_mul _ ((hf n).comp measurable_updateFinset)

variable {α : Type} [DecidableEq α] [Countable α] {L : List α}

def level (p : ℕ) : Set C := {c | c.2 = p}
def survival (n p : ℕ) (r : ℝ≥0) := 1 - (r : ℝ)*p / speed n r

theorem no_drop (A : Regular L) (r : ℝ≥0) (p : ℕ) (x : Micro L) (hx : project x ∈ level p) :
    (physical A r x (project ⁻¹' level p)).toReal = survival L.length p r := by
  have ht : x.val.count.2 = p := hx
  have h := generator_test A r x (project ⁻¹' level p) (flag (level p) ∘ State.count) (fun _ => rfl)
  have hc (k : ℤ) : coarse L.length k 0 (flag (level p)) x.val.count = -k * p := by
    by_cases hp : p = 0
    · simp [coarse, flag, level, ht, destination, hp]; ring
    · have hp' : p - 1 ≠ p := by omega
      simp [coarse, flag, level, ht, destination, hp']; ring
  have he : flag (project ⁻¹' level p) x = 1 := if_pos hx
  rw [he, generator, one_step A.arc A.diag A.opp L A.nodup A.degree A.reg _ _ _ _ x.2,
      one_step A.arc A.diag A.opp L A.nodup A.degree A.reg _ _ _ _ x.2, hc, hc] at h
  simp only [Int.cast_one, Int.cast_mul, Int.cast_neg, Int.cast_natCast, Int.cast_zero] at h
  unfold survival
  apply (mul_left_cancel₀ (speed_pos L.length r).ne')
  rw [mul_sub, mul_one, mul_div_cancel₀ _ (speed_pos L.length r).ne']
  linarith

theorem stay_counts (A : Regular L) (r : ℝ≥0) (x : Micro L) (k : ℕ) :
    counts A r x (stay (level (project x).2) k) =
    (ENNReal.ofReal (survival L.length (project x).2 r))^k := by
  have hm := (Set.to_countable (level (project x).2)).measurableSet
  rw [counts, Measure.map_apply (measurable_liftPath (measurable_of_countable _)) (stay_meas hm k)]
  apply stay_prob (physical A r) (E := project ⁻¹' level (project x).2)
      (measurable_of_countable _ hm) (show project x ∈ level (project x).2 from rfl)
  intro y hy
  rw [← no_drop A r _ y hy, ENNReal.ofReal_toReal (measure_ne_top _ _)]

#print axioms stay_prob
#print axioms no_drop
#print axioms stay_counts
end ClockLift
