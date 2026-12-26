import RealClock
import Mathlib.Probability.Distributions.Poisson

/-!
Clocks are carried on actual simple, locally finite counting paths.  The
independent increments law is a hypothesis, not an assumption about the
time-changed process. The product in 'timed' supplies independence.
-/
open MeasureTheory ProbabilityTheory
open scoped ENNReal NNReal
noncomputable section
namespace ClockLift

abbrev Time := ℝ≥0
abbrev Path := Time → C

structure Clock where
  tick : Time → ℕ
  atTick : ℕ → Time
  start : atTick 0 = 0
  strict : StrictMono atTick
  reads : ∀ i t, i ≤ tick t ↔ atTick i ≤ t

instance : MeasurableSpace Clock := MeasurableSpace.comap Clock.tick inferInstance

lemma meas_tick (t : Time) : Measurable (fun c : Clock => c.tick t) :=
  (measurable_pi_apply t).comp (show Measurable Clock.tick from Measurable.of_comap_le le_rfl)

lemma tick_zero (c : Clock) : c.tick 0 = 0 := by
  have h := (c.reads (c.tick 0) 0).mp le_rfl
  exact Nat.eq_zero_of_le_zero (c.strict.le_iff_le.mp (h.trans c.start.ge))

lemma tick_mono (c : Clock) : Monotone c.tick :=
  fun a b h => (c.reads _ b).mpr (((c.reads _ a).mp le_rfl).trans h)

lemma tick_exact (c : Clock) (k : ℕ) : c.tick (c.atTick k) = k := by
  apply le_antisymm
  · exact c.strict.le_iff_le.mp ((c.reads _ _).mp le_rfl)
  · exact (c.reads _ _).mpr le_rfl

lemma tick_flat (c : Clock) (t : Time) :
    ∃ u > t, ∀ s, t ≤ s → s < u → c.tick s = c.tick t := by
  refine ⟨c.atTick (c.tick t + 1), lt_of_not_ge (fun h => ?_), ?_⟩
  · exact (Nat.not_succ_le_self _) ((c.reads _ _).mpr h)
  · intro s ht hs
    exact le_antisymm (Nat.le_of_not_lt (fun h => hs.not_ge ((c.reads _ _).mp h)))
      (tick_mono c ht)

lemma tick_left (c : Clock) (t : Time) (ht : 0 < t) :
    ∃ u < t, ∃ k, ∀ s, u ≤ s → s < t → c.tick s = k := by
  by_cases h : c.atTick (c.tick t) < t
  · refine ⟨_, h, c.tick t, fun s hus hst =>
      le_antisymm (tick_mono c hst.le) ((c.reads _ _).mpr hus)⟩
  have he := le_antisymm ((c.reads (c.tick t) t).mp le_rfl) (le_of_not_gt h)
  have hp : 0 < c.tick t := c.strict.lt_iff_lt.mp (by rw [c.start, he]; exact ht)
  refine ⟨c.atTick (c.tick t - 1), (c.strict (show c.tick t - 1 < c.tick t by omega)).trans_eq he,
    c.tick t - 1, ?_⟩
  intro s hs hst
  have hl : c.tick t - 1 ≤ c.tick s := (c.reads _ _).mpr hs
  have hu : ¬ c.tick t ≤ c.tick s := fun hle =>
    hst.not_ge (he.ge.trans ((c.reads _ _).mp hle))
  omega

/-- Poisson increments on every ordered, disjoint family of intervals (aᵢ,bᵢ]. -/
structure PoissonLaw (v : Time) (μ : Measure Clock) : Prop where
  prob : IsProbabilityMeasure μ
  increments : ∀ (m : ℕ) (a b : Fin m → Time), (∀ i, a i ≤ b i) →
    (∀ i j, i < j → b i ≤ a j) → ∀ k : Fin m → ℕ,
    μ {c | ∀ i, c.tick (b i) - c.tick (a i) = k i} =
      ∏ i, poissonPMF (v * (b i - a i)) (k i)

theorem PoissonLaw.marginal {v : Time} {μ : Measure Clock} (h : PoissonLaw v μ) (t : Time) :
    μ.map (fun c => c.tick t) = poissonMeasure (v * t) := by
  apply Measure.ext_of_singleton
  intro k
  rw [Measure.map_apply (meas_tick t) (measurableSet_singleton _), poissonMeasure,
    PMF.toMeasure_apply_singleton _ _ (measurableSet_singleton _)]
  simpa [tick_zero, Set.preimage] using
    h.increments 1 (fun _ => 0) (fun _ => t) (by simp) (by intro i j hij; omega) (fun _ => k)

def sample (z : (ℕ → C) × Clock) : Path := fun t => z.1 (z.2.tick t)

theorem meas_sample : Measurable sample := by
  refine measurable_pi_lambda _ fun t => ?_
  have ev : Measurable (fun p : (ℕ → C) × ℕ => p.1 p.2) :=
    measurable_from_prod_countable_left fun k => measurable_pi_apply k
  exact ev.comp (measurable_fst.prodMk ((meas_tick t).comp measurable_snd))

/-- In a discrete count space these one-sided constants give càdlàg paths. -/
def RegularPath (w : Path) : Prop :=
  (∀ t, ∃ u > t, ∀ s, t ≤ s → s < u → w s = w t) ∧
  (∀ t, 0 < t → ∃ u < t, ∃ k, ∀ s, u ≤ s → s < t → w s = k)

theorem sample_regular (z : (ℕ → C) × Clock) : RegularPath (sample z) := by
  constructor
  · intro t
    obtain ⟨u,h,hu⟩ := tick_flat z.2 t
    exact ⟨u,h,fun s hs hsu => congrArg z.1 (hu s hs hsu)⟩
  · intro t ht
    obtain ⟨u,h,k,hu⟩ := tick_left z.2 t ht
    exact ⟨u,h,z.1 k,fun s hs hsu => congrArg z.1 (hu s hs hsu)⟩

abbrev StepPath := {w : Path // RegularPath w}
def asStep (z : (ℕ → C) × Clock) : StepPath := ⟨sample z, sample_regular z⟩
theorem meas_step : Measurable asStep := meas_sample.subtype_mk

variable {α : Type} [DecidableEq α] [Countable α] {L : List α}

def timed (A : Regular L) (r : ℝ≥0) (x : Micro L) (μ : Measure Clock) : Measure Path :=
  ((counts A r x).prod μ).map sample

instance (A : Regular L) (r : ℝ≥0) (x : Micro L) (μ : Measure Clock) [IsProbabilityMeasure μ] :
    IsProbabilityMeasure (timed A r x μ) :=
  Measure.isProbabilityMeasure_map meas_sample.aemeasurable

/-- No Poisson assumption is needed for the equality, just a common independent law. -/
theorem path_equal (A B : Regular L) (r : ℝ≥0) (x y : Micro L) (hp : project x = project y)
    (μ : Measure Clock) : timed A r x μ = timed B r y μ := by
  unfold timed
  rw [counts_equal A B r x y hp]

theorem step_path_equal (A B : Regular L) (r : ℝ≥0) (x y : Micro L)
    (hp : project x = project y) (μ : Measure Clock) :
    ((counts A r x).prod μ).map asStep = ((counts B r y).prod μ).map asStep := by
  rw [counts_equal A B r x y hp]

theorem fdd_equal (A B : Regular L) (r : ℝ≥0) (x y : Micro L) (hp : project x = project y)
    (μ : Measure Clock) (m : ℕ) (t : Fin m → Time) :
    (timed A r x μ).map (fun w i => w (t i)) = (timed B r y μ).map (fun w i => w (t i)) := by
  rw [path_equal A B r x y hp μ]

/-- Same conclusion in the original D,N,U parametrization. -/
theorem rational_path_equal {A B : Regular L} {D N U : ℤ}
    (ha : Fits A D N U) (hb : Fits B D N U) (x y : Micro L) (hp : project x = project y)
    (μ : Measure Clock) :
    letI := row_markov ha
    letI := row_markov hb
    ((((chain (row A D N U) x).map (liftPath project)).prod μ).map sample) =
    ((((chain (row B D N U) y).map (liftPath project)).prod μ).map sample) := by
  letI := row_markov ha
  letI := row_markov hb
  rw [rational_counts_equal ha hb x y hp]

#print axioms PoissonLaw.marginal
#print axioms meas_sample
#print axioms sample_regular
#print axioms meas_step
#print axioms path_equal
#print axioms step_path_equal
#print axioms fdd_equal
#print axioms rational_path_equal
end ClockLift
