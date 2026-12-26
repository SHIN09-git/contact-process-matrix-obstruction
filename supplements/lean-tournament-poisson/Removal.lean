import Support

/-! Sorted first removals, jointly with endpoint vacancy.  The rational-time
infimum gives a measurable map on the ambient coordinate space, even on
exceptional paths. No first removal is encoded by infinity. -/
open MeasureTheory ProbabilityTheory
open scoped ENNReal NNReal
noncomputable section
namespace ClockLift

def ratTime (q : ℚ) : Time := Real.toNNReal q
def hit (j : ℕ) (w : Path) : ℝ≥0∞ :=
  ⨅ q : ℚ, if (w (ratTime q)).2 + j ≤ (w 0).2 then (ratTime q : ℝ≥0∞) else ⊤

theorem meas_hit (j : ℕ) : Measurable (hit j) := by
  unfold hit
  refine Measurable.iInf fun q => Measurable.ite ?_ measurable_const measurable_const
  exact ((measurable_of_countable (fun p : C × C => p.1.2 + j ≤ p.2.2)).comp
    ((measurable_pi_apply (X := fun _ : Time => C) (ratTime q)).prodMk (measurable_pi_apply 0))).setOf

theorem hit_le_iff {w : Path} (reg : RegularPath w) (anti : Antitone (fun t => (w t).2))
    (j : ℕ) (t : Time) :
    hit j w ≤ (t : ℝ≥0∞) ↔ (w t).2 + j ≤ (w 0).2 := by
  constructor
  · intro h
    by_contra bad
    obtain ⟨u,hu,flat⟩ := reg.1 t
    have lb : (u : ℝ≥0∞) ≤ hit j w := by
      apply le_iInf
      intro q
      split
      next hq =>
        rw [ENNReal.coe_le_coe]
        by_contra! hlt
        have hmono : (w t).2 ≤ (w (ratTime q)).2 := by
          rcases le_total (ratTime q) t with hqt | htq
          · exact anti hqt
          · rw [flat _ htq hlt]
        omega
      next => exact le_top
    exact hu.not_ge (ENNReal.coe_le_coe.mp (lb.trans h))
  · intro h
    by_contra! bad
    obtain ⟨q,_,hlo,hhi⟩ := ENNReal.lt_iff_exists_rat_btwn.mp bad
    have hq : (w (ratTime q)).2 + j ≤ (w 0).2 :=
      (Nat.add_le_add_right (anti (ENNReal.coe_lt_coe.mp hlo).le) _).trans h
    apply hhi.not_ge
    unfold hit
    exact iInf_le_of_le q (by rw [if_pos hq]; exact le_rfl)

lemma hit_tick {z : ℕ → C} (c : Clock) (h : ∀ n, Drop (z n) (z (n+1))) (j k : ℕ) :
    hit j (sample (z,c)) ≤ (c.atTick k : ℝ≥0∞) ↔ (z k).2 + j ≤ (z 0).2 := by
  have hd : Antitone (fun n => (z n).2) := antitone_nat_of_succ_le fun n => (h n).1
  rw [hit_le_iff (sample_regular (z,c)) (fun _ _ ht => hd (tick_mono c ht))]
  simp [sample, tick_zero, tick_exact]

/-- A drop at the kth tick identifies its time exactly, not merely its CDF. -/
theorem hit_at_drop {z : ℕ → C} (c : Clock) (h : ∀ n, Drop (z n) (z (n+1)))
    {j k : ℕ} (before : (z 0).2 < (z k).2 + j) (after : (z (k+1)).2 + j ≤ (z 0).2) :
    hit j (sample (z,c)) = (c.atTick (k+1) : ℝ≥0∞) := by
  refine le_antisymm ((hit_tick c h j (k+1)).mpr after) ?_
  have hd : Antitone (fun n => (z n).2) := antitone_nat_of_succ_le fun n => (h n).1
  apply le_iInf
  intro q
  split
  next hq =>
    simp only [sample, tick_zero] at hq
    apply ENNReal.coe_le_coe.mpr
    apply (c.reads _ _).mp
    by_contra! lt
    have hh : (z k).2 ≤ (z (c.tick (ratTime q))).2 := hd (Nat.le_of_lt_succ lt)
    omega
  next => exact le_top

def sortedTimes (p : ℕ) (w : Path) (i : Fin p) := hit (i.val+1) w
def vacantAt (t : Time) : Set Path := {w | (w t).1 = 0}

theorem meas_sorted (p : ℕ) : Measurable (sortedTimes p) :=
  measurable_pi_lambda _ fun i => meas_hit (i.val+1)

theorem meas_vacant (t : Time) : MeasurableSet (vacantAt t) :=
  ((measurable_of_countable (fun b : C => b.1 = 0)).comp
    (measurable_pi_apply (X := fun _ : Time => C) t)).setOf

def report (p : ℕ) (t : Time) (w : Path) : (Fin p → ℝ≥0∞) × Prop :=
  (sortedTimes p w, w ∈ vacantAt t)

theorem meas_report (p : ℕ) (t : Time) : Measurable (report p t) :=
  (meas_sorted p).prodMk (measurable_mem.mpr (meas_vacant t))

variable {α : Type} [DecidableEq α] [Countable α] {L : List α}

theorem hit_semantics (A : Regular L) (r : ℝ≥0) (x : Micro L)
    (μ : Measure Clock) [IsProbabilityMeasure μ] :
    ∀ᵐ z ∂(counts A r x).prod μ, ∀ (j : ℕ) (t : Time),
      hit j (sample z) ≤ (t : ℝ≥0∞) ↔ (sample z t).2 + j ≤ (sample z 0).2 := by
  have hp : ∀ᵐ z ∂(counts A r x).prod μ, ∀ n, Drop (z.1 n) (z.1 (n+1)) :=
    Measure.quasiMeasurePreserving_fst.ae (pending_support A r x)
  filter_upwards [hp] with z hz
  have hd : Antitone (fun n => (z.1 n).2) := antitone_nat_of_succ_le fun n => (hz n).1
  exact hit_le_iff (sample_regular z) (fun _ _ ht => hd (tick_mono z.2 ht))

theorem reported_equal (A B : Regular L) (r : ℝ≥0) (x y : Micro L)
    (h : project x = project y) (μ : Measure Clock) (p : ℕ) (t : Time) :
    (timed A r x μ).map (report p t) = (timed B r y μ).map (report p t) := by
  rw [path_equal A B r x y h μ]

def givenVacancy (ν : Measure Path) (p : ℕ) (t : Time) :=
  ((ν (vacantAt t))⁻¹ • ν.restrict (vacantAt t)).map (sortedTimes p)

theorem conditional_equal (A B : Regular L) (r : ℝ≥0) (x y : Micro L)
    (h : project x = project y) (μ : Measure Clock) [IsProbabilityMeasure μ]
    (p : ℕ) (t : Time) (hv : timed A r x μ (vacantAt t) ≠ 0) :
    givenVacancy (timed A r x μ) p t = givenVacancy (timed B r y μ) p t ∧
      IsProbabilityMeasure (givenVacancy (timed A r x μ) p t) := by
  refine ⟨by rw [path_equal A B r x y h μ], ?_⟩
  unfold givenVacancy
  haveI : IsProbabilityMeasure ((timed A r x μ (vacantAt t))⁻¹ •
      (timed A r x μ).restrict (vacantAt t)) := by
    constructor
    rw [Measure.smul_apply, smul_eq_mul, Measure.restrict_apply_univ]
    exact ENNReal.inv_mul_cancel hv (measure_ne_top _ _)
  exact Measure.isProbabilityMeasure_map (meas_sorted p).aemeasurable

#print axioms meas_hit
#print axioms hit_le_iff
#print axioms hit_at_drop
#print axioms hit_semantics
#print axioms meas_report
#print axioms reported_equal
#print axioms conditional_equal
end ClockLift
