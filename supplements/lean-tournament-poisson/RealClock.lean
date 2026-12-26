import Rows

/-!
An exact real-clock extension. Uniformize the activation-only and recovery-only
generators separately and mix the two stochastic rows with a REAL weight.
No rational approximation of the physical clock is needed.
-/
open MeasureTheory ProbabilityTheory Tournament Tournament.State
open scoped ENNReal NNReal
noncomputable section
namespace ClockLift
open Classical

def actBound (n : ℕ) := coveringRate 1 0 n
def remBound (n : ℕ) := coveringRate 0 1 n

lemma act_pos (n : ℕ) : (0 : ℝ) < actBound n := by
  exact_mod_cast coveringRate_pos 1 0 n (by decide) (by decide)

lemma rem_pos (n : ℕ) : (0 : ℝ) < remBound n := by
  exact_mod_cast coveringRate_pos 0 1 n (by decide) (by decide)

def speed (n : ℕ) (r : ℝ≥0) : ℝ := (actBound n : ℝ) + r * (remBound n : ℝ)

lemma speed_pos (n : ℕ) (r : ℝ≥0) : 0 < speed n r :=
  add_pos_of_pos_of_nonneg (act_pos n) (mul_nonneg r.2 (rem_pos n).le)

def intensity (n : ℕ) (r : ℝ≥0) : ℝ≥0 := ⟨speed n r, (speed_pos n r).le⟩
def pa (n : ℕ) (r : ℝ≥0) : ℝ := (actBound n : ℝ) / speed n r
def pr (n : ℕ) (r : ℝ≥0) : ℝ := r * (remBound n : ℝ) / speed n r

lemma pa_nn (n : ℕ) (r : ℝ≥0) : 0 ≤ pa n r :=
  div_nonneg (act_pos n).le (speed_pos n r).le

lemma pr_nn (n : ℕ) (r : ℝ≥0) : 0 ≤ pr n r :=
  div_nonneg (mul_nonneg r.2 (rem_pos n).le) (speed_pos n r).le

lemma shares (n : ℕ) (r : ℝ≥0) : pa n r + pr n r = 1 := by
  rw [pa, pr, ← add_div]; exact div_self (speed_pos n r).ne'

variable {α : Type} [DecidableEq α] [Countable α] {L : List α}

def activation (A : Regular L) := row A 1 0 (actBound L.length)
def recovery (A : Regular L) := row A 0 1 (remBound L.length)

instance (A : Regular L) : IsMarkovKernel (activation A) :=
  row_markov (covers A 1 0 (by decide) (by decide))

instance (A : Regular L) : IsMarkovKernel (recovery A) :=
  row_markov (covers A 0 1 (by decide) (by decide))

def physical (A : Regular L) (r : ℝ≥0) : Kernel (Micro L) (Micro L) where
  toFun x := ENNReal.ofReal (pa L.length r) • activation A x +
    ENNReal.ofReal (pr L.length r) • recovery A x
  measurable' := measurable_of_countable _

theorem physical_def (A : Regular L) (r : ℝ≥0) (x : Micro L) :
    physical A r x = ENNReal.ofReal (pa L.length r) • activation A x +
      ENNReal.ofReal (pr L.length r) • recovery A x := rfl

instance physical_markov (A : Regular L) (r : ℝ≥0) : IsMarkovKernel (physical A r) := by
  refine ⟨fun x => ⟨?_⟩⟩
  rw [physical_def, Measure.add_apply, Measure.smul_apply, Measure.smul_apply,
    smul_eq_mul, smul_eq_mul, measure_univ, measure_univ, mul_one, mul_one,
    ← ENNReal.ofReal_add (pa_nn _ _) (pr_nn _ _), shares, ENNReal.ofReal_one]

/-- Physical generator on every microscopic event. The two integer operators
are the activation part and the unit-recovery part, respectively. -/
def generator (A : Regular L) (r : ℝ≥0) (f : State α → ℤ) (m : State α) : ℝ :=
  (fine A.arc 0 0 f m : ℝ) + r * ((fine A.arc 1 0 f m : ℝ) - (fine A.arc 0 0 f m : ℝ))

omit [Countable α] in
private lemma shifted (a : α → α → ℤ) (k U : ℤ) (f : State α → ℤ) (m : State α) :
    fine a k U f m = fine a k 0 f m + U * f m := by
  unfold fine
  dsimp
  ring

theorem generator_test (A : Regular L) (r : ℝ≥0) (x : Micro L) (E : Set (Micro L))
    (f : State α → ℤ) (hf : ∀ y : Micro L, f y.1 = flag E y) :
    speed L.length r * ((physical A r x E).toReal - (flag E x : ℝ)) =
      generator A r f x.1 := by
  have ha : (activation A x E).toReal =
      ((fine A.arc 0 0 f x.1 : ℝ) + actBound L.length * (f x.1 : ℝ)) / actBound L.length := by
    rw [activation, actBound, row_value (covers A 1 0 (by decide) (by decide)) x E f hf]
    simp [scaledFine, shifted A.arc 0 (coveringRate 1 0 L.length)]
  have hr : (recovery A x E).toReal =
      (-(fine A.arc 0 0 f x.1 : ℝ) + ((fine A.arc 1 0 f x.1 : ℝ) +
      remBound L.length * (f x.1 : ℝ))) / remBound L.length := by
    rw [recovery, remBound, row_value (covers A 0 1 (by decide) (by decide)) x E f hf]
    simp [scaledFine, shifted A.arc 1 (coveringRate 0 1 L.length)]
  rw [physical_def, Measure.add_apply, Measure.smul_apply, Measure.smul_apply,
    smul_eq_mul, smul_eq_mul, ENNReal.toReal_add
      (ENNReal.mul_ne_top ENNReal.ofReal_ne_top (measure_ne_top _ _))
      (ENNReal.mul_ne_top ENNReal.ofReal_ne_top (measure_ne_top _ _)),
    ENNReal.toReal_mul, ENNReal.toReal_mul, ENNReal.toReal_ofReal (pa_nn _ _),
    ENNReal.toReal_ofReal (pr_nn _ _), ha, hr, ← hf x]
  unfold generator
  change _ = (fine A.arc 0 0 f x.1 : ℝ) + r * ((fine A.arc 1 0 f x.1 : ℝ) - (fine A.arc 0 0 f x.1 : ℝ))
  have h₁ := (act_pos L.length).ne'
  have h₂ := (rem_pos L.length).ne'
  have h₃ := (speed_pos L.length r).ne'
  unfold pa pr
  field_simp
  unfold speed
  ring

theorem generator_identity (A : Regular L) (r : ℝ≥0) (x : Micro L) (E : Set (Micro L)) :
    speed L.length r * ((physical A r x E).toReal - (flag E x : ℝ)) =
      generator A r (extendFlag x E) x.1 :=
  generator_test A r x E _ (extendFlag_val x E)

theorem physical_equal (A B : Regular L) (r : ℝ≥0) (x y : Micro L) (h : project x = project y) :
    (physical A r x).map project = (physical B r y).map project := by
  have hp : Measurable (project (L := L)) := measurable_of_countable _
  rw [physical_def, physical_def, Measure.map_add _ _ hp, Measure.map_add _ _ hp]
  simp only [Measure.map_smul, activation, recovery, actBound, remBound,
    row_equal (covers A 1 0 (by decide) (by decide)) (covers B 1 0 (by decide) (by decide)) x y h,
    row_equal (covers A 0 1 (by decide) (by decide)) (covers B 0 1 (by decide) (by decide)) x y h]

/-- Extend a projected row arbitrarily off the range. No such state is used. -/
def quotientRow (K : Kernel (Micro L) (Micro L)) : Kernel C C where
  toFun c := if h : ∃ x : Micro L, project x = c then
    (K h.choose).map project else Measure.dirac c
  measurable' := measurable_of_countable _

instance (K : Kernel (Micro L) (Micro L)) [IsMarkovKernel K] :
    IsMarkovKernel (quotientRow K) := by
  constructor
  intro c
  unfold quotientRow
  change IsProbabilityMeasure (if h : ∃ x : Micro L, project x = c then
    (K h.choose).map project else Measure.dirac c)
  split
  · exact Measure.isProbabilityMeasure_map (measurable_of_countable _).aemeasurable
  · infer_instance

omit [DecidableEq α] in
theorem via_quotient (K M : Kernel (Micro L) (Micro L)) [IsMarkovKernel K] [IsMarkovKernel M]
    (h : ∀ x y : Micro L, project x = project y → (K x).map project = (M y).map project)
    (x : Micro L) :
    (chain K x).map (liftPath project) = chain (quotientRow M) (project x) := by
  refine chain_project K (quotientRow M) (measurable_of_countable _) ?_ x
  intro z
  have hz : ∃ y : Micro L, project y = project z := ⟨z,rfl⟩
  change _ = if h : ∃ y : Micro L, project y = project z then
    (M h.choose).map project else Measure.dirac (project z)
  rw [dif_pos hz]
  exact h z _ hz.choose_spec.symm

def counts (A : Regular L) (r : ℝ≥0) (x : Micro L) : Measure (ℕ → C) :=
  (chain (physical A r) x).map (liftPath project)

instance (A : Regular L) (r : ℝ≥0) (x : Micro L) : IsProbabilityMeasure (counts A r x) :=
  Measure.isProbabilityMeasure_map (measurable_liftPath (measurable_of_countable _)).aemeasurable

theorem counts_equal (A B : Regular L) (r : ℝ≥0) (x y : Micro L) (hp : project x = project y) :
    counts A r x = counts B r y := by
  unfold counts
  rw [via_quotient _ _ (physical_equal A A r), via_quotient _ _ (physical_equal B A r), hp]

theorem rational_counts_equal {A B : Regular L} {D N U : ℤ}
    (ha : Fits A D N U) (hb : Fits B D N U) (x y : Micro L) (hp : project x = project y) :
    letI := row_markov ha
    letI := row_markov hb
    (chain (row A D N U) x).map (liftPath project) =
      (chain (row B D N U) y).map (liftPath project) := by
  letI := row_markov ha
  letI := row_markov hb
  rw [via_quotient _ _ (row_equal ha ha), via_quotient _ _ (row_equal hb ha), hp]

#print axioms physical_markov
#print axioms generator_identity
#print axioms counts_equal
#print axioms rational_counts_equal
end ClockLift
