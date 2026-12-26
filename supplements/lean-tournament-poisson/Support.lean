import TimeChange

/-! Almost-sure support of the pending count. Each tick removes zero or one
pending labels, and cannot reinstate a label. -/
open MeasureTheory ProbabilityTheory Tournament Finset Function
open scoped ENNReal NNReal
noncomputable section
namespace ClockLift
variable {X : Type} [MeasurableSpace X]

theorem integral_upto (K : Kernel X X) [IsMarkovKernel K] (x : X) (n : ℕ)
    (f : (ℕ → X) → ℝ≥0∞) (hf : Measurable f)
    (dep : ∀ z w : ℕ → X, (∀ i ≤ n, z i = w i) → f z = f w) :
    (∫⁻ z, f z ∂chain K x) = avg K 0 n f (fun _ => x) := by
  let g := fun y : ↥(Iic n) → X => f (updateFinset (fun _ => x) (Iic n) y)
  have hg : Measurable g := hf.comp measurable_updateFinset
  have he : f = g ∘ Preorder.frestrictLe n := by
    funext z
    apply dep
    intro i hi
    simp [updateFinset, mem_Iic.mpr hi, Preorder.frestrictLe]
  rw [he]
  exact avg_restrict K x n g hg

theorem chain_support [Countable X] [MeasurableSingletonClass X]
    (K : Kernel X X) [IsMarkovKernel K] (x : X) (R : X → X → Prop)
    (h : ∀ u, K u {v | ¬R u v} = 0) :
    ∀ᵐ z ∂chain K x, ∀ n : ℕ, R (z n) (z (n+1)) := by
  rw [ae_all_iff]
  intro n
  rw [ae_iff]
  let S := {z : ℕ → X | ¬R (z n) (z (n+1))}
  let f := S.indicator (1 : (ℕ → X) → ℝ≥0∞)
  have hs : MeasurableSet S :=
    (measurable_of_countable (fun p : X × X => ¬R p.1 p.2) |>.comp
      ((measurable_pi_apply (X := fun _ : ℕ => X) n).prodMk (measurable_pi_apply (n+1)))).setOf
  have hf : Measurable f := measurable_const.indicator hs
  let val := fun u v : X => ({p : X × X | ¬R p.1 p.2}.indicator (1 : X × X → ℝ≥0∞)) (u,v)
  have form (z : ℕ → X) : f z = val (z n) (z (n+1)) := by
    by_cases hr : R (z n) (z (n+1)) <;> simp [f, S, val, hr]
  have hd : ∀ z w : ℕ → X, (∀ i ≤ n+1, z i = w i) → f z = f w := by
    intro z w he
    rw [form, form, he n (by omega), he (n+1) le_rfl]
  have hz : avg K n (n+1) f = (fun _ => 0) := by
    funext z
    rw [avg_next _ _ hf]
    have eq : (fun u => f (update z (n+1) u)) =
        {u | ¬R (z n) u}.indicator (1 : X → ℝ≥0∞) := by
      funext u
      rw [form, update_of_ne (Nat.ne_of_lt (Nat.lt_succ_self n)), update_self]
      by_cases hr : R (z n) u <;> simp [val, hr]
    rw [eq, lintegral_indicator_one (Set.to_countable _).measurableSet, h]
  change chain K x S = 0
  rw [← lintegral_indicator_one hs, integral_upto K x (n+1) f hf hd, avg_succ K n hf, hz]
  exact lintegral_zero

def Drop (a b : C) : Prop := b.2 ≤ a.2 ∧ a.2 ≤ b.2 + 1

private theorem forbidden (n : ℕ) (k U : ℤ) (c : C) :
    coarse n k U (flag {b | ¬Drop c b}) c = 0 := by
  have ha : ∀ b, Drop c b → flag {b | ¬Drop c b} b = 0 := by
    intro b hb; simp [flag, hb]
  simp only [coarse, ha c (by unfold Drop; omega),
    ha (destination c.1 c.2 .activate) (by simp [Drop, destination]),
    ha (destination c.1 c.2 .seenRemoval) (by simp [Drop, destination]),
    ha (destination c.1 c.2 .firstRemoval) (by simp [Drop, destination]; omega)]
  simp

variable {α : Type} [DecidableEq α] [Countable α] {L : List α}

theorem row_support {A : Regular L} {D N U : ℤ} (h : Fits A D N U) (x : Micro L) :
    row A D N U x {y | ¬Drop (project x) (project y)} = 0 := by
  let E := {b | ¬Drop (project x) b}
  have he := (Set.to_countable E).measurableSet
  change row A D N U x (project ⁻¹' E) = 0
  rw [← Measure.map_apply (measurable_of_countable _) he, row_project h x E he]
  simp [scaledCoarse, E, forbidden, wt]

theorem physical_support (A : Regular L) (r : ℝ≥0) (x : Micro L) :
    physical A r x {y | ¬Drop (project x) (project y)} = 0 := by
  rw [physical_def, Measure.add_apply, Measure.smul_apply, Measure.smul_apply]
  unfold activation recovery actBound remBound
  rw [row_support (covers A 1 0 (by decide) (by decide)),
      row_support (covers A 0 1 (by decide) (by decide))]
  simp

theorem pending_support (A : Regular L) (r : ℝ≥0) (x : Micro L) :
    ∀ᵐ z ∂counts A r x, ∀ n : ℕ, Drop (z n) (z (n+1)) := by
  have hm : MeasurableSet {z : ℕ → C | ∀ n, Drop (z n) (z (n+1))} := by
    rw [Set.setOf_forall]
    exact MeasurableSet.iInter (fun n =>
      (measurable_of_countable (fun p : C × C => Drop p.1 p.2) |>.comp
        ((measurable_pi_apply (X := fun _ : ℕ => C) n).prodMk (measurable_pi_apply (n+1)))).setOf)
  rw [counts, ae_map_iff (measurable_liftPath (measurable_of_countable _)).aemeasurable hm]
  exact chain_support (physical A r) x (fun a b => Drop (project a) (project b))
    (physical_support A r)

#print axioms chain_support
#print axioms physical_support
#print axioms pending_support
end ClockLift
