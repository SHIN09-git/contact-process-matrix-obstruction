import Survival
import PoissonMix

/-! The survival probability of the first pending removal in physical time.
For p = 0 this gives probability one of no removal, as intended. -/
open MeasureTheory ProbabilityTheory
open scoped NNReal ENNReal
noncomputable section
namespace ClockLift

variable {α : Type} [DecidableEq α] [Countable α] {L : List α}

theorem initial_level (A : Regular L) (r : ℝ≥0) (x : Micro L) :
    ∀ᵐ z ∂counts A r x, (z 0).2 = (project x).2 := by
  rw [ae_iff]
  have he : {z : ℕ → C | ¬(z 0).2 = (project x).2} = (stay (level (project x).2) 0)ᶜ := by
    ext z; simp [stay, level]
  rw [he, prob_compl_eq_one_sub (stay_meas (Set.to_countable _).measurableSet 0), stay_counts]
  simp

theorem first_survival (A : Regular L) (r : ℝ≥0) (x : Micro L)
    {μ : Measure Clock} (hμ : PoissonLaw (intensity L.length r) μ) (t : Time) :
    timed A r x μ {w | (t : ℝ≥0∞) < hit 1 w} =
      ENNReal.ofReal (Real.exp (-(r : ℝ) * (project x).2 * t)) := by
  haveI := hμ.prob
  let p := (project x).2
  have hp : ∀ᵐ z ∂(counts A r x).prod μ, ∀ n, Drop (z.1 n) (z.1 (n+1)) :=
    Measure.quasiMeasurePreserving_fst.ae (pending_support A r x)
  have hs : ∀ᵐ z ∂(counts A r x).prod μ, (z.1 0).2 = p :=
    Measure.quasiMeasurePreserving_fst.ae (initial_level A r x)
  have eq : sample ⁻¹' {w | (t : ℝ≥0∞) < hit 1 w} =ᵐ[(counts A r x).prod μ]
      {z | z.1 ∈ stay (level p) (z.2.tick t)} := by
    filter_upwards [hp, hs, hit_semantics A r x μ] with z hz h0 he
    apply propext
    change (t : ℝ≥0∞) < hit 1 (sample z) ↔ ∀ i ≤ z.2.tick t, (z.1 i).2 = p
    rw [← not_le, he 1 t]
    simp only [sample, tick_zero]
    have hd : Antitone (fun i => (z.1 i).2) := antitone_nat_of_succ_le fun i => (hz i).1
    constructor
    · intro ht i hi
      have h₁ : (z.1 (z.2.tick t)).2 ≤ (z.1 i).2 := hd hi
      have h₂ : (z.1 i).2 ≤ (z.1 0).2 := hd (Nat.zero_le _)
      omega
    · intro h
      rw [h _ le_rfl, h0]; omega
  have hm : MeasurableSet {w | (t : ℝ≥0∞) < hit 1 w} := (meas_hit 1) measurableSet_Ioi
  rw [timed, Measure.map_apply meas_sample hm, measure_congr eq,
    clock_mix _ hμ t (stay (level p)) (stay_meas (Set.to_countable _).measurableSet)]
  unfold p
  simp_rw [stay_counts]
  have hq : 0 ≤ survival L.length (project x).2 r := by
    rw [← no_drop A r _ x rfl]
    exact ENNReal.toReal_nonneg
  rw [poisson_pgf _ _ hq]
  congr 2
  change (speed L.length r * (t : ℝ)) * (survival _ _ _ - 1) = _
  unfold survival
  have hv := (speed_pos L.length r).ne'
  field_simp
  ring

#print axioms initial_level
#print axioms first_survival
end ClockLift
