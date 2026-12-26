import Grid
import Truncation
import Vacancy

/-! End-to-end specialization to the original seven-vertex witnesses.
The remaining probabilistic input is a Poisson clock law at the stated speed.
No hypothesis giving a projected chain or a CTMC law as input is needed. -/
open MeasureTheory ProbabilityTheory Tournament
open scoped NNReal ENNReal
noncomputable section
namespace ClockLift

def graphA : Regular (List.finRange 7) where
  arc := arcA
  diag := arcA_diag
  opp := arcA_opp
  pos := by intro i j; unfold arcA; split <;> decide
  nodup := by decide
  degree := 3
  reg := fun i _ => arcA_regular i

def graphB : Regular (List.finRange 7) where
  arc := arcB
  diag := arcB_diag
  opp := arcB_opp
  pos := by intro i j; unfold arcB; split <;> decide
  nodup := by decide
  degree := 3
  reg := fun i _ => arcB_regular i

def full : Micro (List.finRange 7) :=
  ⟨⟨List.finRange 7, [], []⟩, by simp [State.labels]⟩

theorem seven_poisson (r : ℝ≥0) (hr : 0 < r) {μ : Measure Clock}
    (clock : PoissonLaw (intensity 7 r) μ) (t : Time) (ht : 0 < t) :
    let A := timed graphA r full μ
    let B := timed graphB r full μ
    IsProbabilityMeasure A ∧ IsProbabilityMeasure B ∧ A = B ∧
    (∀ (m : ℕ) (ts : Fin m → Time),
      A.map (fun w i => w (ts i)) = B.map (fun w i => w (ts i))) ∧
    A.map (report 7 t) = B.map (report 7 t) ∧ 0 < A (vacantAt t) ∧
    givenVacancy A 7 t = givenVacancy B 7 t ∧ IsProbabilityMeasure (givenVacancy A 7 t) ∧
    A {w | (t : ℝ≥0∞) < hit 1 w} = ENNReal.ofReal (Real.exp (-(r : ℝ)*7*t)) := by
  haveI := clock.prob
  have hc : PoissonLaw (intensity (List.finRange 7).length r) μ := clock
  have hv := vacancy_positive graphA r hr full hc t ht
  have cc := conditional_equal graphA graphB r full full rfl μ 7 t hv.ne'
  refine ⟨inferInstance,inferInstance,path_equal graphA graphB r full full rfl μ,
    fdd_equal graphA graphB r full full rfl μ, reported_equal graphA graphB r full full rfl μ 7 t,
    hv, cc.1, cc.2, ?_⟩
  have hn : (project full).2 = 7 := by decide
  simpa only [hn, Nat.cast_ofNat] using first_survival graphA r full hc t

#print axioms seven_poisson
end ClockLift
