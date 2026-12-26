import Mathlib.Probability.Kernel.IonescuTulcea.Traj
import Mathlib.Probability.Process.FiniteDimensionalLaws

/-!
Strong lumpability for an entire discrete trajectory.  All path measures below
are constructed using Ionescu–Tulcea, not postulated as matching cylinders.
-/
open MeasureTheory ProbabilityTheory Finset Preorder Function
open scoped ENNReal
noncomputable section
namespace ClockLift
variable {X Y : Type} [MeasurableSpace X] [MeasurableSpace Y]

def history (K : Kernel X X) (n : ℕ) : Kernel (↥(Iic n) → X) X :=
  K.comap (fun z => z ⟨n, mem_Iic.mpr le_rfl⟩) (measurable_pi_apply _)

instance (K : Kernel X X) [IsMarkovKernel K] (n : ℕ) :
    IsMarkovKernel (history K n) := by unfold history; infer_instance

def chain (K : Kernel X X) [IsMarkovKernel K] (x : X) : Measure (ℕ → X) :=
  Kernel.traj (X := fun _ => X) (history K) 0 (fun _ => x)

instance (K : Kernel X X) [IsMarkovKernel K] (x : X) :
    IsProbabilityMeasure (chain K x) := by unfold chain; infer_instance

def liftPath (p : X → Y) (z : ℕ → X) : ℕ → Y := p ∘ z

theorem measurable_liftPath {p : X → Y} (hp : Measurable p) :
    Measurable (liftPath p) :=
  measurable_pi_lambda _ fun i => hp.comp (measurable_pi_apply i)

def avg (K : Kernel X X) (a b : ℕ) (f : (ℕ → X) → ℝ≥0∞) :=
  Kernel.lmarginalPartialTraj (X := fun _ => X) (history K) a b f

theorem avg_next (K : Kernel X X) [IsMarkovKernel K] (a : ℕ)
    {f : (ℕ → X) → ℝ≥0∞} (hf : Measurable f) (z : ℕ → X) :
    avg K a (a+1) f z = ∫⁻ u, f (update z (a+1) u) ∂K (z a) :=
  Kernel.lmarginalPartialTraj_succ (X := fun _ => X) (κ := history K) a hf z

theorem avg_succ (K : Kernel X X) (n : ℕ) {f : (ℕ → X) → ℝ≥0∞} (hf : Measurable f) :
    avg K 0 (n+1) f = avg K 0 n (avg K n (n+1) f) :=
  (Kernel.lmarginalPartialTraj_self (X := fun _ => X) (κ := history K)
    (Nat.zero_le n) (Nat.le_succ n) hf).symm

theorem avg_project (K : Kernel X X) (L : Kernel Y Y)
    [IsMarkovKernel K] [IsMarkovKernel L] {p : X → Y} (hp : Measurable p)
    (step : ∀ x, (K x).map p = L (p x)) (n : ℕ)
    (f : (ℕ → Y) → ℝ≥0∞) (hf : Measurable f) :
    avg K 0 n (f ∘ liftPath p) = avg L 0 n f ∘ liftPath p := by
  have hfp := hf.comp (measurable_liftPath hp)
  induction n generalizing f with
  | zero =>
    unfold avg
    rw [Kernel.lmarginalPartialTraj_le _ le_rfl hfp, Kernel.lmarginalPartialTraj_le _ le_rfl hf]
  | succ n ih =>
    have h : avg K n (n+1) (f ∘ liftPath p) = avg L n (n+1) f ∘ liftPath p := by
      funext z
      rw [avg_next K n hfp, comp_apply, avg_next L n hf]
      change _ = ∫⁻ u, f (update (liftPath p z) (n+1) u) ∂L (p (z n))
      rw [← step, lintegral_map (f := fun u => f (update (liftPath p z) (n+1) u)) (hf.comp (measurable_update _)) hp]
      apply lintegral_congr
      intro u
      simp only [comp_apply]
      apply congrArg f
      funext i
      by_cases h : i = n + 1
      · subst i; simp [liftPath]
      · simp [liftPath, update_of_ne h]
    have hm : Measurable (avg L n (n+1) f) :=
      Kernel.measurable_lmarginalPartialTraj (X := fun _ => Y) (κ := history L) _ _ hf
    rw [avg_succ K n hfp, avg_succ L n hf, h]
    exact ih _ hm (hm.comp (measurable_liftPath hp))

theorem avg_restrict (K : Kernel X X) [IsMarkovKernel K] (x : X) (n : ℕ)
    (f : (↥(Iic n) → X) → ℝ≥0∞) (hf : Measurable f) :
    (∫⁻ z, f (frestrictLe (π := fun _ => X) n z) ∂chain K x) =
      avg K 0 n (f ∘ frestrictLe n) (fun _ => x) := by
  rw [← lintegral_map hf (measurable_frestrictLe n)]
  unfold chain avg Kernel.lmarginalPartialTraj
  rw [Kernel.traj_map_frestrictLe_apply]
  simp only [comp_apply, frestrictLe, restrict_updateFinset]
  rfl

/-- One-step projection commutes with the entire probability law. -/
theorem chain_project (K : Kernel X X) (L : Kernel Y Y)
    [IsMarkovKernel K] [IsMarkovKernel L] {p : X → Y} (hp : Measurable p)
    (step : ∀ x, (K x).map p = L (p x)) (x : X) :
    (chain K x).map (liftPath p) = chain L (p x) := by
  have hK := measurable_liftPath hp
  let ν := chain L (p x)
  let family := fun (I : Finset ℕ) => ν.map (I.restrict (π := fun _ => Y))
  have hpj : IsProjectiveMeasureFamily (α := fun _ => Y) family :=
    isProjectiveMeasureFamily_map_restrict (P := ν) (𝓧 := fun _ : ℕ => Y)
      (X := fun i z => z i) (fun i => (measurable_pi_apply i).aemeasurable)
  have hν : IsProjectiveLimit (α := fun _ => Y) ν family := fun _ => rfl
  refine IsProjectiveLimit.unique ?_ hν
  rw [isProjectiveLimit_nat_iff hpj]
  intro n
  change _ = ν.map (frestrictLe n)
  apply Measure.ext_of_lintegral
  intro f hf
  let q := fun (v : ↥(Iic n) → X) => p ∘ v
  have hq : Measurable q := measurable_pi_lambda _ fun i => hp.comp (measurable_pi_apply i)
  have hm : Measurable (fun z : ℕ → Y => f (frestrictLe n z)) := hf.comp (measurable_frestrictLe (X := fun _ => Y) n)
  rw [lintegral_map hf (measurable_frestrictLe n), lintegral_map hm hK,
      lintegral_map hf (measurable_frestrictLe n)]
  unfold ν
  rw [avg_restrict L (p x) n f hf]
  change (∫⁻ z, (f ∘ q) (frestrictLe n z) ∂chain K x) = _
  rw [avg_restrict K x n _ (hf.comp hq)]
  exact congrFun (avg_project K L hp step n _ hm) (fun _ => x)

#print axioms chain_project
end ClockLift
