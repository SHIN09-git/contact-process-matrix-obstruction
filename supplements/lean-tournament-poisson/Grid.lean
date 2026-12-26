import TimeChange

/-! Multitime uniformization on an ordered grid, including zero-length gaps.
Random indices are cumulative counts. The independent Poisson variables are
the increments, not the indices. -/
open MeasureTheory ProbabilityTheory Function Finset
open scoped ENNReal NNReal
noncomputable section
namespace ClockLift
variable {m : ℕ}

def incr (t : Fin (m+1) → Time) (c : Clock) (i : Fin m) : ℕ :=
  c.tick (t i.succ) - c.tick (t i.castSucc)

def cumulative (k : Fin m → ℕ) (i : Fin (m+1)) : ℕ :=
  ∑ j : Fin m, if j.val < i.val then k j else 0

theorem grid_index (t : Fin (m+1) → Time) (ht : Monotone t) (h0 : t 0 = 0)
    (c : Clock) (i : Fin (m+1)) :
    cumulative (incr t c) i = c.tick (t i) := by
  induction i using Fin.induction with
  | zero => simp [cumulative, h0, tick_zero]
  | succ i ih =>
    have hm := tick_mono c (ht (show i.castSucc ≤ i.succ from Nat.le_succ i.val))
    have hg (j : Fin m) :
        (if j.val < i.succ.val then incr t c j else 0) =
        (if j.val < i.castSucc.val then incr t c j else 0) +
        (if i = j then incr t c i else 0) := by
      by_cases he : i = j
      · subst j; simp
      · have hne : i.val ≠ j.val := fun h => he (Fin.ext h)
        simp only [Fin.val_succ, show i.castSucc.val = i.val from rfl, if_neg he]
        split_ifs <;> omega
    unfold cumulative at ih ⊢
    simp_rw [hg]
    rw [sum_add_distrib, ih, sum_ite_eq, if_pos (mem_univ i), incr]
    omega

def gridMass (v : Time) (t : Fin (m+1) → Time) (k : Fin m → ℕ) :=
  ∏ i, poissonPMF (v * (t i.succ - t i.castSucc)) (k i)

def gridEvent (k : Fin m → ℕ) (E : Set (Fin (m+1) → C)) : Set (ℕ → C) :=
  {z | (fun i => z (cumulative k i)) ∈ E}

theorem poisson_grid (ν : Measure (ℕ → C)) {μ : Measure Clock} {v : Time} (h : PoissonLaw v μ)
    (t : Fin (m+1) → Time) (ht : Monotone t) (h0 : t 0 = 0)
    (E : Set (Fin (m+1) → C)) :
    ((ν.prod μ).map sample) {w | (fun i => w (t i)) ∈ E} =
    ∑' k : Fin m → ℕ, ν (gridEvent k E) * gridMass v t k := by
  haveI := h.prob
  have me : MeasurableSet E := (Set.to_countable _).measurableSet
  have obs : Measurable (fun w : Path => fun i => w (t i)) :=
    measurable_pi_lambda _ fun i => measurable_pi_apply _
  have mi : Measurable (incr t) := by
    apply measurable_pi_lambda
    intro i
    exact (meas_tick _).sub (meas_tick _)
  let F := fun k => incr t ⁻¹' {k}
  have mf (k) : MeasurableSet (F k) := mi (measurableSet_singleton _)
  have val (k) : μ (F k) = gridMass v t k := by
    have eq : F k = {c | ∀ i, incr t c i = k i} := by
      ext c; exact funext_iff
    rw [eq]
    exact h.increments m (fun i => t i.castSucc) (fun i => t i.succ)
      (fun i => ht (show i.castSucc ≤ i.succ from Nat.le_succ i.val))
      (fun i j hij => ht (show i.succ ≤ j.castSucc from hij)) k
  have mg (k : Fin m → ℕ) : MeasurableSet (gridEvent k E) :=
    (measurable_pi_lambda (fun z : ℕ → C => fun i => z (cumulative k i)) fun _ =>
      measurable_pi_apply _) me
  have eq : sample ⁻¹' {w | (fun i => w (t i)) ∈ E} =
      ⋃ k : Fin m → ℕ, gridEvent k E ×ˢ F k := by
    ext z
    simp [F, gridEvent, grid_index t ht h0, sample]
  have hd : Pairwise (Disjoint on (fun k => gridEvent k E ×ˢ F k)) := by
    intro i j hij
    apply Set.disjoint_left.mpr
    intro z hi hj
    exact hij ((show incr t z.2 = i from hi.2).symm.trans hj.2)
  have hs : MeasurableSet {w : Path | (fun i => w (t i)) ∈ E} := obs me
  rw [Measure.map_apply meas_sample hs, eq, measure_iUnion hd (fun k => (mg k).prod (mf k))]
  exact tsum_congr fun i => by rw [Measure.prod_prod, val]

#print axioms grid_index
#print axioms poisson_grid
end ClockLift
