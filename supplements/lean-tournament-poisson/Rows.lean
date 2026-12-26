import RationalSkeleton
import Trajectories
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp

/-!
The same microscopic moves as in RationalSkeleton, now as genuine probability
kernels. Labels always form the prescribed permutation. The integer test
identity is checked on arbitrary sets of counts, including the whole space.
-/
open MeasureTheory ProbabilityTheory Tournament Tournament.State
open scoped ENNReal NNReal
noncomputable section
namespace ClockLift
open Classical

abbrev C := ℕ × ℕ

def wt (n : ℤ) : ℝ≥0∞ := ENNReal.ofReal n

private def represents {X : Type} [MeasurableSpace X]
    (e : Set X) (μ : Measure X) (z : ℤ) : Prop :=
  0 ≤ z ∧ μ e = wt z

private lemma repAdd {X : Type} [MeasurableSpace X]
    {e : Set X} {μ ν : Measure X} {m n : ℤ}
    (h : represents e μ m) (k : represents e ν n) : represents e (μ + ν) (m+n) := by
  refine ⟨add_nonneg h.1 k.1, ?_⟩
  rw [Measure.add_apply, h.2, k.2]
  unfold wt
  rw [Int.cast_add, ENNReal.ofReal_add (by exact_mod_cast h.1) (by exact_mod_cast k.1)]

private lemma repMul {X : Type} [MeasurableSpace X]
    {e : Set X} {μ : Measure X} {m n : ℤ}
    (h : 0 ≤ m) (k : represents e μ n) : represents e (wt m • μ) (m*n) := by
  refine ⟨mul_nonneg h k.1, ?_⟩
  rw [Measure.smul_apply, smul_eq_mul, k.2]
  unfold wt
  rw [Int.cast_mul, ENNReal.ofReal_mul (by exact_mod_cast h)]

private def rowsum {α X : Type} [MeasurableSpace X] (f : α → Measure X) : List α → Measure X
  | [] => 0
  | x :: xs => f x + rowsum f xs

private lemma repList {α X : Type} [MeasurableSpace X]
    {e : Set X} {f : α → Measure X} {g : α → ℤ} {l : List α}
    (h : ∀ i ∈ l, represents e (f i) (g i)) : represents e (rowsum f l) (su g l) := by
  induction l with
  | nil => simp [represents, rowsum, su, wt]
  | cons a l ih => exact repAdd (h a (by simp)) (ih fun i hi => h i (by simp [hi]))

structure Regular {α : Type} (L : List α) where
  arc : α → α → ℤ
  diag : ∀ i, arc i i = 0
  opp : ∀ i j, i ≠ j → arc i j + arc j i = 1
  pos : ∀ i j, 0 ≤ arc i j
  nodup : L.Nodup
  degree : ℤ
  reg : ∀ i ∈ L, su (arc i) L = degree

variable {α : Type} {L : List α}

abbrev Micro (L : List α) := {x : State α // x.labels.Perm L}

instance stMeas : MeasurableSpace (State α) := ⊤
instance stSingleton : MeasurableSingletonClass (State α) := ⟨fun _ => trivial⟩
instance stCount [Countable α] : Countable (State α) :=
  Function.Injective.countable (f := fun s => (s.pending, s.seen, s.vacant))
    (by rintro ⟨a,b,c⟩ ⟨d,e,f⟩ h; simp_all)

def project (x : Micro L) : C := x.1.count

-- The fallback is unreachable on every move in the row (see raw_test).
private def checked (x : Micro L) (m : State α) : Micro L :=
  if h : m.labels.Perm L then ⟨m,h⟩ else x

def flag {X : Type} (E : Set X) (c : X) : ℤ := if c ∈ E then 1 else 0

private lemma repPoint (x : Micro L) (E : Set (Micro L)) (f : State α → ℤ)
    (hf : ∀ y : Micro L, f y.1 = flag E y) (m : State α) (h : m.labels.Perm L) :
    represents E (Measure.dirac (checked x m)) (f m) := by
  rw [hf ⟨m,h⟩]
  by_cases he : (⟨m,h⟩ : Micro L) ∈ E <;> simp [represents, flag, wt, checked, h, he]

variable [DecidableEq α]

def hold (A : Regular L) (D N U : ℤ) (m : State α) : ℤ :=
  U - D * cut A.arc m.occupied m.vacant - N * ((m.seen.length : ℤ) + m.pending.length)

structure Fits (A : Regular L) (D N U : ℤ) : Prop where
  hd : 0 ≤ D
  hn : 0 ≤ N
  hu : 0 < U
  room : ∀ x : Micro L, 0 ≤ hold A D N U x.1

theorem covers (A : Regular L) (D N : ℤ) (hd : 0 ≤ D) (hn : 0 ≤ N) :
    Fits A D N (coveringRate D N L.length) := by
  refine ⟨hd, hn, coveringRate_pos _ _ _ hd hn, ?_⟩
  intro x
  have := scaled_common_bound A.arc A.diag A.opp L A.nodup A.degree A.reg D N hd hn x.1 x.2
  unfold hold
  omega

private def raw (A : Regular L) (D N U : ℤ) (x : Micro L) : Measure (Micro L) :=
  let m := x.1
  let pt := fun s => Measure.dirac (checked x s)
  wt (hold A D N U m) • pt m +
    wt D • rowsum (fun i => rowsum (fun j =>
      wt (A.arc i j) • pt (m.activate j)) m.vacant) m.occupied +
    wt N • rowsum (fun i => pt (m.removeSeen i)) m.seen +
    wt N • rowsum (fun i => pt (m.removeFirst i)) m.pending

variable {A B : Regular L} {D N U : ℤ}

private theorem raw_test (h : Fits A D N U) (x : Micro L) (E : Set (Micro L))
    (f : State α → ℤ) (hf : ∀ y : Micro L, f y.1 = flag E y) :
    represents E (raw A D N U x) (scaledFine A.arc D N U f x.1) := by
  rw [scaledFine_explicit]
  unfold raw
  refine repAdd (repAdd (repAdd (repMul (h.room x) (repPoint x E f hf _ x.2))
    (repMul h.hd (repList ?_))) (repMul h.hn (repList ?_))) (repMul h.hn (repList ?_))
  · intro i _
    apply repList
    intro j hj
    exact repMul (A.pos _ _) (repPoint x E f hf _ ((activate_labels x.1 hj).trans x.2))
  · intro i hi
    exact repPoint x E f hf _ ((seen_labels x.1 hi).trans x.2)
  · intro i hi
    exact repPoint x E f hf _ ((first_labels x.1 hi).trans x.2)

variable [Countable α]

def row (A : Regular L) (D N U : ℤ) : Kernel (Micro L) (Micro L) where
  toFun x := (wt U)⁻¹ • raw A D N U x
  measurable' := measurable_of_countable _

theorem row_project (h : Fits A D N U) (x : Micro L) (E : Set C) (he : MeasurableSet E) :
    ((row A D N U x).map project) E =
      (wt U)⁻¹ * wt (scaledCoarse L.length D N U (flag E) (project x)) := by
  rw [Measure.map_apply (measurable_of_countable _) he]
  change ((wt U)⁻¹ • raw A D N U x) _ = _
  rw [Measure.smul_apply, smul_eq_mul, (raw_test h x (project ⁻¹' E) (flag E ∘ count) (fun _ => rfl)).2,
    scaled_one_step A.arc A.diag A.opp L A.nodup A.degree A.reg _ _ _ _ _ x.2]
  rfl

theorem row_markov (h : Fits A D N U) : IsMarkovKernel (row A D N U) := by
  constructor
  intro x
  constructor
  have m := (raw_test h x Set.univ (fun _ => 1) (by intro; simp [flag])).2
  rw [scaled_row_mass] at m
  change ((wt U)⁻¹ • raw A D N U x) Set.univ = 1
  rw [Measure.smul_apply, smul_eq_mul, m]
  exact ENNReal.inv_mul_cancel (by unfold wt; exact (ENNReal.ofReal_pos.mpr
    (show 0 < (U : ℝ) by exact_mod_cast h.hu)).ne') ENNReal.ofReal_ne_top

theorem row_value (h : Fits A D N U) (x : Micro L) (E : Set (Micro L))
    (f : State α → ℤ) (hf : ∀ y : Micro L, f y.1 = flag E y) :
    (row A D N U x E).toReal = (scaledFine A.arc D N U f x.1 : ℝ) / U := by
  obtain ⟨hp, he⟩ := raw_test h x E f hf
  change (((wt U)⁻¹ • raw A D N U x) E).toReal = _
  rw [Measure.smul_apply, smul_eq_mul, he, ENNReal.toReal_mul, ENNReal.toReal_inv]
  unfold wt
  rw [ENNReal.toReal_ofReal (by exact_mod_cast h.hu.le),
      ENNReal.toReal_ofReal (by exact_mod_cast hp), div_eq_inv_mul]

def extendFlag (x : Micro L) (E : Set (Micro L)) : State α → ℤ :=
  fun m => flag E (checked x m)

omit [DecidableEq α] [Countable α] in
theorem extendFlag_val (x : Micro L) (E : Set (Micro L)) (y : Micro L) :
    extendFlag x E y.1 = flag E y := by simp [extendFlag, checked, y.2]

theorem row_equal (ha : Fits A D N U) (hb : Fits B D N U)
    (x y : Micro L) (h : project x = project y) :
    (row A D N U x).map project = (row B D N U y).map project := by
  ext E he
  rw [row_project ha x E he, row_project hb y E he, h]

omit [Countable α] in
theorem finite_coeff (A B : Regular L) (x y : Micro L) (hp : project x = project y)
    (D N U : ℤ) (gs : List (C → ℤ)) (f : C → ℤ) :
    normalizedPath (scaledFine A.arc D N U) count U gs f x.1 =
      normalizedPath (scaledFine B.arc D N U) count U gs f y.1 := by
  change x.val.count = y.val.count at hp
  rw [normalizedPath, normalizedPath,
      scaled_count_paths A.arc A.diag A.opp L A.nodup A.degree A.reg _ _ _ _ _ x.1 x.2,
      scaled_count_paths B.arc B.diag B.opp L B.nodup B.degree B.reg _ _ _ _ _ y.1 y.2, hp]

#print axioms covers
#print axioms row_markov
#print axioms row_project
#print axioms row_value
#print axioms row_equal
#print axioms finite_coeff
end ClockLift
