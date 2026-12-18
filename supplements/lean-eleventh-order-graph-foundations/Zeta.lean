import Lean

namespace EdgeSubset

inductive Mask : Nat → Type where
  | done : Mask 0
  | bit : Bool → Mask n → Mask (n+1)

def submasks : Mask n → List (Mask n)
  | .done => [.done]
  | .bit false tail => (submasks tail).map (.bit false)
  | .bit true tail => (submasks tail).map (.bit false) ++ (submasks tail).map (.bit true)

def tally (f : α → Int) : List α → Int
  | [] => 0
  | x :: xs => f x + tally f xs

theorem tally_append (f : α → Int) (l r : List α) :
    tally f (l ++ r) = tally f l + tally f r := by
  induction l with
  | nil => simp [tally]
  | cons x xs ih => simp only [List.cons_append, tally, ih]; omega

theorem tally_map (f : β → Int) (g : α → β) (l : List α) :
    tally f (l.map g) = tally (f ∘ g) l := by
  induction l with
  | nil => rfl
  | cons x xs ih => simp only [List.map_cons, tally, ih, Function.comp_apply]

/-- The recursive two-slice formulation of the Boolean subset-zeta sweep. -/
def sweep : (Mask n → Int) → Mask n → Int
  | f, .done => f .done
  | f, .bit false tail => sweep (fun x => f (.bit false x)) tail
  | f, .bit true tail =>
      sweep (fun x => f (.bit false x)) tail + sweep (fun x => f (.bit true x)) tail

theorem sweep_exact (f : Mask n → Int) (m : Mask n) :
    sweep f m = tally f (submasks m) := by
  induction m with
  | done => simp [sweep, submasks, tally]
  | bit b tail ih =>
    cases b <;> simp [sweep, submasks, tally_append, tally_map, ih, Function.comp_def]

/-- The bitwise order used in the literal edge-set enumeration. -/
inductive Below : Mask n → Mask n → Prop
  | done : Below .done .done
  | bit : (a = true → b = true) → Below x y → Below (.bit a x) (.bit b y)

theorem submasks_exact (x y : Mask n) : x ∈ submasks y ↔ Below x y := by
  induction y with
  | done =>
    cases x
    constructor
    · intro _; exact .done
    · intro _; simp [submasks]
  | bit b y ih =>
    cases x with
    | bit a x =>
      cases a <;> cases b <;>
        simp only [submasks, List.mem_append, List.mem_map, Mask.bit.injEq, Bool.false_eq_true,
          Bool.true_eq_false, false_and, and_false, exists_false, false_or, or_false, true_and, exists_eq_right, ih]
      all_goals constructor
      all_goals first
        | intro h; exact Below.bit (by decide) h
        | intro h; cases h with | bit hb hh => exact hh
        | intro h; contradiction
        | intro h; cases h with | bit hb hh => cases hb rfl

#print axioms sweep_exact
#print axioms submasks_exact

theorem submasks_unique (y : Mask n) : (submasks y).Nodup := by
  induction y with
  | done => simp [submasks]
  | bit b y ih =>
    have H (a : Bool) : ((submasks y).map (Mask.bit a)).Nodup :=
      List.Pairwise.map _ (fun x z h h' => h (by injection h')) ih
    cases b with
    | false => exact H false
    | true =>
      refine List.nodup_append.mpr ⟨H false, H true, ?_⟩
      intro q hq p hp hqp
      obtain ⟨x, _, rfl⟩ := List.mem_map.mp hq
      obtain ⟨z, _, rfl⟩ := List.mem_map.mp hp
      cases hqp

#print axioms submasks_unique
end EdgeSubset
