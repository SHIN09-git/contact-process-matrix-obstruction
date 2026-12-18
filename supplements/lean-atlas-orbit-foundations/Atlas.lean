import Lean
namespace Atlas

/-- A reverse scan of a finite universe, retaining one member per Boolean class. -/
def reps (eqv : α → α → Bool) : List α → List α
  | [] => []
  | x :: xs =>
    let tail := reps eqv xs
    if tail.any (eqv x) then tail else x :: tail

theorem reps_subset (eqv : α → α → Bool) (l : List α) :
    ∀ x ∈ reps eqv l, x ∈ l := by
  induction l with
  | nil => simp [reps]
  | cons a l ih =>
    intro x hx
    simp only [reps] at hx
    split at hx
    · exact List.mem_cons_of_mem _ (ih x hx)
    · rcases List.mem_cons.mp hx with he | hr
      · simp [he]
      · exact List.mem_cons_of_mem _ (ih x hr)

theorem reps_cover (eqv : α → α → Bool) (refl : ∀ x, eqv x x = true) (l : List α) :
    ∀ x ∈ l, ∃ y ∈ reps eqv l, eqv x y = true := by
  induction l with
  | nil => simp
  | cons a l ih =>
    intro x hx
    rcases List.mem_cons.mp hx with he | hr
    · subst x
      simp only [reps]
      split
      · rename_i h
        simpa only [List.any_eq_true] using h
      · exact ⟨a, by simp, refl a⟩
    · obtain ⟨y, hy, he⟩ := ih x hr
      refine ⟨y, ?_, he⟩
      simp only [reps]
      split
      · exact hy
      · simp [hy]

theorem reps_pairwise (eqv : α → α → Bool) (l : List α) :
    (reps eqv l).Pairwise (fun x y => eqv x y = false) := by
  induction l with
  | nil => simp [reps]
  | cons a l ih =>
    simp only [reps]
    split
    · exact ih
    · rename_i h
      refine List.pairwise_cons.mpr ⟨?_, ih⟩
      intro y hy
      cases hxy : eqv a y with
      | false => rfl
      | true => exact False.elim (h (List.any_eq_true.mpr ⟨y, hy, hxy⟩))

def sameOrdered {X : Type} (g h : X → X → Bool) : Prop :=
  ∃ f : X → X, (∀ x : X, ∃ y : X, f y = x) ∧
    (∀ x y : X, f x = f y → x = y) ∧ ∀ x y, g x y = h (f x) (f y)

theorem graph_relabel_reflexive (g : X → X → Bool) : sameOrdered g g :=
  ⟨id, fun x => ⟨x,rfl⟩, fun _ _ h => h, fun _ _ => rfl⟩

theorem graph_relabel_transitive (g h k : X → X → Bool)
    (a : sameOrdered g h) (b : sameOrdered h k) :
    sameOrdered g k := by
  obtain ⟨f, fs, fi, fh⟩ := a
  obtain ⟨p, ps, pi, ph⟩ := b
  refine ⟨p ∘ f, ?_, ?_, ?_⟩
  · intro x
    obtain ⟨y, hy⟩ := ps x
    obtain ⟨z, hz⟩ := fs y
    exact ⟨z, by simp [hz, hy]⟩
  · intro x y h
    exact fi x y (pi _ _ h)
  · intro x y
    exact (fh x y).trans (ph (f x) (f y))

#print axioms reps_subset
#print axioms reps_cover
#print axioms reps_pairwise
#print axioms graph_relabel_reflexive
#print axioms graph_relabel_transitive

theorem graph_relabel_symmetric (g h : X → X → Bool)
    (a : sameOrdered g h) : sameOrdered h g := by
  classical
  obtain ⟨p, ps, pi, ph⟩ := a
  let inv (x : X) := Classical.choose (ps x)
  have hright (x : X) : p (inv x) = x := Classical.choose_spec (ps x)
  have hleft (x : X) : inv (p x) = x := pi _ _ (hright (p x))
  refine ⟨inv, fun x => ⟨p x, hleft x⟩, ?_, ?_⟩
  · intro x y eq
    simpa [hright] using congrArg p eq
  · intro x y
    simpa [hright] using (ph (inv x) (inv y)).symm

theorem pairwise_unique (eqv : α → α → Bool) (l : List α)
    (h : l.Pairwise (fun x y => eqv x y = false))
    (sym : ∀ x y, eqv x y = true → eqv y x = true)
    (trans : ∀ x y z, eqv x y = true → eqv y z = true → eqv x z = true)
    (x y z : α) (hy : y ∈ l) (hz : z ∈ l)
    (ey : eqv x y = true) (ez : eqv x z = true) : y = z := by
  induction l with
  | nil => simp at hy
  | cons a l ih =>
    obtain ⟨ha, ht⟩ := List.pairwise_cons.mp h
    rcases List.mem_cons.mp hy with hy|hy <;> rcases List.mem_cons.mp hz with hz|hz
    · exact hy.trans hz.symm
    · subst y
      have e := trans a x z (sym x a ey) ez
      rw [ha z hz] at e
      contradiction
    · subst z
      have e := trans a x y (sym x a ez) ey
      rw [ha y hy] at e
      contradiction
    · exact ih ht hy hz

theorem reps_exactly_one (eqv : α → α → Bool) (l : List α)
    (refl : ∀ x, eqv x x = true)
    (sym : ∀ x y, eqv x y = true → eqv y x = true)
    (trans : ∀ x y z, eqv x y = true → eqv y z = true → eqv x z = true)
    (x : α) (hx : x ∈ l) :
    ∃ y ∈ reps eqv l, eqv x y = true ∧
      ∀ z ∈ reps eqv l, eqv x z = true → z = y := by
  obtain ⟨y, hy, ey⟩ := reps_cover eqv refl l x hx
  exact ⟨y, hy, ey, fun z hz ez =>
    pairwise_unique eqv _ (reps_pairwise eqv l) sym trans x z y hz hy ez ey⟩

#print axioms graph_relabel_symmetric
#print axioms reps_exactly_one

/-- A distinct certificate on genuine orbit representatives propagates
    to every entry of the supplied finite universe. -/
theorem signature_complete_on_universe (eqv : α → α → Bool) (l : List α)
    (refl : ∀ x, eqv x x = true)
    (sym : ∀ x y, eqv x y = true → eqv y x = true)
    (trans : ∀ x y z, eqv x y = true → eqv y z = true → eqv x z = true)
    (sig : α → β) (invariant : ∀ x y, eqv x y = true → sig x = sig y)
    (injective : ∀ x ∈ reps eqv l, ∀ y ∈ reps eqv l, sig x = sig y → x = y)
    (x y : α) (hx : x ∈ l) (hy : y ∈ l) (h : sig x = sig y) :
    eqv x y = true := by
  obtain ⟨a, ha, ea⟩ := reps_cover eqv refl l x hx
  obtain ⟨b, hb, eb⟩ := reps_cover eqv refl l y hy
  have hab := injective a ha b hb ((invariant x a ea).symm.trans
    (h.trans (invariant y b eb)))
  subst b
  exact trans x a y ea (sym y a eb)

#print axioms signature_complete_on_universe
end Atlas
