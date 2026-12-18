import Tournament

namespace Tournament
structure State (α : Type) where
  pending : List α
  seen : List α
  vacant : List α

namespace State
def labels (m : State α) := m.pending ++ m.seen ++ m.vacant
def occupied (m : State α) := m.pending ++ m.seen
def count (m : State α) : Nat × Nat := (m.occupied.length, m.pending.length)

def activate [DecidableEq α] (m : State α) (x : α) : State α :=
  ⟨m.pending, x :: m.seen, m.vacant.erase x⟩
def removeSeen [DecidableEq α] (m : State α) (x : α) : State α :=
  ⟨m.pending, m.seen.erase x, x :: m.vacant⟩
def removeFirst [DecidableEq α] (m : State α) (x : α) : State α :=
  ⟨m.pending.erase x, m.seen, x :: m.vacant⟩

end State
open State

theorem activate_labels [DecidableEq α] (m : State α) (h : x ∈ m.vacant) :
    (m.activate x).labels.Perm m.labels := by
  unfold activate labels
  simp only [List.append_assoc]
  apply List.Perm.append_left
  exact List.perm_middle.symm.trans (List.Perm.append_left m.seen (List.perm_cons_erase h)).symm

theorem seen_labels [DecidableEq α] (m : State α) (h : x ∈ m.seen) :
    (m.removeSeen x).labels.Perm m.labels := by
  unfold removeSeen labels
  simp only [List.append_assoc]
  apply List.Perm.append_left
  exact List.perm_middle.trans (List.Perm.append_right m.vacant (List.perm_cons_erase h)).symm

theorem first_labels [DecidableEq α] (m : State α) (h : x ∈ m.pending) :
    (m.removeFirst x).labels.Perm m.labels := by
  unfold removeFirst labels
  simp only [List.append_assoc]
  exact (List.Perm.append_left _ List.perm_middle).trans (List.perm_middle.trans (List.Perm.append_right (m.seen ++ m.vacant)
    (List.perm_cons_erase h)).symm)

theorem activate_count [DecidableEq α] (m : State α) (x : α) :
    (m.activate x).count = destination m.count.1 m.count.2 .activate := by
  simp [count, activate, occupied, destination]; omega

theorem seen_count [DecidableEq α] (m : State α) (h : x ∈ m.seen) :
    (m.removeSeen x).count = destination m.count.1 m.count.2 .seenRemoval := by
  have hp : 0 < m.seen.length := List.length_pos_of_mem h
  simp [count, occupied, removeSeen, destination, List.length_erase_of_mem h]
  omega

theorem first_count [DecidableEq α] (m : State α) (h : x ∈ m.pending) :
    (m.removeFirst x).count = destination m.count.1 m.count.2 .firstRemoval := by
  have hp : 0 < m.pending.length := List.length_pos_of_mem h
  simp [count, occupied, removeFirst, destination, List.length_erase_of_mem h]
  omega

theorem su_mul (f : α → Int) (c : Int) (l : List α) :
    su (fun x => f x * c) l = su f l * c := by
  induction l with
  | nil => simp [su]
  | cons x xs ih => simp [su, ih, Int.add_mul]

/-- One scaled uniformization step, computed by enumeration of all microscopic moves.
The actual rate-one arrows are represented by a=1, non-arrows by a=0. -/
def fine [DecidableEq α] (a : α → α → Int) (r U : Int) (f : State α → Int) (m : State α) : Int :=
  let A := cut a m.occupied m.vacant
  let h : Int := m.seen.length
  let p : Int := m.pending.length
  (U - A - r*(h+p)) * f m +
    su (fun x => su (fun y => a x y * f (m.activate y)) m.vacant) m.occupied +
    r * su (fun x => f (m.removeSeen x)) m.seen +
    r * su (fun x => f (m.removeFirst x)) m.pending

def coarse (n : Nat) (r U : Int) (f : Nat × Nat → Int) (c : Nat × Nat) : Int :=
  let v : Int := (n : Int) - (c.1 : Int)
  let A := (c.1 : Int)*v/2
  (U-A-r*c.1)*f c +
    A*f (destination c.1 c.2 .activate) +
    r*((c.1 : Int)-c.2)*f (destination c.1 c.2 .seenRemoval) +
    r*c.2*f (destination c.1 c.2 .firstRemoval)

theorem fine_congr [DecidableEq α] (a : α → α → Int) (r U : Int)
    (L : List α) (f g : State α → Int)
    (equal : ∀ s, s.labels.Perm L → f s = g s) (m : State α) (hm : m.labels.Perm L) :
    fine a r U f m = fine a r U g m := by
  have A : su (fun x => su (fun y => a x y * f (m.activate y)) m.vacant) m.occupied =
      su (fun x => su (fun y => a x y * g (m.activate y)) m.vacant) m.occupied := by
    apply su_congrOn
    intro x _
    apply su_congrOn
    intro y hy
    rw [equal _ ((activate_labels m hy).trans hm)]
  have H := su_congrOn (fun x => f (m.removeSeen x)) (fun x => g (m.removeSeen x))
    m.seen (fun x hx => equal _ ((seen_labels m hx).trans hm))
  have P := su_congrOn (fun x => f (m.removeFirst x)) (fun x => g (m.removeFirst x))
    m.pending (fun x hx => equal _ ((first_labels m hx).trans hm))
  simp only [fine, equal m hm, A, H, P]

theorem one_step [DecidableEq α] (a : α → α → Int)
    (diag : ∀ x, a x x = 0)
    (opp : ∀ x y, x ≠ y → a x y + a y x = 1)
    (L : List α) (hn : L.Nodup)
    (d : Int) (reg : ∀ x ∈ L, su (a x) L = d)
    (r U : Int) (f : Nat × Nat → Int) (m : State α) (hm : m.labels.Perm L) :
    fine a r U (f ∘ count) m = coarse L.length r U f m.count := by
  have hcut := cut_any_regular a diag opp m.occupied m.vacant
    (hm.nodup_iff.mpr hn) d
    (fun x hx => (su_perm (a x) hm).trans (reg x (hm.mem_iff.mp hx)))
  have hv : (L.length : Int) - (m.occupied.length : Int) = (m.vacant.length : Int) := by
    have he := hm.length_eq
    change (m.occupied ++ m.vacant).length = L.length at he
    simp only [List.length_append] at he
    omega
  have hs : (m.count.1 : Int) - m.count.2 = m.seen.length := by
    simp [count, occupied]; omega
  have hp : (m.seen.length : Int) + m.pending.length = m.count.1 := by
    simp [count, occupied]; omega
  have act : su (fun x => su (fun y => a x y * (f ∘ count) (m.activate y)) m.vacant) m.occupied =
      cut a m.occupied m.vacant * f (destination m.count.1 m.count.2 .activate) := by
    rw [cut, ← su_mul]
    apply su_congrOn
    intro x _
    rw [← su_mul]
    apply su_congrOn
    intro y _
    simp only [Function.comp_apply, activate_count]
  have old : su (fun x => (f ∘ count) (m.removeSeen x)) m.seen =
      (m.seen.length : Int) * f (destination m.count.1 m.count.2 .seenRemoval) := by
    rw [← su_const]
    apply su_congrOn
    intro x hx
    simp only [Function.comp_apply, seen_count m hx]
  have first : su (fun x => (f ∘ count) (m.removeFirst x)) m.pending =
      (m.pending.length : Int) * f (destination m.count.1 m.count.2 .firstRemoval) := by
    rw [← su_const]
    apply su_congrOn
    intro x hx
    simp only [Function.comp_apply, first_count m hx]
  simp only [Function.comp_apply] at act old first
  simp only [fine, coarse, act, old, first, hcut, hp, hs, Function.comp_apply, Int.mul_assoc]
  change (L.length : Int) - (m.count.1 : Int) = _ at hv
  rw [hv]
  rfl


/-- Each factor is an observable of the projected state at that step.
Taking indicators yields the unnormalized weights of count cylinders. -/
def pathWeights {X C : Type} (step : (X → Int) → X → Int)
    (observe : X → C) : List (C → Int) → (C → Int) → X → Int
  | [], f => f ∘ observe
  | g :: gs, f => fun x => g (observe x) * step (pathWeights step observe gs f) x

theorem count_path_weights [DecidableEq α] (a : α → α → Int)
    (diag : ∀ x, a x x = 0) (opp : ∀ x y, x ≠ y → a x y + a y x = 1)
    (L : List α) (hn : L.Nodup) (d : Int) (reg : ∀ x ∈ L, su (a x) L = d)
    (r U : Int) (gs : List ((Nat × Nat) → Int)) (f : (Nat × Nat) → Int) :
    ∀ m : State α, m.labels.Perm L →
      pathWeights (fine a r U) count gs f m =
        pathWeights (coarse L.length r U) id gs f m.count := by
  induction gs with
  | nil => intro m hm; rfl
  | cons g gs ih =>
    intro m hm
    simp only [pathWeights, id_eq]
    have h := fine_congr a r U L _ _ ih m hm
    rw [h]
    exact congrArg (fun z => g m.count * z) (one_step a diag opp L hn d reg r U (pathWeights (coarse L.length r U) id gs f) m hm)

theorem fine_row_mass [DecidableEq α] (a : α → α → Int) (r U : Int) (m : State α) :
    fine a r U (fun _ => 1) m = U := by
  simp only [fine, Int.mul_one, su_const]
  change (U - cut a m.occupied m.vacant - r * (↑m.seen.length + ↑m.pending.length)) + cut a m.occupied m.vacant + r * ↑m.seen.length + r * ↑m.pending.length = U
  rw [Int.mul_add]
  omega

theorem seven_count_paths_equal (P H V : List (Fin 7))
    (he : (P ++ H ++ V).Perm (List.finRange 7))
    (r U : Int) (gs : List ((Nat × Nat) → Int)) (f : (Nat × Nat) → Int) :
    pathWeights (fine arcA r U) count gs f ⟨P,H,V⟩ =
      pathWeights (fine arcB r U) count gs f ⟨P,H,V⟩ := by
  have hn : (List.finRange 7).Nodup := by decide
  rw [count_path_weights arcA arcA_diag arcA_opp _ hn 3 (fun x _ => arcA_regular x) r U gs f ⟨P,H,V⟩ he,
    count_path_weights arcB arcB_diag arcB_opp _ hn 3 (fun x _ => arcB_regular x) r U gs f ⟨P,H,V⟩ he]

#print axioms activate_labels
#print axioms seen_labels
#print axioms first_labels
#print axioms one_step
#print axioms count_path_weights
#print axioms fine_row_mass
#print axioms seven_count_paths_equal

theorem su_nonnegative (f : α → Int) (l : List α) (h : ∀ x ∈ l, 0 ≤ f x) :
    0 ≤ su f l := by
  induction l with
  | nil => simp [su]
  | cons x xs ih =>
    exact Int.add_nonneg (h x (by simp)) (ih (fun y hy => h y (by simp [hy])))

theorem fine_positive [DecidableEq α] (a : α → α → Int) (r U : Int) (m : State α)
    (ha : ∀ x y, 0 ≤ a x y) (hr : 0 ≤ r)
    (hu : cut a m.occupied m.vacant + r*((m.seen.length : Int) + m.pending.length) ≤ U)
    (f : State α → Int) (hf : ∀ x, 0 ≤ f x) :
    0 ≤ fine a r U f m := by
  exact Int.add_nonneg (Int.add_nonneg (Int.add_nonneg
    (Int.mul_nonneg (by omega) (hf m))
    (su_nonnegative _ _ (fun x _ => su_nonnegative _ _
      (fun y _ => Int.mul_nonneg (ha x y) (hf _)))))
    (Int.mul_nonneg hr (su_nonnegative _ _ (fun x _ => hf _))))
    (Int.mul_nonneg hr (su_nonnegative _ _ (fun x _ => hf _)))

theorem common_bound [DecidableEq α] (a : α → α → Int)
    (diag : ∀ x, a x x = 0) (opp : ∀ x y, x ≠ y → a x y + a y x = 1)
    (L : List α) (hn : L.Nodup) (d : Int) (reg : ∀ x ∈ L, su (a x) L = d)
    (r : Int) (hr : 0 ≤ r) (m : State α) (hm : m.labels.Perm L) :
    cut a m.occupied m.vacant + r*((m.seen.length : Int) + m.pending.length) ≤
      (L.length : Int) * L.length + r * L.length + 1 := by
  have hcut := cut_any_regular a diag opp m.occupied m.vacant
    (hm.nodup_iff.mpr hn) d
    (fun x hx => (su_perm (a x) hm).trans (reg x (hm.mem_iff.mp hx)))
  have he := hm.length_eq
  change (m.occupied ++ m.vacant).length = L.length at he
  simp only [List.length_append] at he
  have h₁ : (m.occupied.length : Int) ≤ L.length := by omega
  have h₂ : (m.vacant.length : Int) ≤ L.length := by omega
  have h₃ : (m.seen.length : Int) + m.pending.length ≤ L.length := by
    simp [occupied] at he
    omega
  have hp := Int.mul_nonneg (show (0 : Int) ≤ m.occupied.length by omega)
    (show (0 : Int) ≤ m.vacant.length by omega)
  have hab := Int.mul_le_mul_of_nonneg_right h₁ (show (0 : Int) ≤ m.vacant.length by omega)
  have hbc := Int.mul_le_mul_of_nonneg_left h₂ (show (0 : Int) ≤ L.length by omega)
  have hrate := Int.mul_le_mul_of_nonneg_left h₃ hr
  rw [hcut]
  omega

#print axioms fine_positive
#print axioms common_bound

def normalizedPath {X C : Type} (step : (X → Int) → X → Int) (observe : X → C)
    (U : Int) (gs : List (C → Int)) (f : C → Int) (x : X) : Rat :=
  (pathWeights step observe gs f x : Rat) / (U : Rat)^gs.length

theorem seven_normalized_paths_equal (P H V : List (Fin 7))
    (he : (P ++ H ++ V).Perm (List.finRange 7)) (r U : Int)
    (gs : List ((Nat × Nat) → Int)) (f : (Nat × Nat) → Int) :
    normalizedPath (fine arcA r U) count U gs f ⟨P,H,V⟩ =
      normalizedPath (fine arcB r U) count U gs f ⟨P,H,V⟩ := by
  simp only [normalizedPath, seven_count_paths_equal P H V he r U gs f]

#print axioms seven_normalized_paths_equal
end Tournament
