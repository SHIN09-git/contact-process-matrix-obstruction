import Lean

namespace Tournament
def su (f : α → Int) : List α → Int
  | [] => 0
  | x :: xs => f x + su f xs

theorem su_add (f g : α → Int) (l : List α) :
    su (fun x => f x + g x) l = su f l + su g l := by
  induction l with
  | nil => rfl
  | cons x xs ih => simp only [su, ih]; omega

theorem su_append (f : α → Int) (l m : List α) :
    su f (l ++ m) = su f l + su f m := by
  induction l with
  | nil => simp [su]
  | cons x xs ih => simp only [List.cons_append, su, ih]; omega

theorem su_const (c : Int) (l : List α) :
    su (fun _ => c) l = (l.length : Int) * c := by
  induction l with
  | nil => simp [su]
  | cons x xs ih => simp only [su, ih, List.length_cons, Int.natCast_add, Int.natCast_one, Int.add_mul]; omega

theorem su_congrOn (f g : α → Int) (l : List α)
    (h : ∀ x ∈ l, f x = g x) : su f l = su g l := by
  induction l with
  | nil => rfl
  | cons x xs ih =>
    simp only [su]
    rw [h x (by simp), ih (fun y hy => h y (by simp [hy]))]

theorem su_swap (f : α → β → Int) (l : List α) (m : List β) :
    su (fun x => su (f x) m) l = su (fun y => su (fun x => f x y) l) m := by
  induction l with
  | nil =>
    change 0 = su (fun _ => 0) m
    rw [su_const]; simp
  | cons x xs ih =>
    simp only [su, ih]
    rw [su_add]

def cut (a : α → α → Int) (l m : List α) : Int :=
  su (fun x => su (a x) m) l

theorem cut_append (a : α → α → Int) (l m k : List α) :
    cut a l (m ++ k) = cut a l m + cut a l k := by
  unfold cut
  rw [← su_add]
  exact su_congrOn _ _ _ (fun x _ => su_append (a x) m k)

theorem cut_add_rev (a : α → α → Int) (l m : List α)
    (h : ∀ x ∈ l, ∀ y ∈ m, a x y + a y x = 1) :
    cut a l m + cut a m l = (l.length : Int) * m.length := by
  unfold cut
  rw [su_swap a m l, ← su_add]
  calc
    _ = su (fun _ => (m.length : Int)) l := by
      apply su_congrOn
      intro x hx
      rw [← su_add]
      calc
        _ = su (fun _ => (1 : Int)) m :=
          su_congrOn _ _ _ (fun y hy => h x hx y hy)
        _ = _ := by rw [su_const]; simp
    _ = _ := su_const _ _

theorem internal (a : α → α → Int)
    (diag : ∀ x, a x x = 0)
    (opp : ∀ x y, x ≠ y → a x y + a y x = 1)
    (l : List α) (hn : l.Nodup) :
    2 * cut a l l = (l.length : Int) * ((l.length : Int) - 1) := by
  induction l with
  | nil => simp [cut, su]
  | cons x xs ih =>
    have hx : x ∉ xs := (List.nodup_cons.mp hn).1
    have hr := ih (List.nodup_cons.mp hn).2
    have hh := cut_add_rev a [x] xs (by
      intro y hy z hz
      have he : y = x := by simpa using hy
      subst y
      apply opp
      intro he
      apply hx
      simpa [he] using hz)
    rw [show x :: xs = [x] ++ xs by rfl, cut_append]
    have h₁ : cut a ([x] ++ xs) [x] = cut a [x] [x] + cut a xs [x] := by
      exact su_append (fun y => su (a y) [x]) [x] xs
    have h₂ : cut a ([x] ++ xs) xs = cut a [x] xs + cut a xs xs := by
      exact su_append (fun y => su (a y) xs) [x] xs
    rw [h₁, h₂]
    have hdiag : cut a [x] [x] = 0 := by simp [cut, su, diag]
    rw [hdiag]
    simp only [List.length_append, List.length_cons, List.length_nil, Nat.zero_add, Int.natCast_add, Int.natCast_one, Int.add_mul, Int.mul_add] at *
    simp only [Int.mul_sub, Int.mul_add, Int.one_mul] at *
    omega

theorem cut_regular (a : α → α → Int)
    (diag : ∀ x, a x x = 0)
    (opp : ∀ x y, x ≠ y → a x y + a y x = 1)
    (S V : List α) (hn : (S ++ V).Nodup)
    (d : Int) (reg : ∀ x ∈ S ++ V, su (a x) (S ++ V) = d)
    (hd : (S.length : Int) + V.length = 2*d+1) :
    2 * cut a S V = (S.length : Int) * V.length := by
  have hs : cut a S (S ++ V) = (S.length : Int) * d := by
    unfold cut
    rw [su_congrOn _ (fun _ => d) _ (fun x hx => reg x (List.mem_append_left V hx)), su_const]
  have iS := internal a diag opp S ((List.nodup_append.mp hn).1)
  rw [cut_append] at hs
  have eq := congrArg (fun z : Int => (S.length : Int)*z) hd
  simp only [Int.mul_sub, Int.mul_add, Int.mul_one,
    Int.mul_left_comm (S.length : Int) 2 d] at eq iS
  omega


theorem cut_regular_half (a : α → α → Int)
    (diag : ∀ x, a x x = 0)
    (opp : ∀ x y, x ≠ y → a x y + a y x = 1)
    (S V : List α) (hn : (S ++ V).Nodup)
    (d : Int) (reg : ∀ x ∈ S ++ V, su (a x) (S ++ V) = d)
    (hd : (S.length : Int) + V.length = 2*d+1) :
    cut a S V = ((S.length : Int) * V.length) / 2 := by
  have h := cut_regular a diag opp S V hn d reg hd
  omega

inductive Event where
  | activate | seenRemoval | firstRemoval
  deriving DecidableEq

def blockRate (s p v : Int) (e : Event) : Int :=
  match e with
  | .activate => s*v/2
  | .seenRemoval => s-p
  | .firstRemoval => p

def microRate (a : α → α → Int) (P H V : List α) (e : Event) : Int :=
  match e with
  | .activate => cut a (P ++ H) V
  | .seenRemoval => su (fun _ => 1) H
  | .firstRemoval => su (fun _ => 1) P

theorem block_rate (a : α → α → Int)
    (diag : ∀ x, a x x = 0)
    (opp : ∀ x y, x ≠ y → a x y + a y x = 1)
    (P H V : List α) (hn : ((P ++ H) ++ V).Nodup)
    (d : Int) (reg : ∀ x ∈ (P ++ H) ++ V, su (a x) ((P ++ H) ++ V) = d)
    (hd : ((P ++ H).length : Int) + V.length = 2*d+1) (e : Event) :
    microRate a P H V e = blockRate (P ++ H).length P.length V.length e := by
  cases e with
  | activate => exact cut_regular_half a diag opp (P ++ H) V hn d reg hd
  | seenRemoval =>
    simp [microRate, blockRate, su_const] <;> omega
  | firstRemoval => simp [microRate, blockRate, su_const]

def arcA (i j : Fin 7) : Int :=
  if ((j.val + 7 - i.val) % 7) ∈ [1,2,4] then 1 else 0
def arcB (i j : Fin 7) : Int :=
  if ((j.val + 7 - i.val) % 7) ∈ [1,2,3] then 1 else 0

theorem arcA_diag : ∀ i, arcA i i = 0 := by decide
theorem arcB_diag : ∀ i, arcB i i = 0 := by decide
theorem arcA_opp : ∀ i j, i ≠ j → arcA i j + arcA j i = 1 := by decide
theorem arcB_opp : ∀ i j, i ≠ j → arcB i j + arcB j i = 1 := by decide
theorem arcA_regular : ∀ i, su (arcA i) (List.finRange 7) = 3 := by decide
theorem arcB_regular : ∀ i, su (arcB i) (List.finRange 7) = 3 := by decide

/-- A's distinct vertices do not have two distinct common out-neighbors. -/
theorem arcA_at_most_one :
    ∀ i j k l, i ≠ j → k ≠ l →
      ¬ (arcA i k = 1 ∧ arcA j k = 1 ∧ arcA i l = 1 ∧ arcA j l = 1) := by
  decide +kernel

theorem arcB_two :
    arcB 0 2 = 1 ∧ arcB 1 2 = 1 ∧ arcB 0 3 = 1 ∧ arcB 1 3 = 1 := by decide

theorem nonisomorphic :
    ¬ ∃ f : Fin 7 → Fin 7, (∀ ⦃i j⦄, f i = f j → i = j) ∧
      ∀ i j, arcB i j = arcA (f i) (f j) := by
  rintro ⟨f, inj, preserves⟩
  have h01 : f 0 ≠ f 1 := fun h => (by decide : (0 : Fin 7) ≠ 1) (inj h)
  have h23 : f 2 ≠ f 3 := fun h => (by decide : (2 : Fin 7) ≠ 3) (inj h)
  apply arcA_at_most_one _ _ _ _ h01 h23
  simpa only [← preserves] using arcB_two

#print axioms cut_regular_half
#print axioms block_rate
#print axioms arcA_diag
#print axioms arcB_diag
#print axioms arcA_opp
#print axioms arcB_opp
#print axioms arcA_regular
#print axioms arcB_regular
#print axioms arcA_at_most_one
#print axioms arcB_two
#print axioms nonisomorphic

theorem su_perm (f : α → Int) {l m : List α} (h : l.Perm m) : su f l = su f m := by
  induction h with
  | nil => rfl
  | cons x h ih => simp [su, ih]
  | swap x y xs => simp only [su]; omega
  | trans h₁ h₂ ih₁ ih₂ => exact ih₁.trans ih₂

def destination (s p : Nat) (e : Event) : Nat × Nat :=
  match e with
  | .activate => (s+1,p)
  | .seenRemoval => (s-1,p)
  | .firstRemoval => (s-1,p-1)

def transition (a : α → α → Int) (r : Rat) (P H V : List α)
    (b : Nat × Nat) : Rat :=
  let s := (P ++ H).length
  let p := P.length
  let act := if b = destination s p .activate then microRate a P H V .activate else 0
  let old := if b = destination s p .seenRemoval then r * microRate a P H V .seenRemoval else 0
  let first := if b = destination s p .firstRemoval then r * microRate a P H V .firstRemoval else 0
  if b = (s,p) then
    -(microRate a P H V .activate + r * (microRate a P H V .seenRemoval + microRate a P H V .firstRemoval))
  else act + old + first

def countGenerator (n : Nat) (r : Rat) (s p : Nat) (b : Nat × Nat) : Rat :=
  let v : Int := (n : Int) - (s : Int)
  let act := if b = destination s p .activate then blockRate s p v .activate else 0
  let old := if b = destination s p .seenRemoval then r * blockRate s p v .seenRemoval else 0
  let first := if b = destination s p .firstRemoval then r * blockRate s p v .firstRemoval else 0
  if b = (s,p) then
    -(blockRate s p v .activate + r * (blockRate s p v .seenRemoval + blockRate s p v .firstRemoval))
  else act + old + first

theorem transition_eq (a : α → α → Int)
    (diag : ∀ x, a x x = 0)
    (opp : ∀ x y, x ≠ y → a x y + a y x = 1)
    (P H V : List α) (hn : ((P ++ H) ++ V).Nodup)
    (d : Int) (reg : ∀ x ∈ (P ++ H) ++ V, su (a x) ((P ++ H) ++ V) = d)
    (hd : ((P ++ H).length : Int) + V.length = 2*d+1)
    (r : Rat) (b : Nat × Nat) :
    transition a r P H V b =
      countGenerator ((P ++ H) ++ V).length r (P ++ H).length P.length b := by
  have hv : (((P ++ H) ++ V).length : Int) - ((P ++ H).length : Int) =
      (V.length : Int) := by simp; omega
  simp only [transition, countGenerator, hv, block_rate a diag opp P H V hn d reg hd]

theorem seven_models_same_count_generator (P H V : List (Fin 7))
    (he : ((P ++ H) ++ V).Perm (List.finRange 7))
    (r : Rat) (b : Nat × Nat) :
    transition arcA r P H V b = transition arcB r P H V b := by
  have hn : ((P ++ H) ++ V).Nodup := he.nodup_iff.mpr (by decide)
  have hn' : ((P ++ H) ++ V).length = 7 := by
    simpa using he.length_eq
  have hd : ((P ++ H).length : Int) + V.length = 2*(3 : Int)+1 := by
    simp only [List.length_append] at hn' ⊢
    omega
  have ha : ∀ x ∈ (P ++ H) ++ V, su (arcA x) ((P ++ H) ++ V) = 3 :=
    fun x _ => (su_perm (arcA x) he).trans (arcA_regular x)
  have hb : ∀ x ∈ (P ++ H) ++ V, su (arcB x) ((P ++ H) ++ V) = 3 :=
    fun x _ => (su_perm (arcB x) he).trans (arcB_regular x)
  rw [transition_eq arcA arcA_diag arcA_opp P H V hn 3 ha hd,
      transition_eq arcB arcB_diag arcB_opp P H V hn 3 hb hd]

#print axioms transition_eq
#print axioms seven_models_same_count_generator

theorem regular_size (a : α → α → Int)
    (diag : ∀ x, a x x = 0)
    (opp : ∀ x y, x ≠ y → a x y + a y x = 1)
    (L : List α) (hn : L.Nodup) (hne : L ≠ [])
    (d : Int) (reg : ∀ x ∈ L, su (a x) L = d) :
    (L.length : Int) = 2*d+1 := by
  have hi := internal a diag opp L hn
  have hcut : cut a L L = (L.length : Int)*d := by
    unfold cut
    rw [su_congrOn _ _ _ reg, su_const]
  rw [hcut, Int.mul_left_comm] at hi
  have hp : (L.length : Int) ≠ 0 := by
    intro hz
    exact hne (List.length_eq_zero_iff.mp (by omega))
  have hh := Int.eq_of_mul_eq_mul_left hp hi
  omega

theorem cut_any_regular (a : α → α → Int)
    (diag : ∀ x, a x x = 0)
    (opp : ∀ x y, x ≠ y → a x y + a y x = 1)
    (S V : List α) (hn : (S ++ V).Nodup)
    (d : Int) (reg : ∀ x ∈ S ++ V, su (a x) (S ++ V) = d) :
    cut a S V = ((S.length : Int) * V.length) / 2 := by
  by_cases h : S ++ V = []
  · have he := List.append_eq_nil_iff.mp h
    simp [he.1, he.2, cut, su]
  · apply cut_regular_half a diag opp S V hn d reg
    simpa using regular_size a diag opp (S ++ V) hn h d reg

def power (f : α → α) : Nat → α → α
  | 0, x => x
  | k+1, x => f (power f k x)

theorem pullback_powers {X Y M : Type} (p : X → Y)
    (fine : (X → M) → (X → M)) (coarse : (Y → M) → (Y → M))
    (intertwine : ∀ f, fine (f ∘ p) = (coarse f) ∘ p) :
    ∀ k (f : Y → M), power fine k (f ∘ p) = (power coarse k f) ∘ p := by
  intro k
  induction k with
  | zero => intro f; rfl
  | succ k ih =>
    intro f
    simp only [power, ih, intertwine]

#print axioms cut_regular
#print axioms cut_any_regular
#print axioms regular_size
#print axioms pullback_powers
end Tournament
