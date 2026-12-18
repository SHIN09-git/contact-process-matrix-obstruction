import Lean

namespace OrderEleven

def table : Array (Array (Nat × Nat × Nat)) := #[
  #[(1,2,3), (1,4,9), (1,5,8), (1,6,7), (1,10,11), (1,12,14), (1,13,15), (2,4,7), (2,5,6), (2,8,10), (2,9,11), (2,12,13), (2,14,15), (3,4,15), (3,5,9), (3,6,10), (3,7,8), (3,11,12), (3,13,14), (4,5,13), (4,6,12), (4,8,11), (4,10,14), (5,7,12), (5,10,15), (5,11,14), (6,8,14), (6,9,15), (6,11,13), (7,9,14), (7,10,13), (7,11,15), (8,9,13), (8,12,15), (9,10,12)],
  #[(1,2,3), (1,4,14), (1,5,8), (1,6,11), (1,7,10), (1,9,12), (1,13,15), (2,4,13), (2,5,6), (2,7,12), (2,8,10), (2,9,11), (2,14,15), (3,4,11), (3,5,9), (3,6,10), (3,7,15), (3,8,12), (3,13,14), (4,5,7), (4,6,12), (4,8,15), (4,9,10), (5,10,14), (5,11,15), (5,12,13), (6,7,14), (6,8,13), (6,9,15), (7,8,11), (7,9,13), (8,9,14), (10,11,13), (10,12,15), (11,12,14)],
  #[(1,2,3), (1,4,14), (1,5,8), (1,6,11), (1,7,10), (1,9,12), (1,13,15), (2,4,13), (2,5,11), (2,6,9), (2,7,12), (2,8,10), (2,14,15), (3,4,11), (3,5,9), (3,6,10), (3,7,15), (3,8,12), (3,13,14), (4,5,7), (4,6,12), (4,8,15), (4,9,10), (5,6,15), (5,10,14), (5,12,13), (6,7,14), (6,8,13), (7,8,11), (7,9,13), (8,9,14), (9,11,15), (10,11,13), (10,12,15), (11,12,14)],
  #[(1,2,3), (1,4,14), (1,5,15), (1,6,11), (1,7,10), (1,8,13), (1,9,12), (2,4,13), (2,5,11), (2,6,9), (2,7,12), (2,8,10), (2,14,15), (3,4,11), (3,5,9), (3,6,8), (3,7,14), (3,10,12), (3,13,15), (4,5,10), (4,6,12), (4,7,15), (4,8,9), (5,6,7), (5,8,14), (5,12,13), (6,10,15), (6,13,14), (7,8,11), (7,9,13), (8,12,15), (9,10,14), (9,11,15), (10,11,13), (11,12,14)]
]

abbrev Sys := Fin 4
abbrev Vertex := Fin 35
def triple (s : Sys) (v : Vertex) : Nat × Nat × Nat := table[s.val]![v.val]!
def has (q : Nat × Nat × Nat) (i : Nat) : Bool :=
  q.1 == i || q.2.1 == i || q.2.2 == i
def edge (s : Sys) (i j : Vertex) : Bool :=
  if i = j then false else
    let t := triple s i
    let u := triple s j
    has u t.1 || has u t.2.1 || has u t.2.2
def pop (l : List α) (p : α → Bool) : Nat := (l.filter p).length
def symbols := List.finRange 15
def vertices := List.finRange 35

theorem table_shape : table.size = 4 ∧ ∀ s : Sys, table[s.val]!.size = 35 := by decide
theorem triple_valid : ∀ s : Sys, ∀ v : Vertex,
    let (a,b,c) := triple s v
    0 < a ∧ a < b ∧ b < c ∧ c ≤ 15 := by decide
theorem steiner_pairs : ∀ s : Sys, ∀ i j : Fin 15, i < j →
    pop vertices (fun v => has (triple s v) (i.val+1) && has (triple s v) (j.val+1)) = 1 := by
  decide +kernel

theorem edge_diagonal : ∀ s : Sys, ∀ i : Vertex, edge s i i = false := by
  intro s i
  simp [edge]

set_option maxHeartbeats 6000000 in
theorem edge_symmetric : ∀ s : Sys, ∀ i j : Vertex, edge s i j = edge s j i := by
  decide +kernel

set_option maxHeartbeats 6000000 in
theorem degree_eighteen : ∀ s : Sys, ∀ i : Vertex,
    pop vertices (edge s i) = 18 := by decide +kernel

set_option maxRecDepth 12000 in
set_option maxHeartbeats 24000000 in
theorem common_nine : ∀ s : Sys, ∀ i j : Vertex, i ≠ j →
    pop vertices (fun v => edge s i v && edge s j v) = 9 := by decide +kernel

#print axioms table_shape
#print axioms triple_valid
#print axioms steiner_pairs
#print axioms edge_diagonal
#print axioms edge_symmetric
#print axioms degree_eighteen
#print axioms common_nine

abbrev Old := Sum Vertex Vertex
abbrev Joined := Sum Old (Fin 52)

def oldEdge (s t : Sys) : Old → Old → Bool
  | .inl i, .inl j => edge s i j
  | .inr i, .inr j => edge t i j
  | _, _ => false

def joinedEdge (s t : Sys) : Joined → Joined → Bool
  | .inl i, .inl j => oldEdge s t i j
  | .inr _, .inr _ => false
  | _, _ => true

def oldVertices : List Old := vertices.map Sum.inl ++ vertices.map Sum.inr
def joinedVertices : List Joined := oldVertices.map Sum.inl ++ (List.finRange 52).map Sum.inr

theorem pop_append (l m : List α) (p : α → Bool) : pop (l ++ m) p = pop l p + pop m p := by
  simp [pop]

theorem pop_map (l : List α) (f : α → β) (p : β → Bool) :
    pop (l.map f) p = pop l (p ∘ f) := by
  induction l with
  | nil => rfl
  | cons a as ih =>
    simp only [pop, List.map_cons, List.filter_cons, Function.comp_apply] at *
    split <;> simp_all

theorem joined_size : joinedVertices.length = 122 := by decide
theorem joined_unique : joinedVertices.Nodup := by decide
theorem fin_enum {n : Nat} (x : Fin n) : x ∈ List.finRange n := by
  apply List.mem_iff_getElem.mpr
  refine ⟨x.val, by simp [x.isLt], ?_⟩
  apply Fin.ext
  simp
theorem joined_all : ∀ x : Joined, x ∈ joinedVertices := by
  intro x
  cases x with
  | inl x => cases x <;> simp [joinedVertices, oldVertices, vertices, fin_enum]
  | inr x => simp [joinedVertices, fin_enum]

theorem old_degree (s t : Sys) (x : Old) : pop oldVertices (oldEdge s t x) = 18 := by
  have h : pop vertices (fun _ => false) = 0 := by decide
  cases x <;>
    simp only [oldVertices, pop_append, pop_map, Function.comp_def, oldEdge, degree_eighteen, h,
      Nat.zero_add, Nat.add_zero]

theorem joined_degree (s t : Sys) (x : Joined) : pop joinedVertices (joinedEdge s t x) = 70 := by
  cases x with
  | inl i =>
    simp only [joinedVertices, pop_append, pop_map, Function.comp_def, joinedEdge, old_degree]
    have h : pop (List.finRange 52) (fun _ => true) = 52 := by decide
    simp [h]
  | inr i =>
    simp only [joinedVertices, pop_append, pop_map, Function.comp_def, joinedEdge]
    have h : pop oldVertices (fun _ => true) = 70 := by decide
    have h0 : pop (List.finRange 52) (fun _ => false) = 0 := by decide
    rw [h, h0]

theorem joined_symmetric (s t : Sys) (x y : Joined) :
    joinedEdge s t x y = joinedEdge s t y x := by
  cases x with
  | inl x =>
    cases y with
    | inl y => cases x <;> cases y <;> simp [joinedEdge, oldEdge, edge_symmetric]
    | inr _ => rfl
  | inr x => cases y <;> rfl

theorem joined_loopless (s t : Sys) (x : Joined) : joinedEdge s t x x = false := by
  cases x with
  | inl x => cases x <;> simp [joinedEdge, oldEdge, edge_diagonal]
  | inr _ => rfl

theorem joined_distance_at_most_two (s t : Sys) (x y : Joined) :
    joinedEdge s t x y = true ∨
    ∃ mid, joinedEdge s t x mid = true ∧ joinedEdge s t mid y = true := by
  cases x <;> cases y
  · exact Or.inr ⟨.inr 0, rfl, rfl⟩
  · exact Or.inl rfl
  · exact Or.inl rfl
  · exact Or.inr ⟨.inl (.inl 0), rfl, rfl⟩

def graphX := joinedEdge 1 2
def graphY := joinedEdge 0 3

#print axioms joined_size
#print axioms joined_unique
#print axioms joined_all
#print axioms joined_degree
#print axioms joined_symmetric
#print axioms joined_loopless
#print axioms joined_distance_at_most_two
end OrderEleven
