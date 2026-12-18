import Skeleton
namespace Tournament
open State

def scaledFine [DecidableEq α] (a : α → α → Int) (D N U : Int)
    (f : State α → Int) (m : State α) : Int :=
  (D-1) * fine a 0 0 f m + fine a N U f m

def scaledCoarse (n : Nat) (D N U : Int) (f : Nat × Nat → Int) (c : Nat × Nat) : Int :=
  (D-1) * coarse n 0 0 f c + coarse n N U f c

theorem scaledFine_explicit [DecidableEq α] (a : α → α → Int)
    (D N U : Int) (f : State α → Int) (m : State α) :
    scaledFine a D N U f m =
      (U - D * cut a m.occupied m.vacant - N*((m.seen.length : Int)+m.pending.length))*f m
      + D*su (fun x => su (fun y => a x y*f (m.activate y)) m.vacant) m.occupied
      + N*su (fun x => f (m.removeSeen x)) m.seen
      + N*su (fun x => f (m.removeFirst x)) m.pending := by
  dsimp [scaledFine, fine]
  generalize cut a m.occupied m.vacant = A
  generalize su (fun x => su (fun y => a x y * f (m.activate y)) m.vacant) m.occupied = B
  generalize su (fun x => f (m.removeSeen x)) m.seen = H
  generalize su (fun x => f (m.removeFirst x)) m.pending = P
  generalize f m = v
  simp only [Int.zero_mul, Int.add_zero, Int.sub_zero, Int.zero_sub, Int.sub_mul,
    Int.mul_add, Int.one_mul, Int.mul_neg, Int.neg_mul, Int.mul_assoc]
  omega

theorem scaled_row_mass [DecidableEq α] (a : α → α → Int) (D N U : Int) (m : State α) :
    scaledFine a D N U (fun _ => 1) m = U := by
  simp [scaledFine, fine_row_mass]

theorem scaled_one_step [DecidableEq α] (a : α → α → Int)
    (diag : ∀ x, a x x = 0) (opp : ∀ x y, x ≠ y → a x y + a y x = 1)
    (L : List α) (hn : L.Nodup) (d : Int) (reg : ∀ x ∈ L, su (a x) L = d)
    (D N U : Int) (f : Nat × Nat → Int) (m : State α) (hm : m.labels.Perm L) :
    scaledFine a D N U (f ∘ count) m = scaledCoarse L.length D N U f m.count := by
  simp only [scaledFine, scaledCoarse,
    one_step a diag opp L hn d reg 0 0 f m hm,
    one_step a diag opp L hn d reg N U f m hm]

theorem scaled_count_paths [DecidableEq α] (a : α → α → Int)
    (diag : ∀ x, a x x = 0) (opp : ∀ x y, x ≠ y → a x y + a y x = 1)
    (L : List α) (hn : L.Nodup) (d : Int) (reg : ∀ x ∈ L, su (a x) L = d)
    (D N U : Int) (gs : List ((Nat × Nat) → Int)) (f : (Nat × Nat) → Int) :
    ∀ m : State α, m.labels.Perm L →
      pathWeights (scaledFine a D N U) count gs f m =
        pathWeights (scaledCoarse L.length D N U) id gs f m.count := by
  induction gs with
  | nil => intro m hm; rfl
  | cons g gs ih =>
    intro m hm
    simp only [pathWeights, id_eq]
    have h₀ := fine_congr a 0 0 L _ _ ih m hm
    have h₁ := fine_congr a N U L _ _ ih m hm
    have h : scaledFine a D N U (pathWeights (scaledFine a D N U) count gs f) m =
        scaledFine a D N U ((pathWeights (scaledCoarse L.length D N U) id gs f) ∘ count) m := by
      simp only [scaledFine, h₀,h₁]
      rfl
    rw [h, scaled_one_step a diag opp L hn d reg D N U _ m hm]

theorem seven_scaled_paths (P H V : List (Fin 7))
    (he : (P ++ H ++ V).Perm (List.finRange 7))
    (D N U : Int) (gs : List ((Nat × Nat) → Int)) (f : (Nat × Nat) → Int) :
    normalizedPath (scaledFine arcA D N U) count U gs f ⟨P,H,V⟩ =
      normalizedPath (scaledFine arcB D N U) count U gs f ⟨P,H,V⟩ := by
  have hn : (List.finRange 7).Nodup := by decide
  simp only [normalizedPath,
    scaled_count_paths arcA arcA_diag arcA_opp _ hn 3 (fun x _ => arcA_regular x) D N U gs f ⟨P,H,V⟩ he,
    scaled_count_paths arcB arcB_diag arcB_opp _ hn 3 (fun x _ => arcB_regular x) D N U gs f ⟨P,H,V⟩ he]

private theorem cancel_rescale (w D U : Rat) (hD : D ≠ 0) (hU : U ≠ 0) :
    (w/D)/(U/D) = w/U := by
  have a : (w/D)*D = w := Rat.div_mul_cancel hD
  have b : (U/D)*D = U := Rat.div_mul_cancel hD
  have h : U/D ≠ 0 := by intro hz; rw [hz, Rat.zero_mul] at b; exact hU b.symm
  have c : (w/D)/(U/D)*(U/D) = w/D := Rat.div_mul_cancel h
  have e : (w/U)*U = w := Rat.div_mul_cancel hU
  have eq : ((w/D)/(U/D))*U = (w/U)*U := by
    calc
      _ = ((w/D)/(U/D))*((U/D)*D) := by rw [b]
      _ = w := by rw [← Rat.mul_assoc, c, a]
      _ = _ := e.symm
  simpa [Rat.mul_div_cancel hU] using congrArg (fun x : Rat => x/U) eq

theorem normalized_activation (D U : Rat) (hD : D ≠ 0) (hU : U ≠ 0) :
    1/(U/D) = D/U := by
  simpa [Rat.div_def, Rat.mul_inv_cancel D hD] using cancel_rescale D D U hD hU

theorem normalized_removal (D N U : Rat) (hD : D ≠ 0) (hU : U ≠ 0) :
    (N/D)/(U/D) = N/U := cancel_rescale N D U hD hU

theorem normalized_holding (D N U A s : Rat) (hD : D ≠ 0) (hU : U ≠ 0) :
    ((U/D)-A-(N/D)*s)/(U/D) = (U-D*A-N*s)/U := by
  have ha : ((U-D*A-N*s)/D)*D = U-D*A-N*s := Rat.div_mul_cancel hD
  have hu : (U/D)*D = U := Rat.div_mul_cancel hD
  have hn : (N/D)*D = N := Rat.div_mul_cancel hD
  have h : (U-D*A-N*s)/D = U/D-A-(N/D)*s := by
    have h' : (U-D*A-N*s)/D*D = (U/D-A-(N/D)*s)*D := by grind
    simpa [Rat.mul_div_cancel hD] using congrArg (fun x : Rat => x/D) h'
  rw [← h]
  exact cancel_rescale _ _ _ hD hU

def mixedWeights {Y : Type} (eval : Y → Rat) : List (Rat × Y) → Rat
  | [] => 0
  | (w,x) :: xs => w*eval x + mixedWeights eval xs

theorem seven_rational_mixture (P H V : List (Fin 7))
    (he : (P ++ H ++ V).Perm (List.finRange 7))
    (D N U : Int) (mix : List (Rat × List ((Nat × Nat) → Int))) (f : (Nat × Nat) → Int) :
    mixedWeights (fun gs => normalizedPath (scaledFine arcA D N U) count U gs f ⟨P,H,V⟩) mix =
      mixedWeights (fun gs => normalizedPath (scaledFine arcB D N U) count U gs f ⟨P,H,V⟩) mix := by
  induction mix with
  | nil => rfl
  | cons a l ih => rcases a with ⟨w,g⟩; simp only [mixedWeights, seven_scaled_paths P H V he D N U]

#print axioms scaledFine_explicit
#print axioms scaled_row_mass
#print axioms scaled_one_step
#print axioms scaled_count_paths
#print axioms seven_scaled_paths
#print axioms normalized_activation
#print axioms normalized_removal
#print axioms normalized_holding
#print axioms seven_rational_mixture

theorem scaled_nonnegative [DecidableEq α] (a : α → α → Int) (D N U : Int) (m : State α)
    (ha : ∀ x y, 0 ≤ a x y) (hd : 0 ≤ D) (hn : 0 ≤ N)
    (hu : D*cut a m.occupied m.vacant + N*((m.seen.length : Int) + m.pending.length) ≤ U)
    (f : State α → Int) (hf : ∀ x, 0 ≤ f x) :
    0 ≤ scaledFine a D N U f m := by
  rw [scaledFine_explicit]
  exact Int.add_nonneg (Int.add_nonneg (Int.add_nonneg
    (Int.mul_nonneg (by omega) (hf m))
    (Int.mul_nonneg hd (su_nonnegative _ _ (fun x _ => su_nonnegative _ _
      (fun y _ => Int.mul_nonneg (ha x y) (hf _))))))
    (Int.mul_nonneg hn (su_nonnegative _ _ (fun x _ => hf _))))
    (Int.mul_nonneg hn (su_nonnegative _ _ (fun x _ => hf _)))

def coveringRate (D N : Int) (n : Nat) : Int := D*((n : Int)*n+1)+N*n+1

theorem coveringRate_pos (D N : Int) (n : Nat) (hd : 0 ≤ D) (hn : 0 ≤ N) :
    0 < coveringRate D N n := by
  have h : (0 : Int) ≤ n := by omega
  have h₁ := Int.mul_nonneg hd (show 0 ≤ (n : Int)*n+1 by
    have := Int.mul_nonneg h h
    omega)
  have h₂ := Int.mul_nonneg hn h
  unfold coveringRate
  omega

theorem scaled_common_bound [DecidableEq α] (a : α → α → Int)
    (diag : ∀ x, a x x = 0) (opp : ∀ x y, x ≠ y → a x y + a y x = 1)
    (L : List α) (hn : L.Nodup) (d : Int) (reg : ∀ x ∈ L, su (a x) L = d)
    (D N : Int) (hD : 0 ≤ D) (hN : 0 ≤ N) (m : State α) (hm : m.labels.Perm L) :
    D * cut a m.occupied m.vacant + N*((m.seen.length : Int)+m.pending.length) ≤
      coveringRate D N L.length := by
  have hcut := common_bound a diag opp L hn d reg 0 (by omega) m hm
  simp only [Int.zero_mul, Int.add_zero] at hcut
  have hlen := hm.length_eq
  simp only [labels, List.length_append] at hlen
  have hs : (m.seen.length : Int)+m.pending.length ≤ L.length := by omega
  have ha := Int.mul_le_mul_of_nonneg_left hcut hD
  have hb := Int.mul_le_mul_of_nonneg_left hs hN
  unfold coveringRate
  omega

theorem clock_decompose (clock : Rat) (h : 0 < clock) :
    ∃ D N : Int, 0 < D ∧ 0 < N ∧ (N : Rat)/(D : Rat) = clock := by
  have hd : (0 : Int) < clock.den := by have := clock.den_pos; omega
  have he : (clock.num : Rat) / ((clock.den : Int) : Rat) = clock := by
    rw [← Rat.divInt_eq_div]
    exact Rat.num_divInt_den clock
  have hi : (0 : Rat) < (((clock.den : Int) : Rat))⁻¹ :=
    Rat.inv_pos.mpr (Rat.intCast_pos.mpr hd)
  have hm : (0 : Rat) < (clock.num : Rat) * (((clock.den : Int) : Rat))⁻¹ := by
    change 0 < (clock.num : Rat) / ((clock.den : Int) : Rat)
    rw [he]
    exact h
  have hn := Rat.intCast_pos.mp ((Rat.mul_pos_iff_of_pos_right hi).mp hm)
  exact ⟨_,_,hd,hn,he⟩

theorem seven_any_positive_clock_mixture (P H V : List (Fin 7))
    (he : (P ++ H ++ V).Perm (List.finRange 7))
    (clock : Rat) (hp : 0 < clock)
    (mix : List (Rat × List ((Nat × Nat) → Int))) (f : (Nat × Nat) → Int) :
    ∃ D N U : Int, 0 < D ∧ 0 < N ∧ 0 < U ∧ (N : Rat)/(D : Rat) = clock ∧
      mixedWeights (fun gs => normalizedPath (scaledFine arcA D N U) count U gs f ⟨P,H,V⟩) mix =
      mixedWeights (fun gs => normalizedPath (scaledFine arcB D N U) count U gs f ⟨P,H,V⟩) mix := by
  obtain ⟨D,N,hD,hN,h⟩ := clock_decompose clock hp
  exact ⟨D,N,coveringRate D N 7,hD,hN,coveringRate_pos D N 7 (by omega) (by omega),h,
    seven_rational_mixture P H V he _ _ _ mix f⟩

#print axioms scaled_nonnegative
#print axioms coveringRate_pos
#print axioms scaled_common_bound
#print axioms clock_decompose
#print axioms seven_any_positive_clock_mixture

theorem seven_finite_random_steps (P H V : List (Fin 7))
    (he : (P ++ H ++ V).Perm (List.finRange 7))
    (D N U : Int) (steps : List (Rat × Nat)) (f : (Nat × Nat) → Int) :
    mixedWeights (fun k => normalizedPath (scaledFine arcA D N U) count U
      (List.replicate k (fun _ => 1)) f ⟨P,H,V⟩) steps =
    mixedWeights (fun k => normalizedPath (scaledFine arcB D N U) count U
      (List.replicate k (fun _ => 1)) f ⟨P,H,V⟩) steps := by
  induction steps with
  | nil => rfl
  | cons a l ih => rcases a with ⟨w,k⟩; simp only [mixedWeights, seven_scaled_paths P H V he D N U]

#print axioms seven_finite_random_steps
end Tournament
