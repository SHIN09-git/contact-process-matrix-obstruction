import Tournament
namespace Tournament

theorem skew_internal_zero (a : α → α → Int) (l : List α)
    (skew : ∀ x y, a x y + a y x = 0) : cut a l l = 0 := by
  have h : cut a l l + cut a l l = 0 := by
    unfold cut
    conv => lhs; rhs; rw [su_swap a l l]
    rw [← su_add]
    calc
      _ = su (fun _ => (0 : Int)) l := by
        apply su_congrOn
        intro x hx
        rw [← su_add]
        calc
          _ = su (fun _ => (0 : Int)) l := su_congrOn _ _ _ (fun y _ => skew x y)
          _ = _ := by simp [su_const]
      _ = _ := by simp [su_const]
  omega

/-- Exact cancellation of the signed cut of a skew row-zero perturbation
supported in any prescribed class. -/
theorem skew_cut_zero (a : α → α → Int) (S V : List α)
    (skew : ∀ x y, a x y + a y x = 0)
    (rowzero : ∀ x ∈ S, su (a x) (S ++ V) = 0) :
    cut a S V = 0 := by
  have h : cut a S (S ++ V) = 0 := by
    unfold cut
    rw [su_congrOn _ _ _ rowzero, su_const]
    simp
  rw [cut_append, skew_internal_zero a S skew] at h
  omega

theorem skew_constant_birth_zero (a : α → α → Int) (S V : List α) (c : Int)
    (skew : ∀ x y, a x y + a y x = 0)
    (rowzero : ∀ x ∈ S, su (a x) (S ++ V) = 0) :
    cut a S V * c = 0 := by
  rw [skew_cut_zero a S V skew rowzero]
  simp

#print axioms skew_internal_zero
#print axioms skew_cut_zero
#print axioms skew_constant_birth_zero
end Tournament
