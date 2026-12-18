import Lean

namespace DepthContrast

def weight (s : α → Int) (l : List α) : Int := (l.map s).sum

/-- Each ordinary recovery deletes one occurrence of its marked score. -/
def recover (s : α → Int) (w : Int) (l : List α) : Int :=
  (l.map (fun x => w - s x)).sum

theorem recover_sum (s : α → Int) (w : Int) (l : List α) :
    recover s w l = (l.length : Int)*w - weight s l := by
  induction l with
  | nil => simp [recover, weight]
  | cons a l ih =>
    simp only [recover, weight, List.map_cons, List.sum_cons, List.length_cons,
      Int.natCast_add, Int.natCast_one, Int.add_mul, Int.one_mul] at *
    omega

theorem protected_score (s : α → Int) (l : List α) :
    recover s (weight s l) l = ((l.length : Int)-1) * weight s l := by
  rw [recover_sum, Int.sub_mul, Int.one_mul]

theorem protected_score_sign (l : List α) (h : 0 < l.length)
    (c : Int) (hc : 0 ≤ c) :
    0 ≤ ((l.length : Int)-1)*c :=
  Int.mul_nonneg (by omega) hc

theorem sum_contrast_nonneg (f g : α → Int) (l : List α)
    (h : ∀ x ∈ l, g x ≤ f x) :
    0 ≤ weight f l - weight g l := by
  induction l with
  | nil => simp [weight]
  | cons a l ih =>
    have ha := h a (by simp)
    have ht := ih (fun x hx => h x (by simp [hx]))
    simp [weight] at *
    omega

theorem flip_peeled_contrast (M : Nat) (q : Int) (c : Int) :
    (q - (M+1 : Int))*c - q*c = -(M+1 : Int)*c := by
  simp only [Int.sub_mul, Int.neg_mul]; omega

theorem peel_sign (M : Nat) (c : Int) (hc : 0 ≤ c) :
    -(M+1 : Int)*c ≤ 0 := by
  rw [Int.neg_mul]
  have h := Int.mul_nonneg (show (0 : Int) ≤ (M+1 : Int) by omega) hc
  omega

#print axioms recover_sum
#print axioms protected_score
#print axioms protected_score_sign
#print axioms sum_contrast_nonneg
#print axioms flip_peeled_contrast
#print axioms peel_sign
end DepthContrast
