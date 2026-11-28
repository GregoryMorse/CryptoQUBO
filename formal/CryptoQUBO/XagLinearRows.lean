module
public import CryptoQUBO.XagAffineParity
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

theorem xag_support_affine_constant {n : Nat} (support : List (Fin n)) :
    xagAffineConstant (xagSupportAffine support)=0 := by
  induction support with
  | nil => rfl
  | cons i support ih =>
    change xagAffineConstant (xagSupportAffine support)=0
    exact ih

theorem xag_support_affine_parity {n : Nat}
    (support : List (Fin n)) (z : Assignment n) :
    xagAffineParity (xagSupportAffine support) z=xagSupportParity support z := by
  rw [xagAffineParity,xag_support_affine_eval]
  exact xag_support_integer_parity _ _

theorem xag_support_mod_two_congr {n : Nat} (a b : List (Fin n))
    (hl : ∀ i, xagAffineLinear (xagSupportAffine a) i%2=
      xagAffineLinear (xagSupportAffine b) i%2) (z : Assignment n) :
    xagSupportParity a z=xagSupportParity b z := by
  rw [← xag_support_affine_parity,← xag_support_affine_parity]
  exact xag_affine_parity_coefficients _ _
    (by rw [xag_support_affine_constant,xag_support_affine_constant]) hl z

def xagComposeSupportRows {n m : Nat} (rows : Fin m → List (Fin n)) :
    List (Fin m) → List (Fin n)
  | [] => []
  | i::support => rows i++xagComposeSupportRows rows support

theorem xag_support_row_composition_parity {n m : Nat}
    (rows : Fin m → List (Fin n)) (support : List (Fin m)) (z : Assignment n) :
    xagSupportParity (xagComposeSupportRows rows support) z=
      xagSupportParity support (fun i => xagSupportParity (rows i) z) := by
  induction support with
  | nil => rfl
  | cons i support ih =>
    rw [xagComposeSupportRows,xag_support_append,ih,xagSupportParity]

def xagApplyLinearRows {n m : Nat} (rows : Fin m → List (Fin n))
    (z : Assignment n) : Assignment m :=
  fun i => xagSupportParity (rows i) z

theorem xag_linear_rows_composition {n m k : Nat}
    (upper : Fin k → List (Fin m)) (lower : Fin m → List (Fin n))
    (z : Assignment n) :
    xagApplyLinearRows upper (xagApplyLinearRows lower z)=
      xagApplyLinearRows (fun i => xagComposeSupportRows lower (upper i)) z := by
  funext i
  exact (xag_support_row_composition_parity lower (upper i) z).symm

theorem xag_linear_rows_inverse {n m : Nat}
    (upper : Fin n → List (Fin m)) (lower : Fin m → List (Fin n))
    (hc : ∀ i j,
      xagAffineLinear (xagSupportAffine (xagComposeSupportRows lower (upper i))) j%2=
        xagAffineLinear (xagSupportAffine [i]) j%2) (z : Assignment n) :
    xagApplyLinearRows upper (xagApplyLinearRows lower z)=z := by
  rw [xag_linear_rows_composition]
  funext i
  have h := xag_support_mod_two_congr
    (xagComposeSupportRows lower (upper i)) [i] (hc i) z
  simpa only [xagApplyLinearRows,xagSupportParity,Bool.xor_false] using h

theorem xag_support_zero_assignment {n : Nat} (support : List (Fin n)) :
    xagSupportParity support (fun _ => false)=false := by
  induction support with
  | nil => rfl
  | cons i support ih => simp only [xagSupportParity,ih,Bool.false_xor]

theorem xag_linear_rows_zero {n m : Nat} (rows : Fin m → List (Fin n)) :
    xagApplyLinearRows rows (fun _ => false)=(fun _ => false) := by
  funext i
  exact xag_support_zero_assignment (rows i)

end CryptoQUBO
