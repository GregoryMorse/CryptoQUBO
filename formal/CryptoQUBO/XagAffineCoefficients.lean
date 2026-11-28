module
public import CryptoQUBO.XagMaterialization
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def xagAffineConstant {n : Nat} : Affine n → Int
  | [] => 0
  | .constant c::rest => c+xagAffineConstant rest
  | .linear _ _::rest => xagAffineConstant rest

def xagAffineLinear {n : Nat} : Affine n → Fin n → Int
  | [],_ => 0
  | .constant _::rest,i => xagAffineLinear rest i
  | .linear c j::rest,i => (if i=j then c else 0)+xagAffineLinear rest i

theorem xag_affine_delta_sum {n : Nat} (j : Fin n) (c : Int)
    (z : Assignment n) :
    sumFn n (fun i => (if i=j then c else 0)*bit (z i))=c*bit (z j) := by
  have h : ∀ i : Fin n, (if i=j then c else 0)*bit (z i)=
      if i=j then c*bit (z j) else 0 := by
    intro i
    by_cases hi : i=j <;> simp [hi]
  rw [sumFn_congr _ _ _ h]
  exact sumFn_single n j (c*bit (z j))

theorem xag_affine_coefficients_eval {n : Nat} (a : Affine n) (z : Assignment n) :
    affineEval a z=xagAffineConstant a+
      sumFn n (fun i => xagAffineLinear a i*bit (z i)) := by
  induction a with
  | nil =>
    simp only [affineEval_nil,xagAffineConstant,xagAffineLinear,Int.zero_mul,
      sumFn_zero,Int.add_zero]
  | cons t rest ih =>
    cases t with
    | constant c =>
      simp only [affineEval_cons,linearTermEval,xagAffineConstant,xagAffineLinear,ih]
      omega
    | linear c j =>
      simp only [affineEval_cons,linearTermEval,xagAffineConstant,xagAffineLinear,
        Int.add_mul,sumFn_add,xag_affine_delta_sum,ih]
      omega

theorem xag_affine_coefficient_extensional {n : Nat} (a b : Affine n)
    (hc : xagAffineConstant a=xagAffineConstant b)
    (hl : ∀ i, xagAffineLinear a i=xagAffineLinear b i) (z : Assignment n) :
    affineEval a z=affineEval b z := by
  rw [xag_affine_coefficients_eval,xag_affine_coefficients_eval,hc]
  have h : ∀ i, xagAffineLinear a i*bit (z i)=xagAffineLinear b i*bit (z i) :=
    fun i => by rw [hl i]
  rw [sumFn_congr _ _ _ h]

theorem xag_support_affine_constant_zero {n : Nat} (support : List (Fin n)) :
    xagAffineConstant (xagSupportAffine support)=0 := by
  induction support with
  | nil => rfl
  | cons i support ih =>
    simpa only [xagSupportAffine,List.map_cons,xagAffineConstant] using ih

theorem xag_support_parity_coefficient_extensional {n : Nat}
    (a b : List (Fin n))
    (hl : ∀ i, xagAffineLinear (xagSupportAffine a) i=
      xagAffineLinear (xagSupportAffine b) i) (z : Assignment n) :
    xagSupportParity a z=xagSupportParity b z := by
  have hc : xagAffineConstant (xagSupportAffine a)=
      xagAffineConstant (xagSupportAffine b) := by
    rw [xag_support_affine_constant_zero,xag_support_affine_constant_zero]
  have he := xag_affine_coefficient_extensional
    (xagSupportAffine a) (xagSupportAffine b) hc hl z
  rw [xag_support_affine_eval,xag_support_affine_eval] at he
  have hp : xagSupportPopulation a z=xagSupportPopulation b z := by omega
  rw [← xag_support_integer_parity a z,← xag_support_integer_parity b z,hp]

end CryptoQUBO
