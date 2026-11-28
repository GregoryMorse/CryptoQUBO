module
public import CryptoQUBO.CurrentAffineProjection
public import CryptoQUBO.XagLinearRows
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def currentAffineRowError (row : Finset String × Bool) (value : String → Bool) : Bool :=
  Bool.xor (currentXorSetParity row.1 value) row.2

def currentAffineCombineRows {n : Nat} (rows : Fin n → Finset String × Bool) :
    List (Fin n) → Finset String × Bool
  | [] => (∅,false)
  | i::rest => currentAffineAddRows (rows i) (currentAffineCombineRows rows rest)

def currentAffineBasisRows {n m : Nat} (rows : Fin n → Finset String × Bool)
    (basis : Fin m → List (Fin n)) : List (Finset String × Bool) :=
  List.ofFn (fun i => currentAffineCombineRows rows (basis i))

def currentAffineBasisInverseCheck {n m : Nat}
    (inverse : Fin n → List (Fin m)) (basis : Fin m → List (Fin n)) : Bool :=
  decide (∀ i j,xagAffineLinear (xagSupportAffine (xagComposeSupportRows basis (inverse i))) j%2=
    xagAffineLinear (xagSupportAffine [i]) j%2)

theorem current_affine_row_error_false (row : Finset String × Bool) (value : String → Bool) :
    currentAffineRowError row value=false ↔ currentAffineRowTruth row value := by
  unfold currentAffineRowError currentAffineRowTruth
  cases currentXorSetParity row.1 value <;> cases row.2 <;> decide

theorem current_affine_add_rows_error (row pivot : Finset String × Bool)
    (value : String → Bool) :
    currentAffineRowError (currentAffineAddRows row pivot) value=
      Bool.xor (currentAffineRowError row value) (currentAffineRowError pivot value) := by
  unfold currentAffineRowError currentAffineAddRows
  dsimp only
  rw [current_xor_set_symmDiff_parity]
  cases currentXorSetParity row.1 value <;> cases currentXorSetParity pivot.1 value <;>
    cases row.2 <;> cases pivot.2 <;> rfl

theorem current_affine_combine_rows_error {n : Nat}
    (rows : Fin n → Finset String × Bool) (support : List (Fin n)) (value : String → Bool) :
    currentAffineRowError (currentAffineCombineRows rows support) value=
      xagSupportParity support (fun i => currentAffineRowError (rows i) value) := by
  induction support with
  | nil => simp [currentAffineCombineRows,currentAffineRowError,currentXorSetParity,xagSupportParity]
  | cons i rest ih => rw [currentAffineCombineRows,current_affine_add_rows_error,ih,xagSupportParity]

theorem current_affine_basis_inverse_check_sound {n m : Nat}
    (inverse : Fin n → List (Fin m)) (basis : Fin m → List (Fin n))
    (h : currentAffineBasisInverseCheck inverse basis=true) (residual : Assignment n) :
    xagApplyLinearRows inverse (xagApplyLinearRows basis residual)=residual := by
  exact xag_linear_rows_inverse inverse basis (of_decide_eq_true h) residual

theorem current_affine_basis_zero_iff {n m : Nat}
    (inverse : Fin n → List (Fin m)) (basis : Fin m → List (Fin n))
    (h : currentAffineBasisInverseCheck inverse basis=true) (residual : Assignment n) :
    (∀ i,xagApplyLinearRows basis residual i=false) ↔ ∀ i,residual i=false := by
  constructor
  · intro hz i
    have he : xagApplyLinearRows basis residual=(fun _ => false) := funext hz
    have hr := current_affine_basis_inverse_check_sound inverse basis h residual
    rw [he,xag_linear_rows_zero] at hr
    exact congrFun hr.symm i
  · intro hz i
    have he : residual=(fun _ => false) := funext hz
    rw [he,xag_linear_rows_zero]

theorem current_affine_basis_transform_correct {n m : Nat}
    (rows : Fin n → Finset String × Bool)
    (inverse : Fin n → List (Fin m)) (basis : Fin m → List (Fin n))
    (h : currentAffineBasisInverseCheck inverse basis=true) (value : String → Bool) :
    currentAffineSystemTruth (currentAffineBasisRows rows basis) value ↔
      currentAffineSystemTruth (List.ofFn rows) value := by
  have hb : currentAffineSystemTruth (currentAffineBasisRows rows basis) value ↔
      ∀ i,xagApplyLinearRows basis (fun j => currentAffineRowError (rows j) value) i=false := by
    simp only [currentAffineSystemTruth,currentAffineBasisRows,List.mem_ofFn,forall_exists_index,
      forall_apply_eq_imp_iff,← current_affine_row_error_false,current_affine_combine_rows_error,
      xagApplyLinearRows]
  have hr : currentAffineSystemTruth (List.ofFn rows) value ↔
      ∀ i,currentAffineRowError (rows i) value=false := by
    simp only [currentAffineSystemTruth,List.mem_ofFn,forall_exists_index,
      forall_apply_eq_imp_iff,current_affine_row_error_false]
  exact hb.trans ((current_affine_basis_zero_iff inverse basis h _).trans hr.symm)

theorem current_affine_basis_projection_complete {n m : Nat}
    (rows : Fin n → Finset String × Bool)
    (inverse : Fin n → List (Fin m)) (basis : Fin m → List (Fin n))
    (h : currentAffineBasisInverseCheck inverse basis=true)
    (hidden : List String) (after : List (Finset String × Bool))
    (trace : CurrentAffineProjectionTrace hidden (currentAffineBasisRows rows basis) after)
    (value : String → Bool) :
    currentAffineSystemTruth (currentAffineCleanup after []) value ↔
      ∃ original,(∀ name,name∉hidden → original name=value name) ∧
        currentAffineSystemTruth (List.ofFn rows) original := by
  rw [current_affine_projected_system_complete hidden _ after trace value]
  simp_rw [current_affine_basis_transform_correct rows inverse basis h]

def currentAffineBasisCountCheck {n m : Nat}
    (inverse : Fin n → List (Fin m)) (basis : Fin m → List (Fin n)) : Bool :=
  decide (∀ i j,(xagComposeSupportRows basis (inverse i)).count j%2=
    if i=j then 1 else 0)

theorem current_affine_support_linear_count {n : Nat} (support : List (Fin n)) (j : Fin n) :
    xagAffineLinear (xagSupportAffine support) j=(support.count j : Int) := by
  induction support with
  | nil => rfl
  | cons i support ih =>
    simp only [xagSupportAffine,List.map_cons,xagAffineLinear,List.count_cons]
    simp only [xagSupportAffine] at ih
    by_cases h : j=i
    · subst j
      simp [ih,Int.add_comm]
    · simp [h,Ne.symm h,ih]

theorem current_affine_basis_count_check_sound {n m : Nat}
    (inverse : Fin n → List (Fin m)) (basis : Fin m → List (Fin n))
    (h : currentAffineBasisCountCheck inverse basis=true) :
    currentAffineBasisInverseCheck inverse basis=true := by
  apply decide_eq_true
  have hc : ∀ i j,(xagComposeSupportRows basis (inverse i)).count j%2=
      if i=j then 1 else 0 := of_decide_eq_true h
  intro i j
  rw [current_affine_support_linear_count,current_affine_support_linear_count]
  have hh := hc i j
  by_cases he : i=j
  · subst j
    simp at hh ⊢
    omega
  · simp [he] at hh ⊢
    omega

theorem current_affine_count_checked_projection_complete {n m : Nat}
    (rows : Fin n → Finset String × Bool)
    (inverse : Fin n → List (Fin m)) (basis : Fin m → List (Fin n))
    (h : currentAffineBasisCountCheck inverse basis=true)
    (hidden : List String) (after : List (Finset String × Bool))
    (trace : CurrentAffineProjectionTrace hidden (currentAffineBasisRows rows basis) after)
    (value : String → Bool) :
    currentAffineSystemTruth (currentAffineCleanup after []) value ↔
      ∃ original,(∀ name,name∉hidden → original name=value name) ∧
        currentAffineSystemTruth (List.ofFn rows) original :=
  current_affine_basis_projection_complete rows inverse basis
    (current_affine_basis_count_check_sound inverse basis h) hidden after trace value

end CryptoQUBO
