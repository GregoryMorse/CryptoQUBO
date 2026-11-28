module
public import CryptoQUBO.BlockAdditionQuboCoefficients
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

theorem addition_affine_rows_zero_constant (B blocks : Nat) :
    ∀ row∈List.ofFn (additionBlockAffine B blocks),affineScalarConstant row=0 := by
  intro row hrow
  obtain ⟨stage,hstage⟩ := List.mem_ofFn.mp hrow
  subst row
  exact addition_block_affine_scalar_constant B blocks stage

theorem addition_sum_single_product (n : Nat) (stage : Fin n) (u : Int)
    (f : Fin n → Int) :
    sumFn n (fun row => (if row=stage then u else 0)*f row)=u*f stage := by
  have he : (fun row : Fin n => (if row=stage then u else 0)*f row)=
      (fun row : Fin n => if row=stage then u*f stage else 0) := by
    funext row
    by_cases h : row=stage <;> simp [h]
  rw [he,sumFn_single]

theorem addition_sum_next_indicator (blocks : Nat) (stage : Fin blocks) :
    sumFn blocks (fun row => if row.val=stage.val+1 then (1 : Int) else 0)=
      if stage.val+1<blocks then 1 else 0 := by
  by_cases h : stage.val+1<blocks
  · let next : Fin blocks := ⟨stage.val+1,h⟩
    have he : (fun row : Fin blocks => if row.val=stage.val+1 then (1 : Int) else 0)=
        (fun row : Fin blocks => if row=next then 1 else 0) := by
      funext row
      have hr : row.val=stage.val+1 ↔ row=next := by
        constructor
        · intro he
          apply Fin.ext
          exact he
        · intro he
          have hv:=congrArg Fin.val he
          exact hv
      simp only [hr]
    rw [he,sumFn_single]
    simp [h]
  · have he : (fun row : Fin blocks => if row.val=stage.val+1 then (1 : Int) else 0)=
        (fun _ => 0) := by
      funext row
      have hr : row.val≠stage.val+1 := by have hb:=row.isLt;omega
      simp [hr]
    rw [he,sumFn_zero]
    simp [h]

theorem addition_primary_sign_square (tag : Fin 3) :
    additionPrimarySign tag*additionPrimarySign tag=1 := by
  unfold additionPrimarySign
  split <;> rfl

theorem addition_full_qubo_primary_linear (B blocks : Nat)
    (tag : Fin 3) (stage : Fin blocks) (digit : Fin B) :
    (additionFullQubo B blocks).linear
      (additionWireEncode (.primary tag stage digit))=
      ((2 : Int)^digit.val)*((2 : Int)^digit.val) := by
  rw [additionFullQubo,compiled_affine_squares_linear _ (addition_affine_rows_zero_constant B blocks)]
  simp only [List.map_ofFn]
  change sumFn blocks (fun row =>
    affineWireCoefficient (additionBlockAffine B blocks row)
      (additionWireEncode (.primary tag stage digit))*
    affineWireCoefficient (additionBlockAffine B blocks row)
      (additionWireEncode (.primary tag stage digit)))=_
  simp only [addition_block_primary_coefficient]
  rw [addition_sum_single_product]
  simp only [↓reduceIte]
  rw [Int.mul_assoc,←Int.mul_left_comm (additionPrimarySign tag),
    ←Int.mul_assoc,addition_primary_sign_square,Int.one_mul]

theorem addition_carry_row_square (B blocks : Nat) (row stage : Fin blocks) :
    affineWireCoefficient (additionBlockAffine B blocks row)
      (additionWireEncode (.carry stage))*
    affineWireCoefficient (additionBlockAffine B blocks row)
      (additionWireEncode (.carry stage))=
      (if row=stage then ((2 : Int)^B)*((2 : Int)^B) else 0)+
      (if row.val=stage.val+1 then 1 else 0) := by
  simp only [addition_block_carry_coefficient]
  by_cases he : row=stage
  · subst row
    have hn : stage.val+1≠stage.val := by omega
    have hn' : stage.val≠stage.val+1 := by omega
    simp only [hn,hn',↓reduceIte,Int.add_zero,Int.neg_mul_neg]
  · by_cases hn : stage.val+1=row.val
    · simp only [he,hn,↓reduceIte,Int.zero_add]
      rfl
    · have hn' : row.val≠stage.val+1 := fun h => hn h.symm
      simp only [he,hn,hn',↓reduceIte,Int.zero_add,Int.mul_zero]

theorem addition_full_qubo_carry_linear (B blocks : Nat) (stage : Fin blocks) :
    (additionFullQubo B blocks).linear (additionWireEncode (.carry stage))=
      ((2 : Int)^B)*((2 : Int)^B)+(if stage.val+1<blocks then 1 else 0) := by
  rw [additionFullQubo,compiled_affine_squares_linear _ (addition_affine_rows_zero_constant B blocks)]
  simp only [List.map_ofFn]
  change sumFn blocks (fun row =>
    affineWireCoefficient (additionBlockAffine B blocks row)
      (additionWireEncode (.carry stage))*
    affineWireCoefficient (additionBlockAffine B blocks row)
      (additionWireEncode (.carry stage)))=_
  simp only [addition_carry_row_square]
  rw [sumFn_add,sumFn_single,addition_sum_next_indicator]

theorem addition_full_qubo_primary_pair (B blocks : Nat)
    (tag : Fin 3) (stage : Fin blocks) (digit : Fin B) (other : AdditionWire B blocks)
    (horder : (additionWireEncode (.primary tag stage digit)).val<
      (additionWireEncode other).val) :
    (additionFullQubo B blocks).pair
      (additionWireEncode (.primary tag stage digit)) (additionWireEncode other)=
      2*(additionPrimarySign tag*(2 : Int)^digit.val*
        affineWireCoefficient (additionBlockAffine B blocks stage)
          (additionWireEncode other)) := by
  rw [additionFullQubo,compiled_affine_squares_pair _ (addition_affine_rows_zero_constant B blocks) _ _ horder]
  simp only [List.map_ofFn]
  change 2*sumFn blocks (fun row =>
    affineWireCoefficient (additionBlockAffine B blocks row)
      (additionWireEncode (.primary tag stage digit))*
    affineWireCoefficient (additionBlockAffine B blocks row)
      (additionWireEncode other))=_
  simp only [addition_block_primary_coefficient]
  rw [addition_sum_single_product]

theorem addition_full_qubo_primary_primary_pair (B blocks : Nat)
    (tag queryTag : Fin 3) (stage queryStage : Fin blocks) (digit queryDigit : Fin B)
    (horder : (additionWireEncode (.primary tag stage digit)).val<
      (additionWireEncode (.primary queryTag queryStage queryDigit)).val) :
    (additionFullQubo B blocks).pair
      (additionWireEncode (.primary tag stage digit))
      (additionWireEncode (.primary queryTag queryStage queryDigit))=
      if stage=queryStage then
        2*(additionPrimarySign tag*(2 : Int)^digit.val*
          (additionPrimarySign queryTag*(2 : Int)^queryDigit.val)) else 0 := by
  rw [addition_full_qubo_primary_pair _ _ _ _ _ _ horder,addition_block_primary_coefficient]
  by_cases h : stage=queryStage <;> simp [h]

theorem addition_full_qubo_primary_carry_pair (B blocks : Nat)
    (tag : Fin 3) (stage queryStage : Fin blocks) (digit : Fin B)
    (horder : (additionWireEncode (.primary tag stage digit)).val<
      (additionWireEncode (B:=B) (.carry queryStage)).val) :
    (additionFullQubo B blocks).pair
      (additionWireEncode (.primary tag stage digit)) (additionWireEncode (.carry queryStage))=
      2*(additionPrimarySign tag*(2 : Int)^digit.val*
        ((if stage=queryStage then -((2 : Int)^B) else 0)+
          (if queryStage.val+1=stage.val then 1 else 0))) := by
  rw [addition_full_qubo_primary_pair _ _ _ _ _ _ horder,addition_block_carry_coefficient]

end CryptoQUBO
