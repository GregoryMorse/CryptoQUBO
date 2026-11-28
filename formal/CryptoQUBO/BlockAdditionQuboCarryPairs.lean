module
public import CryptoQUBO.BlockAdditionQuboMatrix
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

theorem addition_carry_wire_order (B blocks : Nat) (stage queryStage : Fin blocks)
    (h : (additionWireEncode (B:=B) (.carry stage)).val<
      (additionWireEncode (B:=B) (.carry queryStage)).val) :
    stage.val<queryStage.val := by
  change 3*blocks*B+stage.val<3*blocks*B+queryStage.val at h
  omega

theorem addition_carry_row_product (B blocks : Nat)
    (row stage queryStage : Fin blocks) (horder : stage.val<queryStage.val) :
    affineWireCoefficient (additionBlockAffine B blocks row)
      (additionWireEncode (.carry stage))*
    affineWireCoefficient (additionBlockAffine B blocks row)
      (additionWireEncode (.carry queryStage))=
      if row=queryStage then
        (if stage.val+1=queryStage.val then -((2 : Int)^B) else 0) else 0 := by
  simp only [addition_block_carry_coefficient]
  have hne : stage≠queryStage := by
    intro h
    have hv:=congrArg Fin.val h
    omega
  by_cases hr : row=stage
  · subst row
    have hn1 : stage.val+1≠stage.val := by omega
    have hn2 : queryStage.val+1≠stage.val := by omega
    simp only [hne,hn1,hn2,↓reduceIte,Int.add_zero,Int.mul_zero]
  · by_cases hq : row=queryStage
    · subst row
      have hne' : queryStage≠stage := fun h=>hne h.symm
      have hn : queryStage.val+1≠queryStage.val := by omega
      simp only [hne',hn,↓reduceIte,Int.zero_add,Int.add_zero]
      by_cases hs : stage.val+1=queryStage.val
      · simp only [hs,↓reduceIte,Int.one_mul]
      · simp only [hs,↓reduceIte,Int.zero_mul]
    · simp only [hr,hq,↓reduceIte,Int.zero_add]
      by_cases hs : stage.val+1=row.val
      · have hn : queryStage.val+1≠row.val := by omega
        simp only [hs,hn,↓reduceIte,Int.mul_zero]
      · simp only [hs,↓reduceIte,Int.zero_mul]

theorem addition_full_qubo_carry_pair (B blocks : Nat)
    (stage queryStage : Fin blocks)
    (horder : (additionWireEncode (B:=B) (.carry stage)).val<
      (additionWireEncode (B:=B) (.carry queryStage)).val) :
    (additionFullQubo B blocks).pair
      (additionWireEncode (.carry stage)) (additionWireEncode (.carry queryStage))=
      if stage.val+1=queryStage.val then -2*((2 : Int)^B) else 0 := by
  rw [additionFullQubo,compiled_affine_squares_pair _
    (addition_affine_rows_zero_constant B blocks) _ _ horder]
  simp only [List.map_ofFn]
  change 2*sumFn blocks (fun row =>
    affineWireCoefficient (additionBlockAffine B blocks row)
      (additionWireEncode (.carry stage))*
    affineWireCoefficient (additionBlockAffine B blocks row)
      (additionWireEncode (.carry queryStage)))=_
  have hs := addition_carry_wire_order B blocks stage queryStage horder
  simp only [addition_carry_row_product B blocks _ stage queryStage hs]
  rw [sumFn_single]
  by_cases hn : stage.val+1=queryStage.val
  · simp only [hn,↓reduceIte,Int.mul_neg,Int.neg_mul]
  · simp [hn]

theorem addition_full_qubo_lower_pair (B blocks : Nat)
    (i j : Fin (3*blocks*B+blocks)) (h : j.val≤i.val) :
    (additionFullQubo B blocks).pair i j=0 :=
  compiled_affine_squares_lower_pair _ i j h

theorem addition_carry_primary_wire_not_ordered (B blocks : Nat)
    (stage queryStage : Fin blocks) (tag : Fin 3) (digit : Fin B) :
    ¬ (additionWireEncode (B:=B) (.carry stage)).val<
      (additionWireEncode (.primary tag queryStage digit)).val := by
  have h := (additionPairIndex (additionPairIndex tag queryStage) digit).isLt
  change ¬3*blocks*B+stage.val<
    (additionPairIndex (additionPairIndex tag queryStage) digit).val
  omega

end CryptoQUBO
