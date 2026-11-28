module
public import CryptoQUBO.OlderPackedRawProgram
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open Classical

theorem older_source_idx_map_injective {α β : Type} [BEq α] [LawfulBEq α] [BEq β] [LawfulBEq β]
    (f : α → β) (hf : Function.Injective f) (l : List α) (x : α) :
    (l.map f).idxOf (f x)=l.idxOf x := by
  simp only [List.idxOf,List.findIdx_map]
  congr 1
  funext y
  simp [hf.eq_iff]

theorem older_source_sum_rank_left {α β : Type} [BEq α] [LawfulBEq α] [BEq β] [LawfulBEq β] [BEq (α ⊕ β)] [LawfulBEq (α ⊕ β)]
    (a : List α) (b : List β) (x : α) (hx : x∈a) :
    (olderSourceSumRows a b).idxOf (.inl x)=a.idxOf x := by
  rw [olderSourceSumRows,List.idxOf_append_of_mem (List.mem_map.mpr ⟨x,hx,rfl⟩)]
  exact older_source_idx_map_injective Sum.inl Sum.inl_injective a x

theorem older_source_sum_rank_right {α β : Type} [BEq α] [LawfulBEq α] [BEq β] [LawfulBEq β] [BEq (α ⊕ β)] [LawfulBEq (α ⊕ β)]
    (a : List α) (b : List β) (y : β) :
    (olderSourceSumRows a b).idxOf (.inr y)=a.length+b.idxOf y := by
  rw [olderSourceSumRows,List.idxOf_append_of_notMem (by simp)]
  rw [List.length_map,older_source_idx_map_injective Sum.inr Sum.inr_injective]

theorem older_source_product_rank {α β : Type} [BEq α] [LawfulBEq α] [BEq β] [LawfulBEq β] [BEq (α × β)] [LawfulBEq (α × β)]
    (a : List α) (b : List β) (x : α) (y : β) (hx : x∈a) (hy : y∈b) :
    (a.product b).idxOf (x,y)=a.idxOf x*b.length+b.idxOf y := by
  induction a with
  | nil => simp at hx
  | cons z a ih =>
    change ((b.map (fun y=>(z,y)))++a.product b).idxOf (x,y)=_
    by_cases h : x=z
    · subst x
      rw [List.idxOf_append_of_mem (List.mem_map.mpr ⟨y,hy,rfl⟩)]
      rw [older_source_idx_map_injective (fun y=>(z,y)) (fun _ _ he=>Prod.mk.inj he |>.2)]
      simp
    · have hm : (x,y)∉b.map (fun y=>(z,y)) := by simp [Ne.symm h]
      rw [List.idxOf_append_of_notMem hm,List.length_map,ih (by simpa [h] using hx)]
      simp [Ne.symm h,Nat.add_mul]
      omega

theorem older_source_fin_range_rank {m : Nat} (j : Fin m) : (List.finRange m).idxOf j=j.val := by
  simp

theorem older_source_table_rank {n m : Nat} (x : Assignment n) (j : Fin m) :
    (olderSourceTableRows n m).idxOf (x,j)=(olderSourceAssignments n).idxOf x*m+j.val := by
  classical
  rw [olderSourceTableRows,older_source_product_rank _ _ _ _ (older_source_assignments_complete n x) (by simp)]
  simp

theorem older_source_pair_table_rank {n m : Nat} (x : Assignment n) (p : OlderJointPair m) :
    (olderSourcePairTableRows n m).idxOf (x,p)=
      (olderSourceAssignments n).idxOf x*m.choose 2+(olderSourcePairRows m).idxOf p := by
  classical
  rw [olderSourcePairTableRows,older_source_product_rank _ _ _ _ (older_source_assignments_complete n x)
    (older_source_pair_rows_complete m p),older_source_pair_rows_length]

theorem older_source_cross_rank {n m : Nat} (p : OlderPackedActive n) (j : Fin m) :
    (olderSourceCrossRows n m).idxOf (p,j)=(olderSourceActiveRows n).idxOf p*m+j.val := by
  classical
  rw [olderSourceCrossRows,older_source_product_rank _ _ _ _ (older_source_active_rows_complete n p) (by simp)]
  simp

theorem older_source_extra_rank {n m : Nat} (x : Assignment n) (p : OlderJointPair m) (side : Fin 2) :
    (olderSourceExtraRows n m).idxOf ((x,p),side)=
      ((olderSourceAssignments n).idxOf x*m.choose 2+(olderSourcePairRows m).idxOf p)*2+side.val := by
  classical
  rw [olderSourceExtraRows,older_source_product_rank _ _ _ _ (older_packed_pair_table_rows_complete n m (x,p)) (by simp)]
  simp [older_source_pair_table_rank]

theorem older_source_table_rows_length (n m : Nat) : (olderSourceTableRows n m).length=2^n*m := by
  simpa only [olderSourceTableRows,SProd.sprod,List.instSProd,older_source_assignments_length,List.length_finRange] using
    List.length_product (olderSourceAssignments n) (List.finRange m)

theorem older_source_pair_table_rows_length (n m : Nat) : (olderSourcePairTableRows n m).length=2^n*m.choose 2 := by
  simpa only [olderSourcePairTableRows,SProd.sprod,List.instSProd,older_source_assignments_length,older_source_pair_rows_length] using
    List.length_product (olderSourceAssignments n) (olderSourcePairRows m)

theorem older_source_cross_rows_length (n m : Nat) : (olderSourceCrossRows n m).length=(2^n/2)*n*m := by
  simpa only [olderSourceCrossRows,SProd.sprod,List.instSProd,older_source_active_rows_length,List.length_finRange] using
    List.length_product (olderSourceActiveRows n) (List.finRange m)

noncomputable def olderPackedRawRank {n m : Nat} (s : OlderPackedRawSlot n m) : Nat :=
  ((olderPackedRawEquiv n m).symm s).val

theorem older_packed_raw_rank_idx {n m : Nat} (s : OlderPackedRawSlot n m) :
    olderPackedRawRank s=(olderPackedRawSlots n m).idxOf s := by
  classical
  rfl

theorem older_packed_raw_rank_coefficient {n m : Nat} (s : OlderPackedCoefficientSlot n m) :
    olderPackedRawRank (.inl s : OlderPackedRawSlot n m)=(olderPackedCoefficientSlots n m).idxOf s := by
  classical
  rw [older_packed_raw_rank_idx]
  exact older_source_sum_rank_left _ _ s (older_packed_coefficient_slots_complete n m s)

theorem older_packed_raw_rank_table {n m : Nat} (x : Assignment n) (j : Fin m) :
    olderPackedRawRank (.inr (.inl (x,j)) : OlderPackedRawSlot n m)=
      olderSynthesisSlotCount (n+m)+1+(olderSourceAssignments n).idxOf x*m+j.val := by
  classical
  rw [older_packed_raw_rank_idx,olderPackedRawSlots,older_source_sum_rank_right,
    older_source_sum_rank_left _ _ _ (older_packed_table_rows_complete n m (x,j))]
  rw [older_packed_coefficient_slots_length,older_source_table_rank]
  omega

theorem older_packed_raw_rank_pair_bit {n m : Nat} (x : Assignment n) (p : OlderJointPair m) :
    olderPackedRawRank (.inr (.inr (.inl (x,p))) : OlderPackedRawSlot n m)=
      olderSynthesisSlotCount (n+m)+1+2^n*m+(olderSourceAssignments n).idxOf x*m.choose 2+(olderSourcePairRows m).idxOf p := by
  classical
  rw [older_packed_raw_rank_idx,olderPackedRawSlots,older_source_sum_rank_right,older_source_sum_rank_right,
    older_source_sum_rank_left _ _ _ (older_packed_pair_table_rows_complete n m (x,p))]
  rw [older_packed_coefficient_slots_length,older_source_table_rows_length,older_source_pair_table_rank]
  omega

theorem older_packed_raw_rank_cross {n m : Nat} (p : OlderPackedActive n) (j : Fin m) :
    olderPackedRawRank (.inr (.inr (.inr (.inl (p,j)))) : OlderPackedRawSlot n m)=
      olderSynthesisSlotCount (n+m)+1+2^n*m+2^n*m.choose 2+(olderSourceActiveRows n).idxOf p*m+j.val := by
  classical
  rw [older_packed_raw_rank_idx,olderPackedRawSlots,older_source_sum_rank_right,older_source_sum_rank_right,older_source_sum_rank_right,
    older_source_sum_rank_left _ _ _ (older_packed_cross_rows_complete n m (p,j))]
  rw [older_packed_coefficient_slots_length,older_source_table_rows_length,older_source_pair_table_rows_length,older_source_cross_rank]
  omega

theorem older_packed_raw_rank_linear {n m : Nat} (x : Assignment n) (j : Fin m) :
    olderPackedRawRank (.inr (.inr (.inr (.inr (.inl (x,j))))) : OlderPackedRawSlot n m)=
      olderSynthesisSlotCount (n+m)+1+2^n*m+2^n*m.choose 2+(2^n/2)*n*m+
        (olderSourceAssignments n).idxOf x*m+j.val := by
  classical
  rw [older_packed_raw_rank_idx,olderPackedRawSlots,older_source_sum_rank_right,older_source_sum_rank_right,older_source_sum_rank_right,older_source_sum_rank_right,
    older_source_sum_rank_left _ _ _ (older_packed_table_rows_complete n m (x,j))]
  rw [older_packed_coefficient_slots_length,older_source_table_rows_length,older_source_pair_table_rows_length,older_source_cross_rows_length,older_source_table_rank]
  omega

theorem older_packed_raw_rank_pair_product {n m : Nat} (x : Assignment n) (p : OlderJointPair m) :
    olderPackedRawRank (.inr (.inr (.inr (.inr (.inr (.inl (x,p)))))) : OlderPackedRawSlot n m)=
      olderSynthesisSlotCount (n+m)+1+2^n*m+2^n*m.choose 2+(2^n/2)*n*m+2^n*m+
        (olderSourceAssignments n).idxOf x*m.choose 2+(olderSourcePairRows m).idxOf p := by
  classical
  rw [older_packed_raw_rank_idx,olderPackedRawSlots,older_source_sum_rank_right,older_source_sum_rank_right,older_source_sum_rank_right,older_source_sum_rank_right,older_source_sum_rank_right,
    older_source_sum_rank_left _ _ _ (older_packed_pair_table_rows_complete n m (x,p))]
  rw [older_packed_coefficient_slots_length,older_source_table_rows_length,older_source_pair_table_rows_length,older_source_cross_rows_length,older_source_pair_table_rank]
  omega

theorem older_packed_raw_rank_extra {n m : Nat} (x : Assignment n) (p : OlderJointPair m) (side : Fin 2) :
    olderPackedRawRank (.inr (.inr (.inr (.inr (.inr (.inr (.inl ((x,p),side))))))) : OlderPackedRawSlot n m)=
      olderSynthesisSlotCount (n+m)+1+2^n*m+2^n*m.choose 2+(2^n/2)*n*m+2^n*m+2^n*m.choose 2+
        ((olderSourceAssignments n).idxOf x*m.choose 2+(olderSourcePairRows m).idxOf p)*2+side.val := by
  classical
  rw [older_packed_raw_rank_idx,olderPackedRawSlots,older_source_sum_rank_right,older_source_sum_rank_right,older_source_sum_rank_right,older_source_sum_rank_right,older_source_sum_rank_right,older_source_sum_rank_right,
    older_source_sum_rank_left _ _ _ (older_packed_extra_rows_complete n m ((x,p),side))]
  rw [older_packed_coefficient_slots_length,older_source_table_rows_length,older_source_pair_table_rows_length,older_source_cross_rows_length,older_source_extra_rank]
  omega

theorem older_packed_source_primary_linear_rank {n m : Nat} (i : Fin n) :
    olderPackedRawRank (.inl (.inl i) : OlderPackedRawSlot n m)=i.val := by
  rw [older_packed_raw_rank_coefficient,olderPackedCoefficientSlots,
    older_source_sum_rank_left _ _ _ (by simp)]
  simp

theorem older_packed_source_primary_pair_rank {n m : Nat} (p : OlderJointPair n) :
    olderPackedRawRank (.inl (.inr (.inl p)) : OlderPackedRawSlot n m)=n+(olderSourcePairRows n).idxOf p := by
  rw [older_packed_raw_rank_coefficient,olderPackedCoefficientSlots,older_source_sum_rank_right,
    older_source_sum_rank_left _ _ _ (older_source_pair_rows_complete n p)]
  simp

theorem older_packed_source_mixed_rank {n m : Nat} (j : Fin m) (i : Fin n) :
    olderPackedRawRank (.inl (.inr (.inr (.inl (j,i)))) : OlderPackedRawSlot n m)=n+n.choose 2+j.val*n+i.val := by
  have hm : (j,i)∈(List.finRange m).product (List.finRange n) := List.mem_product.mpr ⟨by simp,by simp⟩
  rw [older_packed_raw_rank_coefficient,olderPackedCoefficientSlots,older_source_sum_rank_right,older_source_sum_rank_right,
    older_source_sum_rank_left ((List.finRange m).product (List.finRange n)) _ (j,i) hm,
    older_source_product_rank (List.finRange m) (List.finRange n) j i (by simp) (by simp)]
  simp [older_source_pair_rows_length,Nat.add_assoc]

theorem older_packed_source_auxiliary_linear_rank {n m : Nat} (j : Fin m) :
    olderPackedRawRank (.inl (.inr (.inr (.inr (.inl j)))) : OlderPackedRawSlot n m)=n+n.choose 2+m*n+j.val := by
  have h := List.length_product (List.finRange m) (List.finRange n)
  rw [older_packed_raw_rank_coefficient,olderPackedCoefficientSlots,older_source_sum_rank_right,older_source_sum_rank_right,older_source_sum_rank_right,
    older_source_sum_rank_left _ _ _ (by simp)]
  simp only [older_source_pair_rows_length,List.length_finRange,List.idxOf_finRange]
  simpa only [SProd.sprod,List.instSProd,List.length_finRange,Nat.add_assoc] using congrArg (fun k=>n+(n.choose 2+(k+j.val))) h

theorem older_packed_source_auxiliary_pair_rank {n m : Nat} (p : OlderJointPair m) :
    olderPackedRawRank (.inl (.inr (.inr (.inr (.inr (.inl p))))) : OlderPackedRawSlot n m)=
      n+n.choose 2+m*n+m+(olderSourcePairRows m).idxOf p := by
  have h := List.length_product (List.finRange m) (List.finRange n)
  rw [older_packed_raw_rank_coefficient,olderPackedCoefficientSlots,older_source_sum_rank_right,older_source_sum_rank_right,older_source_sum_rank_right,older_source_sum_rank_right,
    older_source_sum_rank_left _ _ _ (older_source_pair_rows_complete m p)]
  simp only [older_source_pair_rows_length,List.length_finRange]
  simpa only [SProd.sprod,List.instSProd,List.length_finRange,Nat.add_assoc] using
    congrArg (fun k=>n+(n.choose 2+(k+(m+(olderSourcePairRows m).idxOf p)))) h

theorem older_packed_source_constant_rank (n m : Nat) :
    olderPackedRawRank (.inl (.inr (.inr (.inr (.inr (.inr ()))))) : OlderPackedRawSlot n m)=olderSynthesisSlotCount (n+m) := by
  have h := List.length_product (List.finRange m) (List.finRange n)
  have hh : ((List.finRange m).product (List.finRange n)).length=m*n := by
    simpa only [SProd.sprod,List.instSProd,List.length_finRange] using h
  rw [older_packed_raw_rank_coefficient,olderPackedCoefficientSlots,older_source_sum_rank_right,older_source_sum_rank_right,older_source_sum_rank_right,older_source_sum_rank_right,older_source_sum_rank_right]
  simp only [List.length_finRange,older_source_pair_rows_length,hh,List.idxOf_cons_self,add_zero]
  have hc := older_packed_coefficient_split_dimension n m
  omega

end CryptoQUBO
