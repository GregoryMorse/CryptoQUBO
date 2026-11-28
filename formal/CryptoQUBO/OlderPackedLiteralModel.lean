module
public import CryptoQUBO.OlderPackedEmittedModel
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped BigOperators

-- Computable literal addresses: no evaluation of a choice-based equivalence.
def olderPackedSourceActiveAddress {n : Nat} (p : OlderPackedActive n) : Nat :=
  olderSourceBlockStart (olderSourceAssignments n) olderSourceActiveBlock (olderSourceBigValue n p.1.1)+
    (olderSourceActiveColumns p.1.1).idxOf ⟨p.1.2,p.2⟩

def olderPackedLiteralAddress {n m : Nat} : OlderPackedRawSlot n m → Nat
  | .inl (.inl i) => i.val
  | .inl (.inr (.inl p)) => n+(olderSourcePairRows n).idxOf p
  | .inl (.inr (.inr (.inl ji))) => n+n.choose 2+ji.1.val*n+ji.2.val
  | .inl (.inr (.inr (.inr (.inl j)))) => n+n.choose 2+m*n+j.val
  | .inl (.inr (.inr (.inr (.inr (.inl p))))) => n+n.choose 2+m*n+m+(olderSourcePairRows m).idxOf p
  | .inl (.inr (.inr (.inr (.inr (.inr _))))) => olderSynthesisSlotCount (n+m)
  | .inr (.inl t) => olderSynthesisSlotCount (n+m)+1+olderSourceBigValue n t.1*m+t.2.val
  | .inr (.inr (.inl p)) => olderSynthesisSlotCount (n+m)+1+2^n*m+olderSourceBigValue n p.1*m.choose 2+(olderSourcePairRows m).idxOf p.2
  | .inr (.inr (.inr (.inl c))) => olderSynthesisSlotCount (n+m)+1+2^n*m+2^n*m.choose 2+olderPackedSourceActiveAddress c.1*m+c.2.val
  | .inr (.inr (.inr (.inr (.inl t)))) => olderSynthesisSlotCount (n+m)+1+2^n*m+2^n*m.choose 2+(2^n/2)*n*m+olderSourceBigValue n t.1*m+t.2.val
  | .inr (.inr (.inr (.inr (.inr (.inl p))))) => olderSynthesisSlotCount (n+m)+1+2^n*m+2^n*m.choose 2+(2^n/2)*n*m+2^n*m+olderSourceBigValue n p.1*m.choose 2+(olderSourcePairRows m).idxOf p.2
  | .inr (.inr (.inr (.inr (.inr (.inr (.inl e)))))) => olderSynthesisSlotCount (n+m)+1+2^n*m+2^n*m.choose 2+(2^n/2)*n*m+2^n*m+2^n*m.choose 2+(olderSourceBigValue n e.1.1*m.choose 2+(olderSourcePairRows m).idxOf e.1.2)*2+e.2.val
  | .inr (.inr (.inr (.inr (.inr (.inr (.inr z)))))) => Fin.elim0 z

theorem older_packed_assignment_list_rank {n : Nat} (x : Assignment n) :
    (olderSourceAssignments n).idxOf x=olderSourceBigValue n x :=
  older_source_assignment_rank_big_value n x

theorem older_packed_active_list_rank {n : Nat} (p : OlderPackedActive n) :
    (olderSourceActiveRows n).idxOf p=olderPackedSourceActiveAddress p := by
  let col : OlderSourceActiveColumn p.1.1 := ⟨p.1.2,p.2⟩
  let j := (olderSourceActiveColumnEquiv p.1.1).symm col
  have hj : (olderSourceActiveColumns p.1.1).get j=col := (olderSourceActiveColumnEquiv p.1.1).apply_symm_apply col
  have h := older_source_active_column_global_rank p.1.1 j
  have he : (⟨(p.1.1,((olderSourceActiveColumns p.1.1).get j).val),((olderSourceActiveColumns p.1.1).get j).prop⟩ : OlderPackedActive n)=p := by
    rw [hj]
  rw [he,olderSourceActiveStart,older_source_assignment_rank_big_value] at h
  have hjrank : (olderSourceActiveColumns p.1.1).idxOf col=j.val := by
    have hg : (olderSourceActiveColumns p.1.1)[j.val]=col := hj
    have hh := (older_source_active_columns_nodup p.1.1).idxOf_getElem j.val j.isLt
    rwa [hg] at hh
  let i := (olderSourceActiveEquiv n).symm p
  have hirank : (olderSourceActiveRows n).idxOf p=i.val := by
    have hg : (olderSourceActiveRows n)[i.val]=p := (olderSourceActiveEquiv n).apply_symm_apply p
    have hh := (older_source_active_rows_nodup n).idxOf_getElem i.val i.isLt
    rwa [hg] at hh
  rw [hirank,olderPackedSourceActiveAddress,hjrank]
  exact h

theorem older_packed_literal_address_exact {n m : Nat} (s : OlderPackedRawSlot n m) :
    olderPackedLiteralAddress s=olderPackedRawRank s := by
  classical
  rcases s with c|t|p|c|t|p|e|z
  · rcases c with i|p|ji|j|p|u
    · exact (older_packed_source_primary_linear_rank i).symm
    · exact (older_packed_source_primary_pair_rank p).symm
    · exact (older_packed_source_mixed_rank ji.1 ji.2).symm
    · exact (older_packed_source_auxiliary_linear_rank j).symm
    · exact (older_packed_source_auxiliary_pair_rank p).symm
    · exact (older_packed_source_constant_rank n m).symm
  · simpa only [olderPackedLiteralAddress,older_packed_assignment_list_rank] using (older_packed_raw_rank_table t.1 t.2).symm
  · simpa only [olderPackedLiteralAddress,older_packed_assignment_list_rank] using (older_packed_raw_rank_pair_bit p.1 p.2).symm
  · simpa only [olderPackedLiteralAddress,older_packed_active_list_rank] using (older_packed_raw_rank_cross c.1 c.2).symm
  · simpa only [olderPackedLiteralAddress,older_packed_assignment_list_rank] using (older_packed_raw_rank_linear t.1 t.2).symm
  · simpa only [olderPackedLiteralAddress,older_packed_assignment_list_rank] using (older_packed_raw_rank_pair_product p.1 p.2).symm
  · simpa only [olderPackedLiteralAddress,older_packed_assignment_list_rank] using (older_packed_raw_rank_extra e.1.1 e.1.2 e.2).symm
  · exact Fin.elim0 z

def olderPackedLiteralFortet {n m : Nat} (x y z : OlderPackedRawSlot n m) (r : Fin 3) : List Int :=
  olderPackedNumericFortet (olderPackedPhysicalWidths n m).sum
    (olderPackedLiteralAddress x) (olderPackedLiteralAddress y) (olderPackedLiteralAddress z) r

def olderPackedLiteralMcCormick {n m : Nat} (C : Int) (c s z : OlderPackedRawSlot n m) (r : Fin 4) : List Int :=
  olderPackedNumericMcCormick (olderPackedPhysicalWidths n m).sum C
    (olderPackedLiteralAddress c) (olderPackedLiteralAddress s) (olderPackedLiteralAddress z) r

def olderPackedLiteralTableSelector {n m : Nat} (x : Assignment n) (j : Fin m) : List Int :=
  olderPackedNumericSelector (olderPackedPhysicalWidths n m).sum (olderPackedLiteralAddress (olderPackedTableSlot x j))

theorem older_packed_literal_fortet_exact {n m : Nat} (x y z : OlderPackedRawSlot n m) (r : Fin 3) :
    olderPackedLiteralFortet x y z r=olderPackedEmittedFortet x y z r := by
  simp only [olderPackedLiteralFortet,older_packed_literal_address_exact,older_packed_emitted_fortet_numeric]

theorem older_packed_literal_mccormick_exact {n m : Nat} (C : Int) (c s z : OlderPackedRawSlot n m) (r : Fin 4) :
    olderPackedLiteralMcCormick C c s z r=olderPackedEmittedMcCormick C c s z r := by
  simp only [olderPackedLiteralMcCormick,older_packed_literal_address_exact,older_packed_emitted_mccormick_numeric]

theorem older_packed_literal_table_selector_exact {n m : Nat} (x : Assignment n) (j : Fin m) :
    olderPackedLiteralTableSelector x j=olderPackedEmittedTableSelector x j := by
  simp only [olderPackedLiteralTableSelector,olderPackedEmittedTableSelector,older_packed_literal_address_exact]


def olderPackedLiteralFortetBatch {n m : Nat} (x y z : OlderPackedRawSlot n m) :
    List OlderPackedEmittedConstraint :=
  (List.finRange 3).map (fun r=>(olderPackedLiteralFortet x y z r,(![0,0,1] : Fin 3 → Int) r))

def olderPackedLiteralMcCormickBatch {n m : Nat} (C : Int) (c s z : OlderPackedRawSlot n m) :
    List OlderPackedEmittedConstraint :=
  (List.finRange 4).map (fun r=>(olderPackedLiteralMcCormick C c s z r,(![0,C,0,C] : Fin 4 → Int) r))

def olderPackedLiteralPairBatch {n m : Nat} (C : Int) (x : Assignment n) (p : OlderJointPair m) :
    List OlderPackedEmittedConstraint :=
  olderPackedLiteralFortetBatch (olderPackedTableSlot x p.1.1) (olderPackedTableSlot x p.1.2) (olderPackedConjunctionSlot x p) ++
  olderPackedLiteralMcCormickBatch C (olderPackedPairCoefficientSlot p) (olderPackedConjunctionSlot x p) (olderPackedPairSlot x p) ++
  olderPackedLiteralMcCormickBatch C (olderPackedPairCoefficientSlot p) (olderPackedTableSlot x p.1.1) (olderPackedExtraSlot x p 0) ++
  olderPackedLiteralMcCormickBatch C (olderPackedPairCoefficientSlot p) (olderPackedTableSlot x p.1.2) (olderPackedExtraSlot x p 1)

def olderPackedLiteralProductsAt {n m : Nat} (C : Int) (x : Assignment n) :
    List OlderPackedEmittedConstraint :=
  (olderSourceActiveBlock x).flatMap (fun p=>(List.finRange m).flatMap (fun j=>
    olderPackedLiteralMcCormickBatch C (olderPackedMixedCoefficientSlot j p.1.2)
      (olderPackedTableSlot p.1.1 j) (olderPackedCrossSlot p j))) ++
  (List.finRange m).flatMap (fun i=>
    olderPackedLiteralMcCormickBatch C (olderPackedLinearCoefficientSlot i) (olderPackedTableSlot x i) (olderPackedLinearSlot x i) ++
    (olderPackedSourcePairsAt i).flatMap (olderPackedLiteralPairBatch C x))

def olderPackedLiteralZeroChoiceEq {n m : Nat} (f : Assignment n → Bool) :
    List OlderPackedEmittedConstraint :=
  (List.finRange m).flatMap (fun j=>(olderSourceAssignments n).flatMap (fun x=>
    if (olderSourceBaseNum f &&& (1 <<< olderSourceBigValue n x))=0 then
      [(olderPackedLiteralTableSelector x j,0)] else []))

def olderPackedLiteralDefaultEq {n m : Nat} (f : Assignment n → Bool) :
    List OlderPackedEmittedConstraint :=
  (olderSourceAssignments n).flatMap (olderPackedEmittedBaseEq (m:=m) f) ++ olderPackedLiteralZeroChoiceEq (m:=m) f

def olderPackedLiteralDefaultLe {n m : Nat} (C : Int) (f : Assignment n → Bool) :
    List OlderPackedEmittedConstraint :=
  (olderSourceAssignments n).flatMap (fun x=>
    olderPackedEmittedBaseLe (m:=m) f x ++ olderPackedEmittedMaskLe (m:=m) f x ++ olderPackedLiteralProductsAt (m:=m) C x)

def olderPackedLiteralDefaultBounds (n m : Nat) (C : Int) : List (Int × Int) :=
  (olderPackedRawSlots n m).map (fun s=>(olderPackedRawLower C s,olderPackedRawUpper C s))

def olderPackedLiteralDefaultObjective {n m : Nat} (f : Assignment n → Bool) : List Int :=
  (olderPackedRawSlots n m).map (fun s=>match s with
    | .inr (.inl xj) => if (olderSourceBaseNum f &&& (1 <<< olderSourceBigValue n xj.1))=0 then 1 else 0
    | _ => 0)


theorem older_packed_literal_fortet_batch_exact {n m : Nat} (x y z : OlderPackedRawSlot n m) :
    olderPackedLiteralFortetBatch x y z=olderPackedEmittedFortetBatch x y z := by
  simp only [olderPackedLiteralFortetBatch,olderPackedEmittedFortetBatch,older_packed_literal_fortet_exact]

theorem older_packed_literal_mccormick_batch_exact {n m : Nat} (C : Int) (c s z : OlderPackedRawSlot n m) :
    olderPackedLiteralMcCormickBatch C c s z=olderPackedEmittedMcCormickBatch C c s z := by
  simp only [olderPackedLiteralMcCormickBatch,olderPackedEmittedMcCormickBatch,older_packed_literal_mccormick_exact]

theorem older_packed_literal_pair_batch_exact {n m : Nat} (C : Int) (x : Assignment n) (p : OlderJointPair m) :
    olderPackedLiteralPairBatch C x p=olderPackedEmittedPairBatch C x p := by
  simp only [olderPackedLiteralPairBatch,olderPackedEmittedPairBatch,
    older_packed_literal_fortet_batch_exact,older_packed_literal_mccormick_batch_exact]

theorem older_packed_literal_products_at_exact {n m : Nat} (C : Int) (x : Assignment n) :
    olderPackedLiteralProductsAt (m:=m) C x=olderPackedEmittedProductsAt (m:=m) C x := by
  have hp : olderPackedLiteralPairBatch (m:=m) C x=olderPackedEmittedPairBatch (m:=m) C x :=
    funext (older_packed_literal_pair_batch_exact (m:=m) C x)
  simp only [olderPackedLiteralProductsAt,olderPackedEmittedProductsAt,
    older_packed_literal_mccormick_batch_exact,hp]

theorem older_packed_literal_zero_choice_exact {n m : Nat} (f : Assignment n → Bool) :
    olderPackedLiteralZeroChoiceEq (m:=m) f=olderPackedEmittedZeroChoiceEq (m:=m) f := by
  simp only [olderPackedLiteralZeroChoiceEq,olderPackedEmittedZeroChoiceEq,older_packed_literal_table_selector_exact]

theorem older_packed_literal_default_eq_exact {n m : Nat} (f : Assignment n → Bool) :
    olderPackedLiteralDefaultEq (m:=m) f=olderPackedEmittedDefaultEq (m:=m) f := by
  simp only [olderPackedLiteralDefaultEq,olderPackedEmittedDefaultEq,older_packed_literal_zero_choice_exact]

theorem older_packed_literal_default_le_exact {n m : Nat} (C : Int) (f : Assignment n → Bool) :
    olderPackedLiteralDefaultLe (m:=m) C f=olderPackedEmittedDefaultLe (m:=m) C f := by
  simp only [olderPackedLiteralDefaultLe,olderPackedEmittedDefaultLe,older_packed_literal_products_at_exact]

theorem older_packed_literal_default_bounds_exact (n m : Nat) (C : Int) :
    olderPackedLiteralDefaultBounds n m C=olderPackedEmittedDefaultBounds n m C := rfl

theorem older_packed_literal_default_objective_exact {n m : Nat} (f : Assignment n → Bool) :
    olderPackedLiteralDefaultObjective (m:=m) f=olderPackedEmittedDefaultObjective (m:=m) f := rfl

noncomputable def olderPackedLiteralFeasible {n m : Nat} (C : Int) (f : Assignment n → Bool)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) : Prop :=
  (∀ i : Fin (olderPackedLiteralDefaultBounds n m C).length,
    ((olderPackedLiteralDefaultBounds n m C).get i).1≤(List.ofFn v).get
      (i.cast (by simp [older_packed_literal_default_bounds_exact,older_packed_emitted_bounds_length])) ∧
    (List.ofFn v).get (i.cast (by simp [older_packed_literal_default_bounds_exact,older_packed_emitted_bounds_length]))≤
      ((olderPackedLiteralDefaultBounds n m C).get i).2) ∧
  olderPackedEmittedAllEq (olderPackedLiteralDefaultEq (m:=m) f) v ∧
  olderPackedEmittedAllLe (olderPackedLiteralDefaultLe (m:=m) C f) v

theorem older_packed_literal_program_exact {n m : Nat} (C : Int) (f : Assignment n → Bool)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedLiteralFeasible C f v ↔ olderPackedRawIntegerProgram C f v := by
  rw [← older_packed_emitted_default_program_exact C f v]
  simp only [olderPackedLiteralFeasible,olderPackedEmittedDefaultFeasible,
    older_packed_literal_default_bounds_exact,older_packed_literal_default_eq_exact,older_packed_literal_default_le_exact]

theorem older_packed_literal_encoding {n m : Nat} (C : Int) (f : Assignment n → Bool) :
    (∃ v : Fin (olderPackedPhysicalWidths n m).sum → Int,olderPackedLiteralFeasible C f v) ↔
      ∃ q : Quadratic (n+m),OlderSynthesisCoefficientBox C q ∧
        Encodes (fun x s=>q.eval (olderSynthesisJoin x s)) (fun x=>f x=true) := by
  simp only [older_packed_literal_program_exact]
  exact older_packed_raw_integer_program_encoding C f

theorem older_packed_literal_objective_zero {n m : Nat} (C : Int) (f : Assignment n → Bool)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) (hv : olderPackedLiteralFeasible C f v) :
    olderPackedListDot (olderPackedLiteralDefaultObjective (m:=m) f) (List.ofFn v)=0 := by
  rw [older_packed_literal_default_objective_exact]
  exact older_packed_emitted_zero_choice_objective f v ((older_packed_literal_program_exact C f v).mp hv).2.2.2

end CryptoQUBO
