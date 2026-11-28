module
public import CryptoQUBO.OlderSourceBaseNum
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped BigOperators

noncomputable def olderPackedRawIndex {n m : Nat} (s : OlderPackedRawSlot n m) :
    Fin (olderPackedPhysicalWidths n m).sum := (olderPackedRawEquiv n m).symm s

theorem older_packed_raw_index_rank {n m : Nat} (s : OlderPackedRawSlot n m) :
    (olderPackedRawIndex s).val=olderPackedRawRank s := rfl

def olderPackedNumericSelector (N k : Nat) : List Int :=
  List.ofFn (fun i : Fin N=>if i.val=k then 1 else 0)

theorem older_packed_numeric_selector_basis {N : Nat} (k : Fin N) :
    olderPackedNumericSelector N k.val=List.ofFn (olderPackedBasis k) := by
  apply congrArg List.ofFn
  funext i
  simp [olderPackedBasis,Fin.ext_iff]

theorem older_packed_numeric_selector_dot {N : Nat} (k : Fin N) (v : Fin N → Int) :
    olderPackedListDot (olderPackedNumericSelector N k.val) (List.ofFn v)=v k := by
  rw [older_packed_numeric_selector_basis,older_packed_array_dot_list,older_packed_array_dot_basis]

noncomputable def olderPackedEmittedFortet {n m : Nat} (x y z : OlderPackedRawSlot n m) :
    Fin 3 → List Int := fun r=>List.ofFn
      (olderPackedFortetRow (olderPackedRawIndex x) (olderPackedRawIndex y) (olderPackedRawIndex z) r)

noncomputable def olderPackedEmittedMcCormick {n m : Nat} (C : Int) (c s z : OlderPackedRawSlot n m) :
    Fin 4 → List Int := fun r=>List.ofFn
      (olderPackedMcCormickRow C (olderPackedRawIndex c) (olderPackedRawIndex s) (olderPackedRawIndex z) r)

theorem older_packed_emitted_fortet_length {n m : Nat} (x y z : OlderPackedRawSlot n m) (r : Fin 3) :
    (olderPackedEmittedFortet x y z r).length=(olderPackedPhysicalWidths n m).sum := by
  simp [olderPackedEmittedFortet]

theorem older_packed_emitted_mccormick_length {n m : Nat} (C : Int)
    (c s z : OlderPackedRawSlot n m) (r : Fin 4) :
    (olderPackedEmittedMcCormick C c s z r).length=(olderPackedPhysicalWidths n m).sum := by
  simp [olderPackedEmittedMcCormick]

theorem older_packed_emitted_fortet_dot {n m : Nat} (x y z : OlderPackedRawSlot n m)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) (r : Fin 3) :
    olderPackedListDot (olderPackedEmittedFortet x y z r) (List.ofFn v)=
      (![olderPackedRawUnpack v z-olderPackedRawUnpack v x,
         olderPackedRawUnpack v z-olderPackedRawUnpack v y,
         olderPackedRawUnpack v x+olderPackedRawUnpack v y-olderPackedRawUnpack v z] : Fin 3 → Int) r := by
  rw [olderPackedEmittedFortet,older_packed_array_dot_list,older_packed_fortet_row_dot]
  rfl

theorem older_packed_emitted_mccormick_dot {n m : Nat} (C : Int) (c s z : OlderPackedRawSlot n m)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) (r : Fin 4) :
    olderPackedListDot (olderPackedEmittedMcCormick C c s z r) (List.ofFn v)=
      (![-olderPackedRawUnpack v z-C*olderPackedRawUnpack v s,
         -olderPackedRawUnpack v z+C*olderPackedRawUnpack v s+olderPackedRawUnpack v c,
         olderPackedRawUnpack v z-C*olderPackedRawUnpack v s,
         olderPackedRawUnpack v z+C*olderPackedRawUnpack v s-olderPackedRawUnpack v c] : Fin 4 → Int) r := by
  rw [olderPackedEmittedMcCormick,older_packed_array_dot_list,older_packed_mccormick_row_dot]
  rfl

theorem older_packed_emitted_fortet_relation {n m : Nat} (x y z : OlderPackedRawSlot n m)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    (∀ r : Fin 3,olderPackedListDot (olderPackedEmittedFortet x y z r) (List.ofFn v)≤(![0,0,1] : Fin 3 → Int) r) ↔
      (olderPackedRawUnpack v z≤olderPackedRawUnpack v x ∧
       olderPackedRawUnpack v z≤olderPackedRawUnpack v y ∧
       olderPackedRawUnpack v x+olderPackedRawUnpack v y-1≤olderPackedRawUnpack v z) := by
  simp only [older_packed_emitted_fortet_dot,Fin.forall_fin_succ,Fin.forall_fin_zero]
  simp
  omega

theorem older_packed_emitted_mccormick_relation {n m : Nat} (C : Int) (c s z : OlderPackedRawSlot n m)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    (∀ r : Fin 4,olderPackedListDot (olderPackedEmittedMcCormick C c s z r) (List.ofFn v)≤(![0,C,0,C] : Fin 4 → Int) r) ↔
      olderPackedRawMcCormick C (olderPackedRawUnpack v c) (olderPackedRawUnpack v s) (olderPackedRawUnpack v z) := by
  simp only [older_packed_emitted_mccormick_dot,Fin.forall_fin_succ,Fin.forall_fin_zero]
  simp [olderPackedRawMcCormick]

abbrev olderPackedTableSlot {n m : Nat} (x : Assignment n) (j : Fin m) : OlderPackedRawSlot n m := .inr (.inl (x,j))
abbrev olderPackedConjunctionSlot {n m : Nat} (x : Assignment n) (p : OlderJointPair m) : OlderPackedRawSlot n m := .inr (.inr (.inl (x,p)))
abbrev olderPackedCrossSlot {n m : Nat} (p : OlderPackedActive n) (j : Fin m) : OlderPackedRawSlot n m := .inr (.inr (.inr (.inl (p,j))))
abbrev olderPackedLinearSlot {n m : Nat} (x : Assignment n) (j : Fin m) : OlderPackedRawSlot n m := .inr (.inr (.inr (.inr (.inl (x,j)))))
abbrev olderPackedPairSlot {n m : Nat} (x : Assignment n) (p : OlderJointPair m) : OlderPackedRawSlot n m := .inr (.inr (.inr (.inr (.inr (.inl (x,p))))))
abbrev olderPackedExtraSlot {n m : Nat} (x : Assignment n) (p : OlderJointPair m) (side : Fin 2) : OlderPackedRawSlot n m := .inr (.inr (.inr (.inr (.inr (.inr (.inl ((x,p),side)))))))
abbrev olderPackedMixedCoefficientSlot {n m : Nat} (j : Fin m) (i : Fin n) : OlderPackedRawSlot n m := .inl (.inr (.inr (.inl (j,i))))
abbrev olderPackedLinearCoefficientSlot {n m : Nat} (j : Fin m) : OlderPackedRawSlot n m := .inl (.inr (.inr (.inr (.inl j))))
abbrev olderPackedPairCoefficientSlot {n m : Nat} (p : OlderJointPair m) : OlderPackedRawSlot n m := .inl (.inr (.inr (.inr (.inr (.inl p)))))

noncomputable def olderPackedEmittedProductRows {n m : Nat} (C : Int)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) : Prop :=
  (∀ (x : Assignment n) (p : OlderJointPair m) (r : Fin 3),olderPackedListDot
    (olderPackedEmittedFortet (olderPackedTableSlot x p.1.1) (olderPackedTableSlot x p.1.2) (olderPackedConjunctionSlot x p) r)
    (List.ofFn v)≤(![0,0,1] : Fin 3 → Int) r) ∧
  (∀ (p : OlderPackedActive n) (j : Fin m) (r : Fin 4),olderPackedListDot
    (olderPackedEmittedMcCormick C (olderPackedMixedCoefficientSlot j p.1.2) (olderPackedTableSlot p.1.1 j) (olderPackedCrossSlot p j) r)
    (List.ofFn v)≤(![0,C,0,C] : Fin 4 → Int) r) ∧
  (∀ (x : Assignment n) (j : Fin m) (r : Fin 4),olderPackedListDot
    (olderPackedEmittedMcCormick C (olderPackedLinearCoefficientSlot j) (olderPackedTableSlot x j) (olderPackedLinearSlot x j) r)
    (List.ofFn v)≤(![0,C,0,C] : Fin 4 → Int) r) ∧
  (∀ (x : Assignment n) (p : OlderJointPair m) (r : Fin 4),olderPackedListDot
    (olderPackedEmittedMcCormick C (olderPackedPairCoefficientSlot p) (olderPackedConjunctionSlot x p) (olderPackedPairSlot x p) r)
    (List.ofFn v)≤(![0,C,0,C] : Fin 4 → Int) r) ∧
  (∀ (x : Assignment n) (p : OlderJointPair m) (r : Fin 4),olderPackedListDot
    (olderPackedEmittedMcCormick C (olderPackedPairCoefficientSlot p) (olderPackedTableSlot x p.1.1) (olderPackedExtraSlot x p 0) r)
    (List.ofFn v)≤(![0,C,0,C] : Fin 4 → Int) r) ∧
  (∀ (x : Assignment n) (p : OlderJointPair m) (r : Fin 4),olderPackedListDot
    (olderPackedEmittedMcCormick C (olderPackedPairCoefficientSlot p) (olderPackedTableSlot x p.1.2) (olderPackedExtraSlot x p 1) r)
    (List.ofFn v)≤(![0,C,0,C] : Fin 4 → Int) r)

theorem older_packed_emitted_product_rows_exact {n m : Nat} (C : Int)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedEmittedProductRows C v ↔ olderPackedRawProductRows C (olderPackedRawUnpack v) := by
  simp only [olderPackedEmittedProductRows,olderPackedRawProductRows,
    older_packed_emitted_fortet_relation,older_packed_emitted_mccormick_relation,
    olderPackedRawConjunction,olderPackedRawTable,olderPackedRawCross,
    olderPackedRawLinear,olderPackedRawPair,olderPackedRawExtra]


theorem older_packed_fortet_literal_full {a b c : Nat} (x y : Fin b) (z : Fin c) (r : Fin 3) :
    olderPackedFortetLiteral (a:=a) x y z r=List.ofFn
      (olderPackedFortetRow ((x.natAdd a).castAdd c) ((y.natAdd a).castAdd c) (z.natAdd (a+b)) r) := by
  fin_cases r <;> rw [List.ofFn_add,List.ofFn_add]
  all_goals simp only [olderPackedFortetLiteral,olderPackedFortetRow,olderPackedBasis,
    Fin.ext_iff,Fin.val_castLE,Fin.val_castAdd,Fin.val_natAdd]
  all_goals have hx := x.isLt
  all_goals have hy := y.isLt
  all_goals have hz := z.isLt
  all_goals congr 1
  all_goals try congr 1
  all_goals try rw [← List.ofFn_const]
  all_goals try apply congrArg List.ofFn
  all_goals funext i
  all_goals try simp only [olderPackedBasis,Fin.ext_iff]
  all_goals have hi := i.isLt
  all_goals split_ifs <;> omega


theorem older_packed_mccormick_literal_full {a b c : Nat} (C : Int) (k : Fin a) (s : Fin b)
    (z : Fin c) (r : Fin 4) :
    olderPackedMcCormickLiteral C k s z r=List.ofFn
      (olderPackedMcCormickRow C ((k.castAdd b).castAdd c) ((s.natAdd a).castAdd c) (z.natAdd (a+b)) r) := by
  fin_cases r <;> rw [List.ofFn_add,List.ofFn_add]
  all_goals simp only [olderPackedMcCormickLiteral,olderPackedMcCormickRow,olderPackedBasis,
    Fin.ext_iff,Fin.val_castLE,Fin.val_castAdd,Fin.val_natAdd]
  all_goals have hk := k.isLt
  all_goals have hs := s.isLt
  all_goals have hz := z.isLt
  all_goals congr 1
  all_goals try congr 1
  all_goals try rw [← List.ofFn_const]
  all_goals try apply congrArg List.ofFn
  all_goals funext i
  all_goals try simp only [olderPackedBasis,Fin.ext_iff]
  all_goals have hi := i.isLt
  all_goals split_ifs <;> omega


def olderPackedNumericFortet (N x y z : Nat) (r : Fin 3) : List Int :=
  List.ofFn (fun i : Fin N=>
    (![(if i.val=z then 1 else 0)-(if i.val=x then 1 else 0),
       (if i.val=z then 1 else 0)-(if i.val=y then 1 else 0),
       (if i.val=x then 1 else 0)+(if i.val=y then 1 else 0)-(if i.val=z then 1 else 0)] : Fin 3 → Int) r)

def olderPackedNumericMcCormick (N : Nat) (C : Int) (c s z : Nat) (r : Fin 4) : List Int :=
  List.ofFn (fun i : Fin N=>
    (![-(if i.val=z then 1 else 0)-C*(if i.val=s then 1 else 0),
       -(if i.val=z then 1 else 0)+C*(if i.val=s then 1 else 0)+(if i.val=c then 1 else 0),
       (if i.val=z then 1 else 0)-C*(if i.val=s then 1 else 0),
       (if i.val=z then 1 else 0)+C*(if i.val=s then 1 else 0)-(if i.val=c then 1 else 0)] : Fin 4 → Int) r)

theorem older_packed_numeric_fortet_full {N : Nat} (x y z : Fin N) (r : Fin 3) :
    olderPackedNumericFortet N x.val y.val z.val r=List.ofFn (olderPackedFortetRow x y z r) := by
  fin_cases r <;> apply congrArg List.ofFn <;> funext i
  all_goals dsimp [olderPackedFortetRow,olderPackedBasis]
  all_goals simp only [Fin.ext_iff]
  all_goals ring

theorem older_packed_numeric_mccormick_full {N : Nat} (C : Int) (c s z : Fin N) (r : Fin 4) :
    olderPackedNumericMcCormick N C c.val s.val z.val r=List.ofFn (olderPackedMcCormickRow C c s z r) := by
  fin_cases r <;> apply congrArg List.ofFn <;> funext i
  all_goals dsimp [olderPackedMcCormickRow,olderPackedBasis]
  all_goals simp only [Fin.ext_iff]
  all_goals ring

theorem older_packed_numeric_fortet_segmented {a b c : Nat} (x y : Fin b) (z : Fin c) (r : Fin 3) :
    olderPackedNumericFortet (a+b+c) (a+x.val) (a+y.val) (a+b+z.val) r=
      olderPackedFortetLiteral (a:=a) x y z r := by
  rw [older_packed_fortet_literal_full (a:=a) x y z r]
  exact older_packed_numeric_fortet_full ((x.natAdd a).castAdd c) ((y.natAdd a).castAdd c) (z.natAdd (a+b)) r

theorem older_packed_numeric_mccormick_segmented {a b c : Nat} (C : Int) (k : Fin a) (s : Fin b)
    (z : Fin c) (r : Fin 4) :
    olderPackedNumericMcCormick (a+b+c) C k.val (a+s.val) (a+b+z.val) r=
      olderPackedMcCormickLiteral C k s z r := by
  rw [older_packed_mccormick_literal_full C k s z r]
  exact older_packed_numeric_mccormick_full C ((k.castAdd b).castAdd c) ((s.natAdd a).castAdd c) (z.natAdd (a+b)) r

theorem older_packed_emitted_fortet_numeric {n m : Nat} (x y z : OlderPackedRawSlot n m) (r : Fin 3) :
    olderPackedEmittedFortet x y z r=olderPackedNumericFortet (olderPackedPhysicalWidths n m).sum
      (olderPackedRawRank x) (olderPackedRawRank y) (olderPackedRawRank z) r :=
  (older_packed_numeric_fortet_full (olderPackedRawIndex x) (olderPackedRawIndex y) (olderPackedRawIndex z) r).symm

theorem older_packed_emitted_mccormick_numeric {n m : Nat} (C : Int) (c s z : OlderPackedRawSlot n m) (r : Fin 4) :
    olderPackedEmittedMcCormick C c s z r=olderPackedNumericMcCormick (olderPackedPhysicalWidths n m).sum C
      (olderPackedRawRank c) (olderPackedRawRank s) (olderPackedRawRank z) r :=
  (older_packed_numeric_mccormick_full C (olderPackedRawIndex c) (olderPackedRawIndex s) (olderPackedRawIndex z) r).symm

theorem older_packed_source_fortet_dimension (n m : Nat) :
    (olderPackedPhysicalWidths n m).sum=olderSynthesisSlotCount (n+m)+1+2^n*m+
      (2^n*m.choose 2+olderSourceProductWidth n m) := by
  simp only [olderPackedPhysicalWidths,List.sum_cons,List.sum_nil,olderSourceProductWidth,olderPackedBundleCorrected]
  ring

theorem older_packed_source_mccormick_dimension (n m : Nat) :
    (olderPackedPhysicalWidths n m).sum=olderSynthesisSlotCount (n+m)+1+
      (2^n*m+2^n*m.choose 2)+olderSourceProductWidth n m := by
  simp only [olderPackedPhysicalWidths,List.sum_cons,List.sum_nil,olderSourceProductWidth,olderPackedBundleCorrected]
  ring

end CryptoQUBO
