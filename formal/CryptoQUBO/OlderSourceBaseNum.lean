module
public import CryptoQUBO.OlderPackedSourceRanks
public import Mathlib.Data.Nat.Bitwise
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open Classical

def olderSourceTruthWord : List Bool → Nat
  | [] => 0
  | b::l => natBit b+2*olderSourceTruthWord l

theorem older_source_nat_bit_lt_two (b : Bool) : natBit b<2 := by
  cases b <;> simp [natBit]

theorem older_source_truth_word_bound (l : List Bool) : olderSourceTruthWord l<2^l.length := by
  induction l with
  | nil => simp [olderSourceTruthWord]
  | cons b l ih =>
    have hb := older_source_nat_bit_lt_two b
    simp only [olderSourceTruthWord,List.length_cons,Nat.pow_succ]
    omega

theorem older_source_indexed_truth_sum (k : Nat) (l : List Bool) :
    ((olderSourceIndexedFrom k l).map (fun p=>natBit p.2*2^p.1)).sum=2^k*olderSourceTruthWord l := by
  induction l generalizing k with
  | nil => simp [olderSourceIndexedFrom,olderSourceTruthWord]
  | cons b l ih =>
    simp only [olderSourceIndexedFrom,List.map_cons,List.sum_cons,ih,olderSourceTruthWord,Nat.pow_succ]
    ring

theorem older_source_truth_word_bit (l : List Bool) (i : Fin l.length) :
    (olderSourceTruthWord l).testBit i.val=l.get i := by
  induction l with
  | nil => exact Fin.elim0 i
  | cons b l ih =>
    refine Fin.cases ?_ ?_ i
    · cases b <;> simp [olderSourceTruthWord,natBit]
    · intro j
      have h := Nat.testBit_two_pow_mul_add (olderSourceTruthWord l)
        (i:=1) (older_source_nat_bit_lt_two b) (j.val+1)
      simpa [olderSourceTruthWord,Nat.add_comm,ih j] using h

def olderSourceBaseNum {n : Nat} (f : Assignment n → Bool) : Nat :=
  ((olderSourceIndexedFrom 0 (olderSourceAssignments n)).map (fun p=>natBit (f p.2)*2^p.1)).sum

theorem older_source_indexed_map {α β : Type} (k : Nat) (l : List α) (f : α → β) :
    (olderSourceIndexedFrom k l).map (fun p=>(p.1,f p.2))=olderSourceIndexedFrom k (l.map f) := by
  induction l generalizing k <;> simp_all [olderSourceIndexedFrom]

theorem older_source_basenum_truth_word {n : Nat} (f : Assignment n → Bool) :
    olderSourceBaseNum f=olderSourceTruthWord ((olderSourceAssignments n).map f) := by
  have h := older_source_indexed_truth_sum 0 ((olderSourceAssignments n).map f)
  rw [← older_source_indexed_map] at h
  simpa [olderSourceBaseNum,List.map_map,Function.comp_def] using h

theorem older_source_basenum_bound {n : Nat} (f : Assignment n → Bool) :
    olderSourceBaseNum f<2^(2^n) := by
  rw [older_source_basenum_truth_word]
  simpa [older_source_assignments_length] using older_source_truth_word_bound ((olderSourceAssignments n).map f)

theorem older_source_basenum_bit_at_rank {n : Nat} (f : Assignment n → Bool)
    (i : Fin (olderSourceAssignments n).length) :
    (olderSourceBaseNum f).testBit i.val=f (olderSourceAssignmentEquiv n i) := by
  rw [older_source_basenum_truth_word]
  have h := older_source_truth_word_bit ((olderSourceAssignments n).map f) (i.cast (List.length_map f).symm)
  simpa [olderSourceAssignmentEquiv,olderSourceListEquiv] using h

theorem older_source_basenum_bit_at_assignment {n : Nat} (f : Assignment n → Bool) (x : Assignment n) :
    (olderSourceBaseNum f).testBit ((olderSourceAssignmentEquiv n).symm x).val=f x := by
  simpa using older_source_basenum_bit_at_rank f ((olderSourceAssignmentEquiv n).symm x)

theorem older_source_basenum_bit_at_big_value {n : Nat} (f : Assignment n → Bool) (x : Assignment n) :
    (olderSourceBaseNum f).testBit (olderSourceBigValue n x)=f x := by
  simpa only [older_source_assignment_rank_big_value] using older_source_basenum_bit_at_assignment f x

theorem older_source_basenum_bit_mask {n : Nat} (f : Assignment n → Bool) (x : Assignment n) :
    olderSourceBaseNum f &&& 2^(olderSourceBigValue n x)=natBit (f x)*2^(olderSourceBigValue n x) := by
  rw [Nat.and_two_pow,older_source_basenum_bit_at_big_value]
  cases f x <;> rfl

theorem older_source_basenum_unsatisfied_mask {n : Nat} (f : Assignment n → Bool) (x : Assignment n) :
    (olderSourceBaseNum f &&& (1 <<< olderSourceBigValue n x))=0 ↔ f x=false := by
  rw [Nat.shiftLeft_eq,one_mul,older_source_basenum_bit_mask]
  cases f x <;> simp [natBit]

end CryptoQUBO
