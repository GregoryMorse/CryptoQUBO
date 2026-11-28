module
public import CryptoQUBO.CurrentCnfNussleinMetadataEvaluation
public import CryptoQUBO.CurrentCnfNussleinLongStep
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNaryTruthIndex (n : Nat) (x : Assignment n) : Nat :=
  (List.ofFn x).foldl (fun acc b => 2*acc+b.toNat) 0

theorem current_cnf_nary_truth_index_binary (n : Nat) (x : Assignment n) :
    cnfNaryTruthIndex n x=binaryValue n (fun i => x i.rev) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [cnfNaryTruthIndex,List.ofFn_succ',List.concat_eq_append,List.foldl_concat]
    change 2*cnfNaryTruthIndex n (fun i => x i.castSucc)+(x (Fin.last n)).toNat=_
    rw [ih]
    simp only [binaryValue,Fin.rev_zero,Fin.rev_succ]
    have ht (b : Bool) : b.toNat=natBit b := by cases b <;> rfl
    rw [ht]
    change 2*binaryValue n (fun i => x i.rev.castSucc)+natBit (x (Fin.last n))=
      natBit (x (Fin.last n))+2*binaryValue n (fun i => x i.rev.castSucc)
    omega

theorem current_cnf_nary_truth_index_bound (n : Nat) (x : Assignment n) :
    cnfNaryTruthIndex n x<2^n := by
  rw [current_cnf_nary_truth_index_binary]
  exact binaryValue_bound _ _

def cnfNaryTruthDecode (n index : Nat) : Assignment n := fun i => Nat.testBit index i.rev.val

theorem current_cnf_nary_truth_decode_index (n : Nat) (x : Assignment n) :
    cnfNaryTruthDecode n (cnfNaryTruthIndex n x)=x := by
  rw [current_cnf_nary_truth_index_binary]
  funext i
  have h := congrFun (covering_source_bits_binary_value n (fun j => x j.rev)) i.rev
  simpa only [cnfNaryTruthDecode,coveringSourceBits,Fin.rev_rev] using h

-- Enumerate 0..2^n-1 in the same most-significant-input-first order as product((0,1),repeat=n).
def cnfNaryTruthMask (n : Nat) (f : Assignment n → Bool) : Nat :=
  binaryValue (2^n) (fun index => f (cnfNaryTruthDecode n index.val))

theorem current_cnf_nary_truth_mask_bit (n : Nat) (f : Assignment n → Bool) (x : Assignment n) :
    Nat.testBit (cnfNaryTruthMask n f) (cnfNaryTruthIndex n x)=f x := by
  have h := congrFun (covering_source_bits_binary_value (2^n)
    (fun index => f (cnfNaryTruthDecode n index.val)))
    ⟨cnfNaryTruthIndex n x,current_cnf_nary_truth_index_bound n x⟩
  simpa only [cnfNaryTruthMask,coveringSourceBits,current_cnf_nary_truth_decode_index] using h

theorem current_cnf_nary_truth_named_index {n : Nat} (inputs : Fin n → String) (x : String → Bool) :
    cnfNaryMetadataIndex (List.ofFn inputs) x=cnfNaryTruthIndex n (x ∘ inputs) := by
  simp only [cnfNaryMetadataIndex,cnfNaryTruthIndex,←List.foldl_map,List.map_ofFn,Function.comp_def]

theorem current_cnf_nary_truth_mask_eval {n : Nat} (inputs : Fin n → String)
    (f : Assignment n → Bool) (x : String → Bool) :
    cnfNaryMetadataEval (List.ofFn inputs,0,cnfNaryTruthMask n f) x=f (x ∘ inputs) := by
  simp only [cnfNaryMetadataEval,↓reduceIte,current_cnf_nary_truth_named_index]
  have h := current_cnf_nary_truth_mask_bit n f (x ∘ inputs)
  simpa only [Nat.testBit_eq_decide_div_mod_eq] using h

theorem current_cnf_nary_truth_mask_weighted_sum (n : Nat) (f : Assignment n → Bool) :
    cnfNaryTruthMask n f=∑ i : Fin (2^n),2^i.val*natBit (f (cnfNaryTruthDecode n i.val)) := by
  exact manuscript_binary_value_weighted_sum _ _

end CryptoQUBO
