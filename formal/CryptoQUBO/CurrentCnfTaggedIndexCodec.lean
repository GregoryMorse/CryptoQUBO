module
public import CryptoQUBO.CurrentCnfNussleinIncomingAssembly
public import CryptoQUBO.ManuscriptRegisters
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped BigOperators

theorem current_cnf_tagged_source_index_binary (args : List Bool) :
    pesFunctionSourceIndex args=binaryValue args.length (fun i => args.get i.rev) := by
  rw [manuscript_binary_value_weighted_sum]
  simp only [pesFunctionSourceIndex,List.sum_ofFn,Nat.shiftLeft_eq,List.get_eq_getElem]
  apply Finset.sum_congr rfl
  intro i _
  have hi : args.length-1-i.val=i.rev.val := by rw [Fin.val_rev];omega
  simp only [hi]
  exact Nat.mul_comm _ _

theorem current_cnf_tagged_source_index_fold (args : List Bool) :
    pesFunctionSourceIndex args=args.foldl (fun acc b => 2*acc+b.toNat) 0 := by
  have h := current_cnf_nary_truth_index_binary args.length (fun i => args.get i)
  simp only [cnfNaryTruthIndex,List.ofFn_get] at h
  exact (current_cnf_tagged_source_index_binary args).trans h.symm

theorem current_cnf_tagged_nat_mask_bit (code index : Nat) :
    decide (Int.land (code : Int) ((1 : Int) <<< index)≠0)=decide ((code/2^index)%2=1) := by
  rw [Int.shiftLeft_eq']
  simp only [one_mul]
  change decide ((↑(code &&& 2^index) : Int)≠0)=_
  rw [Nat.and_two_pow,←Nat.testBit_eq_decide_div_mod_eq]
  cases h : Nat.testBit code index <;> simp [h]

theorem current_cnf_tagged_function_eval (inputs : List String) (code : Nat) (x : String → Bool) :
    pesFunctionSourceValue (code : Int) (inputs.map x)=cnfNaryMetadataEval (inputs,0,code) x := by
  rw [pesFunctionSourceValue,current_cnf_tagged_source_index_fold,current_cnf_tagged_nat_mask_bit]
  simp only [cnfNaryMetadataEval,↓reduceIte,cnfNaryMetadataIndex,List.foldl_map,Function.comp_def]
  rfl

end CryptoQUBO
