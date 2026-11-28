module
public import CryptoQUBO.CurrentCnfCommonFinderFamily
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCommonSourceCandidates (start count : Nat) : List String :=
  List.ofFn (fun j : Fin count => "s" ++ toString (start+j.val))

def cnfCommonAllocationLabels (used : List String) (start : Nat) : Nat → List String
  | 0 => []
  | count+1 =>
      let name := pesFreshName used ("s" ++ toString start)
      name :: cnfCommonAllocationLabels (name::used) (start+1) count

def cnfCommonReturnedCounter (start : Nat) : Nat → Nat
  | 0 => start
  | count+1 => cnfCommonReturnedCounter (start+1) count

def cnfCommonAllocationKey (base start j : Nat) : Nat := base+start+j+1

theorem current_cnf_common_source_candidates_succ (start count : Nat) :
    cnfCommonSourceCandidates start (count+1)=
      ("s" ++ toString start)::cnfCommonSourceCandidates (start+1) count := by
  simp only [cnfCommonSourceCandidates,List.ofFn_succ,Fin.val_zero,Nat.add_zero]
  congr 1
  apply congrArg List.ofFn
  funext j
  congr 2
  simp only [Fin.val_succ]
  omega

theorem current_cnf_common_allocation_labels_block (used : List String) (start count : Nat) :
    cnfCommonAllocationLabels used start count=
      pesFreshNameBlock used (cnfCommonSourceCandidates start count) := by
  induction count generalizing used start with
  | zero => simp [cnfCommonAllocationLabels,cnfCommonSourceCandidates,pesFreshNameBlock]
  | succ count ih =>
    rw [current_cnf_common_source_candidates_succ]
    simp only [cnfCommonAllocationLabels,pesFreshNameBlock]
    rw [ih]

theorem current_cnf_common_allocation_labels_length (used : List String) (start count : Nat) :
    (cnfCommonAllocationLabels used start count).length=count := by
  rw [current_cnf_common_allocation_labels_block,current_pes_fresh_block_length]
  simp [cnfCommonSourceCandidates]

theorem current_cnf_common_allocation_labels_at (used : List String) (start count : Nat)
    (j : Fin count) :
    (cnfCommonAllocationLabels used start count).get
      ⟨j.val,by rw [current_cnf_common_allocation_labels_length];exact j.isLt⟩=
      pesFreshAuxLabels used (fun k : Fin count => "s" ++ toString (start+k.val)) j := by
  simp only [pesFreshAuxLabels,List.get_eq_getElem,
    current_cnf_common_allocation_labels_block,cnfCommonSourceCandidates]

theorem current_cnf_common_returned_counter (start count : Nat) :
    cnfCommonReturnedCounter start count=start+count := by
  induction count generalizing start with
  | zero => rfl
  | succ count ih => simp only [cnfCommonReturnedCounter,ih];omega

theorem current_cnf_common_allocation_key_above (base start j : Nat) :
    base<cnfCommonAllocationKey base start j := by unfold cnfCommonAllocationKey;omega

theorem current_cnf_common_allocation_key_injective (base start : Nat) :
    Function.Injective (cnfCommonAllocationKey base start) := by
  intro i j he
  unfold cnfCommonAllocationKey at he
  omega

end CryptoQUBO
