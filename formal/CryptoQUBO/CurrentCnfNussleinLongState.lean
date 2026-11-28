module
public import CryptoQUBO.CurrentCnfNussleinLongMetadata
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNussleinLongPrefixMap (base start : Nat) (vm : Nat → Option String)
    (used : List String) (count k : Nat) : Nat → Option String :=
  cnfCommonAllocationVarMap base start vm ((cnfNussleinLongLabels used start count).take k)

theorem current_cnf_nusslein_long_prefix_inputs {n : Nat} (base start : Nat)
    (vm : Nat → Option String) (used : List String) (count k : Nat) (keys : Fin n → Nat)
    (hb : ∀ i,keys i≤base+start) :
    (fun i => (cnfNussleinLongPrefixMap base start vm used count k (keys i)).getD "")=
      (fun i => (vm (keys i)).getD "") := by
  funext i
  rw [cnfNussleinLongPrefixMap,current_cnf_common_allocation_varmap_below]
  unfold cnfCommonAllocationKey
  have h := hb i
  omega

-- Metadata reads occur after the current numeric-map write, at phase j+1.
def cnfNussleinLongDynamicWrites {n : Nat} (base start : Nat) (vm : Nat → Option String)
    (used : List String) (flags : Assignment n) (keys : Fin n → Nat) :
    List (String × (List String × Nat × Nat)) :=
  List.ofFn (fun j : Fin (cnfNussleinLongWidth n) =>
    (cnfNussleinLongAux used start (cnfNussleinLongWidth n) j,
      cnfNussleinLongMetadataValue flags
        (fun i => (cnfNussleinLongPrefixMap base start vm used (cnfNussleinLongWidth n) (j.val+1) (keys i)).getD "") j))

theorem current_cnf_nusslein_long_dynamic_writes_snapshot {n : Nat} (base start : Nat)
    (vm : Nat → Option String) (used : List String) (flags : Assignment n) (keys : Fin n → Nat)
    (hb : ∀ i,keys i≤base+start) :
    cnfNussleinLongDynamicWrites base start vm used flags keys=
      cnfNussleinLongMetadataWrites flags (fun i => (vm (keys i)).getD "")
        (cnfNussleinLongAux used start (cnfNussleinLongWidth n)) := by
  unfold cnfNussleinLongDynamicWrites cnfNussleinLongMetadataWrites
  congr 1
  funext j
  rw [current_cnf_nusslein_long_prefix_inputs base start vm used _ _ keys hb]

-- Five actual state fields: counter, shared reserved names, numeric map,
-- returned NARYFUNC metadata, and sparse coefficients/offset.
def CnfNussleinLongState : Type := Nat × List String × (Nat → Option String) ×
  (String → Option (List String × Nat × Nat)) × PesNamedSparseState String

def cnfNussleinLongStateStep {n : Nat} (base : Nat) (flags : Assignment n)
    (keys : Fin n → Nat) (initial : CnfNussleinLongState) : CnfNussleinLongState :=
  let h := cnfNussleinLongWidth n
  let labels := cnfNussleinLongLabels initial.2.1 initial.1 h
  let vm := cnfCommonAllocationVarMap base initial.1 initial.2.2.1 labels
  (initial.1+h,labels.reverse++initial.2.1,vm,
    cnfNussleinLongMetadataRun
      (cnfNussleinLongDynamicWrites base initial.1 initial.2.2.1 initial.2.1 flags keys) initial.2.2.2.1,
    cnfNussleinLongPhysicalRun flags (fun i => (vm (keys i)).getD "")
      (cnfNussleinLongAux initial.2.1 initial.1 h) initial.2.2.2.2)

theorem current_cnf_nusslein_long_state_snapshot {n : Nat} (base : Nat) (flags : Assignment n)
    (keys : Fin n → Nat) (initial : CnfNussleinLongState)
    (hb : ∀ i,keys i≤base+initial.1) :
    cnfNussleinLongStateStep base flags keys initial=
      (initial.1+cnfNussleinLongWidth n,
        (cnfNussleinLongLabels initial.2.1 initial.1 (cnfNussleinLongWidth n)).reverse++initial.2.1,
        cnfCommonAllocationVarMap base initial.1 initial.2.2.1
          (cnfNussleinLongLabels initial.2.1 initial.1 (cnfNussleinLongWidth n)),
        cnfNussleinLongMetadataRun (cnfNussleinLongMetadataWrites flags
          (fun i => (initial.2.2.1 (keys i)).getD "")
          (cnfNussleinLongAux initial.2.1 initial.1 (cnfNussleinLongWidth n))) initial.2.2.2.1,
        cnfNussleinLongPhysicalRun flags (fun i => (initial.2.2.1 (keys i)).getD "")
          (cnfNussleinLongAux initial.2.1 initial.1 (cnfNussleinLongWidth n)) initial.2.2.2.2) := by
  unfold cnfNussleinLongStateStep
  rw [current_cnf_nusslein_long_dynamic_writes_snapshot base initial.1 initial.2.2.1 initial.2.1 flags keys hb]
  have he := current_cnf_nusslein_long_prefix_inputs base initial.1 initial.2.2.1 initial.2.1
    (cnfNussleinLongWidth n) (cnfNussleinLongWidth n) keys hb
  have ht : (cnfNussleinLongLabels initial.2.1 initial.1 (cnfNussleinLongWidth n)).take (cnfNussleinLongWidth n)=
      cnfNussleinLongLabels initial.2.1 initial.1 (cnfNussleinLongWidth n) := by
    apply List.take_of_length_le
    rw [current_cnf_nusslein_long_labels_length]
  simp only [cnfNussleinLongPrefixMap,ht] at he
  dsimp only
  rw [he]

theorem current_cnf_nusslein_long_state_numeric {n : Nat} (base : Nat) (flags : Assignment n)
    (keys : Fin n → Nat) (initial : CnfNussleinLongState) (j : Fin (cnfNussleinLongWidth n)) :
    (cnfNussleinLongStateStep base flags keys initial).2.2.1 (base+initial.1+1+j.val)=
      some (cnfNussleinLongAux initial.2.1 initial.1 (cnfNussleinLongWidth n) j) :=
  current_cnf_nusslein_long_varmap_lookup _ _ _ _ _ _

theorem current_cnf_nusslein_long_state_metadata {n : Nat} (base : Nat) (flags : Assignment n)
    (keys : Fin n → Nat) (initial : CnfNussleinLongState)
    (hb : ∀ i,keys i≤base+initial.1) (j : Fin (cnfNussleinLongWidth n)) :
    (cnfNussleinLongStateStep base flags keys initial).2.2.2.1
      (cnfNussleinLongAux initial.2.1 initial.1 (cnfNussleinLongWidth n) j)=
        some (cnfNussleinLongMetadataValue flags (fun i => (initial.2.2.1 (keys i)).getD "") j) := by
  rw [current_cnf_nusslein_long_state_snapshot base flags keys initial hb]
  exact current_cnf_nusslein_long_allocated_metadata _ _ _ _ _ _

end CryptoQUBO
