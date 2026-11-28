module
public import CryptoQUBO.CurrentCnfCommonCoupledTrace
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCommonTraceInventory (used : List String) (start count : Nat) : Finset String :=
  insert "" (used.toFinset ∪ (cnfCommonAllocationLabels used start count).toFinset)

noncomputable def cnfCommonTraceNames (used : List String) (start count : Nat) :
    Fin (cnfCommonTraceInventory used start count).card ↪o String :=
  (cnfCommonTraceInventory used start count).orderEmbOfFin rfl

theorem current_cnf_common_trace_inventory_covers (used : List String) (start count : Nat)
    (name : String) (hm : name∈cnfCommonTraceInventory used start count) :
    ∃ i,cnfCommonTraceNames used start count i=name := by
  have hr : name∈Set.range (cnfCommonTraceNames used start count) := by
    simpa only [cnfCommonTraceNames,Finset.range_orderEmbOfFin,Finset.mem_coe] using hm
  exact hr

noncomputable def cnfCommonTraceIndex (used : List String) (start count : Nat) (name : String) :
    Fin (cnfCommonTraceInventory used start count).card :=
  if h : name∈cnfCommonTraceInventory used start count then
    Classical.choose (current_cnf_common_trace_inventory_covers used start count name h)
  else Classical.choose (current_cnf_common_trace_inventory_covers used start count ""
    (Finset.mem_insert_self _ _))

theorem current_cnf_common_trace_index_spec (used : List String) (start count : Nat)
    (name : String) (hm : name∈cnfCommonTraceInventory used start count) :
    cnfCommonTraceNames used start count (cnfCommonTraceIndex used start count name)=name := by
  simp only [cnfCommonTraceIndex,dite_eq_left hm]
  exact Classical.choose_spec (current_cnf_common_trace_inventory_covers used start count name hm)

theorem current_cnf_common_trace_index_used (used : List String) (start count : Nat)
    (name : String) (hm : name∈used) :
    cnfCommonTraceNames used start count (cnfCommonTraceIndex used start count name)=name := by
  apply current_cnf_common_trace_index_spec
  simp [cnfCommonTraceInventory,hm]

theorem current_cnf_common_trace_index_aux (used : List String) (start count : Nat) (j : Fin count) :
    let label := pesFreshAuxLabels used (fun k : Fin count => "s" ++ toString (start+k.val)) j
    cnfCommonTraceNames used start count (cnfCommonTraceIndex used start count label)=label := by
  intro label
  apply current_cnf_common_trace_index_spec
  have hm : label∈cnfCommonAllocationLabels used start count := by
    dsimp only [label]
    rw [←current_cnf_common_allocation_labels_at used start count j]
    exact List.get_mem _ _
  simp [cnfCommonTraceInventory,hm]

theorem current_cnf_common_trace_index_varmap (used : List String) (start count : Nat)
    (vm : Nat → Option String) (hv : ∀ key name,vm key=some name → name∈used) (key : Nat) :
    cnfCommonTraceNames used start count
      (cnfCommonTraceIndex used start count ((vm key).getD ""))=(vm key).getD "" := by
  apply current_cnf_common_trace_index_spec
  cases he : vm key with
  | none => simp [cnfCommonTraceInventory,he]
  | some name => simp [cnfCommonTraceInventory,he,hv key name he]

end CryptoQUBO
