module
public import CryptoQUBO.CurrentCnfNussleinPacketStream
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNussleinHelperPackets (vm : Nat → Option String) (used : List String) (start : Nat)
    (rows : List (List Int)) : List (Fin 8 × String × String × String × String) :=
  cnfNussleinNamedPackets (fun j : Fin rows.length => cnfNussleinRowKind (rows.get j))
    (fun j => cnfNussleinRowName vm (rows.get j) 0) (fun j => cnfNussleinRowName vm (rows.get j) 1)
    (fun j => cnfNussleinRowName vm (rows.get j) 2)
    (pesFreshAuxLabels used (fun k : Fin rows.length => "s" ++ toString (start+k.val)))
    (List.finRange rows.length)

def cnfNussleinGroupPackets (vm : Nat → Option String) (used : List String) (start : Nat) :
    List (List (List Int)) → List (Fin 8 × String × String × String × String)
  | [] => []
  | rows::rest => cnfNussleinHelperPackets vm used start rows ++
      cnfNussleinGroupPackets vm ((cnfCommonAllocationLabels used start rows.length).reverse++used)
        (start+rows.length) rest

theorem current_cnf_nusslein_snapshot_group_stream (base : Nat) (vm : Nat → Option String)
    (groups : List (List (List Int))) (initial : CnfNussleinGroupState) :
    (cnfNussleinSnapshotGroupRun base vm groups initial).2.2.2.2=
      cnfNussleinPacketStreamRun (cnfNussleinGroupPackets vm initial.2.1 initial.1 groups) initial.2.2.2.2 := by
  induction groups generalizing initial with
  | nil => rfl
  | cons rows rest ih =>
    change (cnfNussleinSnapshotGroupRun base vm rest (cnfNussleinSnapshotGroupStep base vm initial rows)).2.2.2.2=_
    rw [ih,cnfNussleinGroupPackets,current_cnf_nusslein_stream_append]
    simp only [cnfNussleinSnapshotGroupStep,cnfNussleinHelperResult,current_cnf_nusslein_named_run_stream,
      cnfNussleinHelperPackets]

theorem current_cnf_nusslein_group_packets_aux (vm : Nat → Option String) (used : List String)
    (start : Nat) (groups : List (List (List Int))) :
    (cnfNussleinGroupPackets vm used start groups).map (fun packet => packet.2.2.2.2)=
      cnfCommonAllocationLabels used start (groups.map List.length).sum := by
  induction groups generalizing used start with
  | nil => rfl
  | cons rows rest ih =>
    simp only [cnfNussleinGroupPackets,List.map_append,cnfNussleinHelperPackets,
      current_cnf_nusslein_named_packets_aux,current_cnf_common_allocation_labels_ofFn,ih,
      List.map_cons,List.sum_cons,current_cnf_allocation_labels_append]

theorem current_cnf_nusslein_group_packets_length (vm : Nat → Option String) (used : List String)
    (start : Nat) (groups : List (List (List Int))) :
    (cnfNussleinGroupPackets vm used start groups).length=(groups.map List.length).sum := by
  have h := congrArg List.length (current_cnf_nusslein_group_packets_aux vm used start groups)
  simpa only [List.length_map,current_cnf_common_allocation_labels_length] using h

theorem current_cnf_nusslein_helper_packets_inputs (vm : Nat → Option String) (used : List String)
    (start : Nat) (rows : List (List Int)) :
    (cnfNussleinHelperPackets vm used start rows).map
      (fun packet => (packet.1,packet.2.1,packet.2.2.1,packet.2.2.2.1))=
      rows.map (fun row => (cnfNussleinRowKind row,cnfNussleinRowName vm row 0,
        cnfNussleinRowName vm row 1,cnfNussleinRowName vm row 2)) := by
  simp only [cnfNussleinHelperPackets,cnfNussleinNamedPackets,List.map_map,List.finRange,List.map_ofFn]
  change List.ofFn ((fun row => (cnfNussleinRowKind row,cnfNussleinRowName vm row 0,
    cnfNussleinRowName vm row 1,cnfNussleinRowName vm row 2)) ∘ rows.get)=_
  rw [←List.map_ofFn,List.ofFn_get]

theorem current_cnf_nusslein_group_packets_inputs (vm : Nat → Option String) (used : List String)
    (start : Nat) (groups : List (List (List Int))) :
    (cnfNussleinGroupPackets vm used start groups).map
      (fun packet => (packet.1,packet.2.1,packet.2.2.1,packet.2.2.2.1))=
      groups.flatten.map (fun row => (cnfNussleinRowKind row,cnfNussleinRowName vm row 0,
        cnfNussleinRowName vm row 1,cnfNussleinRowName vm row 2)) := by
  induction groups generalizing used start with
  | nil => rfl
  | cons rows rest ih =>
    simp only [cnfNussleinGroupPackets,List.map_append,current_cnf_nusslein_helper_packets_inputs,ih,
      List.flatten_cons,List.map_append]

theorem current_cnf_nusslein_dynamic_group_stream (base : Nat) (vm : Nat → Option String)
    (groups : List (List (List Int))) (initial : CnfNussleinGroupState)
    (hl : ∀ group∈groups,∀ row∈group,row.length=3)
    (hb : ∀ group∈groups,∀ row∈group,∀ lit∈row,lit.natAbs≤base)
    (hf : ∀ key,key≤base → initial.2.2.1 key=vm key) :
    (cnfNussleinGroupRun base groups initial).2.2.2.2=
      cnfNussleinPacketStreamRun (cnfNussleinGroupPackets vm initial.2.1 initial.1 groups) initial.2.2.2.2 := by
  rw [current_cnf_nusslein_group_run_snapshot base vm groups initial hl hb hf]
  exact current_cnf_nusslein_snapshot_group_stream base vm groups initial

end CryptoQUBO
