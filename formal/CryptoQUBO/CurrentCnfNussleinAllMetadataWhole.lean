module
public import CryptoQUBO.CurrentCnfNussleinAllMetadataFrame
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_whole_all_metadata (base : Nat)
    (groups : List (List (List Int))) (rows : List (List Int)) (initial : CnfNussleinGroupState)
    (hl : ∀ group∈groups,∀ row∈group,row.length=3)
    (hb : ∀ group∈groups,∀ row∈group,∀ lit∈row,lit.natAbs≤base)
    (hr : ∀ name value,initial.2.2.2.1 name=some value →
      name∈initial.2.1 ∧ ∀ input∈value.1,input∈initial.2.1)
    (original x : String → Bool) (hx : ∀ name∈initial.2.1,x name=original name)
    (hm : cnfNussleinLongMetadataConsistent initial.2.2.2.1 original)
    (hnew : ∀ j : Fin (groups.map List.length).sum,
      let final := cnfNussleinWholeRun base groups rows initial
      let label := (final.2.2.1 (base+initial.1+1+j.val)).getD ""
      ∃ value,final.2.2.2.1 label=some value ∧ x label=cnfNaryMetadataEval value x) :
    cnfNussleinLongMetadataConsistent (cnfNussleinWholeRun base groups rows initial).2.2.2.1 x := by
  let packets := cnfNussleinGroupPackets initial.2.2.1 initial.2.1 initial.1 groups
  have hmeta : (cnfNussleinWholeRun base groups rows initial).2.2.2.1=
      cnfNussleinPacketMetadataRun packets initial.2.2.2.1 :=
    current_cnf_nusslein_dynamic_group_metadata_stream base initial.2.2.1 groups initial hl hb (fun _ _ => rfl)
  rw [hmeta]
  apply current_cnf_nusslein_packet_all_metadata_consistent packets initial.2.2.2.1 initial.2.1 hr original x hx hm
  intro name hn
  change name∈(cnfNussleinGroupPackets initial.2.2.1 initial.2.1 initial.1 groups).map (fun p => p.2.2.2.2) at hn
  rw [current_cnf_nusslein_group_packets_aux] at hn
  obtain ⟨j,hj⟩ := current_cnf_nusslein_allocation_label_index initial.2.1 initial.1 _ name hn
  have hk : (cnfNussleinWholeRun base groups rows initial).2.2.1 (base+initial.1+1+j.val)=
      some (pesFreshAuxLabels initial.2.1
        (fun k : Fin (groups.map List.length).sum => "s" ++ toString (initial.1+k.val)) j) :=
    current_cnf_nusslein_group_aux_key base groups initial j
  have he := hnew j
  dsimp only at he
  rw [hk,Option.getD_some,←hj,hmeta] at he
  exact he

end CryptoQUBO
