module
public import CryptoQUBO.CurrentCnfNussleinStreamReconstruction
public import CryptoQUBO.CurrentCnfNussleinWholeMinimum
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_whole_metadata_minimizing_witness (base : Nat)
    (groups : List (List (List Int))) (rows : List (List Int)) (initial : CnfNussleinGroupState)
    (hv : ∀ key name,initial.2.2.1 key=some name → name∈initial.2.1)
    (hl : ∀ group∈groups,∀ row∈group,row.length=3)
    (hn : ∀ group∈groups,∀ row∈group,∀ lit∈row,lit≠0)
    (hb : ∀ group∈groups,∀ row∈group,∀ lit∈row,lit.natAbs≤base)
    (hinputs : ∀ group∈groups,∀ row∈group,∀ lit∈row,∃ name,initial.2.2.1 lit.natAbs=some name)
    (hrb : ∀ row∈rows,∀ lit∈row,lit.natAbs≤base)
    (hri : ∀ row∈rows,∀ lit∈row,∃ name,initial.2.2.1 lit.natAbs=some name)
    (hi : ∀ u v,(initial.2.2.2.2.entries (u,v)).getD 0≠0 → u∈initial.2.1 ∧ v∈initial.2.1)
    (original : String → Bool) :
    let names := cnfCommonTraceNames initial.2.1 initial.1 (groups.map List.length).sum
    let final := cnfNussleinWholeRun base groups rows initial
    ∃ x : String → Bool,(∀ name∈initial.2.1,x name=original name) ∧
      (∀ j : Fin (groups.map List.length).sum,
        let label := (final.2.2.1 (base+initial.1+1+j.val)).getD ""
        ∃ value,final.2.2.2.1 label=some value ∧ x label=cnfNaryMetadataEval value x) ∧
      pesNamedFiniteEnergy names final.2.2.2.2 x=pesNamedFiniteEnergy names initial.2.2.2.2 original+
        (cnfSignedViolationCost groups.flatten (fun v => original ((initial.2.2.1 v).getD ""))+
          cnfShortFamilyPenalty (cnfSignedPhysicalRows (fun v => (initial.2.2.1 v).getD "") rows (fun _ => false)) original) := by
  intro names final
  let packets := cnfNussleinGroupPackets initial.2.2.1 initial.2.1 initial.1 groups
  have haux : packets.map (fun p => p.2.2.2.2)=cnfCommonAllocationLabels initial.2.1 initial.1 packets.length := by
    rw [current_cnf_nusslein_group_packets_length]
    exact current_cnf_nusslein_group_packets_aux _ _ _ _
  have h := current_cnf_nusslein_stream_metadata_minimizing_witness packets initial.2.1 initial.1 haux
    (current_cnf_nusslein_group_packet_inputs_reserved _ _ _ groups hv hl hinputs)
    initial.2.2.2.2 hi initial.2.2.2.1 original
  dsimp only [packets] at h
  rw [current_cnf_nusslein_group_packets_length,
    current_cnf_nusslein_group_packet_cost _ _ _ groups hl hn original] at h
  obtain ⟨x,hx,hmetadata,he⟩ := h
  have hmeta : final.2.2.2.1=cnfNussleinPacketMetadataRun packets initial.2.2.2.1 :=
    current_cnf_nusslein_dynamic_group_metadata_stream base initial.2.2.1 groups initial hl hb (fun _ _ => rfl)
  have hlabels : ∀ label∈cnfCommonAllocationLabels initial.2.1 initial.1 (groups.map List.length).sum,
      ∃ value,final.2.2.2.1 label=some value ∧ x label=cnfNaryMetadataEval value x := by
    intro label hm
    rw [←current_cnf_nusslein_group_packets_aux initial.2.2.1 initial.2.1 initial.1 groups] at hm
    obtain ⟨p,hp,rfl⟩ := List.mem_map.mp hm
    rw [hmeta]
    exact hmetadata p hp
  have hr : ∀ row∈rows,∀ lit∈row,(initial.2.2.1 lit.natAbs).getD ""∈initial.2.1 := by
    intro row hm lit hlit
    obtain ⟨name,he⟩ := hri row hm lit hlit
    simpa only [he,Option.getD_some] using hv _ name he
  refine ⟨x,hx,?_,?_⟩
  · intro j
    have hk : final.2.2.1 (base+initial.1+1+j.val)=
        some (pesFreshAuxLabels initial.2.1
          (fun k : Fin (groups.map List.length).sum => "s" ++ toString (initial.1+k.val)) j) :=
      current_cnf_nusslein_group_aux_key base groups initial j
    change ∃ value,final.2.2.2.1 ((final.2.2.1 (base+initial.1+1+j.val)).getD "")=some value ∧
      x ((final.2.2.1 (base+initial.1+1+j.val)).getD "")=cnfNaryMetadataEval value x
    rw [hk,Option.getD_some]
    apply hlabels
    rw [←current_cnf_common_allocation_labels_at initial.2.1 initial.1 (groups.map List.length).sum j]
    exact List.get_mem _ _
  · change pesNamedFiniteEnergy names (cnfNussleinWholeRun base groups rows initial).2.2.2.2 x=_
    rw [current_cnf_nusslein_whole_residual_energy base groups rows initial hv hrb x,
      current_cnf_nusslein_dynamic_group_stream base initial.2.2.1 groups initial hl hb (fun _ _ => rfl),he,
      current_cnf_residual_penalty_frame (fun v => (initial.2.2.1 v).getD "") rows (fun _ => false)
        initial.2.1 x original hr hx]
    exact add_assoc _ _ _

end CryptoQUBO
