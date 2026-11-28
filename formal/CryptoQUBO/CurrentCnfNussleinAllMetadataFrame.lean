module
public import CryptoQUBO.CurrentCnfNussleinSeparateCaller
public import CryptoQUBO.CurrentCnfNussleinCallerReconstruction
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_packet_metadata_origin
    (packets : List (Fin 8 × String × String × String × String))
    (initial : String → Option (List String × Nat × Nat)) (name : String)
    (hn : name∉packets.map (fun p => p.2.2.2.2)) :
    cnfNussleinPacketMetadataRun packets initial name=initial name := by
  apply current_cnf_nusslein_packet_metadata_frame
  intro p hp he
  exact hn (List.mem_map.mpr ⟨p,hp,he.symm⟩)

theorem current_cnf_nusslein_packet_all_metadata_consistent
    (packets : List (Fin 8 × String × String × String × String))
    (initial : String → Option (List String × Nat × Nat)) (used : List String)
    (hr : ∀ name value,initial name=some value → name∈used ∧ ∀ input∈value.1,input∈used)
    (original x : String → Bool) (hx : ∀ name∈used,x name=original name)
    (hm : cnfNussleinLongMetadataConsistent initial original)
    (hnew : ∀ name∈packets.map (fun p => p.2.2.2.2),
      ∃ value,cnfNussleinPacketMetadataRun packets initial name=some value ∧ x name=cnfNaryMetadataEval value x) :
    cnfNussleinLongMetadataConsistent (cnfNussleinPacketMetadataRun packets initial) x := by
  intro name value hv
  by_cases hn : name∈packets.map (fun p => p.2.2.2.2)
  · obtain ⟨v,hv',he⟩ := hnew name hn
    have hval : value=v := Option.some.inj (hv.symm.trans hv')
    subst v
    exact he.symm
  · rw [current_cnf_nusslein_packet_metadata_origin packets initial name hn] at hv
    have hs := hr name value hv
    rw [current_cnf_nusslein_long_metadata_eval_frame value used hs.2 x original hx,
      hm name value hv,hx name hs.1]

theorem current_cnf_nusslein_allocation_label_index (used : List String) (start count : Nat)
    (name : String) (hn : name∈cnfCommonAllocationLabels used start count) :
    ∃ j : Fin count,name=pesFreshAuxLabels used (fun k : Fin count => "s" ++ toString (start+k.val)) j := by
  rw [←current_cnf_common_allocation_labels_ofFn] at hn
  obtain ⟨j,hj⟩ := List.mem_ofFn.mp hn
  exact ⟨j,hj.symm⟩

end CryptoQUBO
