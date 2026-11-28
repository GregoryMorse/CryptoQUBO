module
public import CryptoQUBO.CurrentCnfNussleinGroupPackets
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNussleinPacketMetadataRun (packets : List (Fin 8 × String × String × String × String))
    (initial : String → Option (List String × Nat × Nat)) : String → Option (List String × Nat × Nat) :=
  packets.foldl (fun old p => Function.update old p.2.2.2.2
    (some (cnfNussleinMetadataValue p.1 p.2.1 p.2.2.1 p.2.2.2.1))) initial

theorem current_cnf_nusslein_named_metadata_stream {p : Nat} (kind : Fin p → Fin 8)
    (a b c s : Fin p → String) (order : List (Fin p))
    (initial : String → Option (List String × Nat × Nat)) :
    cnfNussleinMetadataRun kind a b c s order initial=
      cnfNussleinPacketMetadataRun (cnfNussleinNamedPackets kind a b c s order) initial := by
  simp only [cnfNussleinMetadataRun,cnfNussleinPacketMetadataRun,cnfNussleinNamedPackets,List.foldl_map]

theorem current_cnf_nusslein_metadata_stream_append
    (first rest : List (Fin 8 × String × String × String × String))
    (initial : String → Option (List String × Nat × Nat)) :
    cnfNussleinPacketMetadataRun (first++rest) initial=
      cnfNussleinPacketMetadataRun rest (cnfNussleinPacketMetadataRun first initial) := List.foldl_append

theorem current_cnf_nusslein_snapshot_group_metadata_stream (base : Nat) (vm : Nat → Option String)
    (groups : List (List (List Int))) (initial : CnfNussleinGroupState) :
    (cnfNussleinSnapshotGroupRun base vm groups initial).2.2.2.1=
      cnfNussleinPacketMetadataRun (cnfNussleinGroupPackets vm initial.2.1 initial.1 groups) initial.2.2.2.1 := by
  induction groups generalizing initial with
  | nil => rfl
  | cons rows rest ih =>
    change (cnfNussleinSnapshotGroupRun base vm rest (cnfNussleinSnapshotGroupStep base vm initial rows)).2.2.2.1=_
    rw [ih,cnfNussleinGroupPackets,current_cnf_nusslein_metadata_stream_append]
    simp only [cnfNussleinSnapshotGroupStep,cnfNussleinHelperResult,
      current_cnf_nusslein_named_metadata_stream,cnfNussleinHelperPackets]

theorem current_cnf_nusslein_dynamic_group_metadata_stream (base : Nat) (vm : Nat → Option String)
    (groups : List (List (List Int))) (initial : CnfNussleinGroupState)
    (hl : ∀ group∈groups,∀ row∈group,row.length=3)
    (hb : ∀ group∈groups,∀ row∈group,∀ lit∈row,lit.natAbs≤base)
    (hf : ∀ key,key≤base → initial.2.2.1 key=vm key) :
    (cnfNussleinGroupRun base groups initial).2.2.2.1=
      cnfNussleinPacketMetadataRun (cnfNussleinGroupPackets vm initial.2.1 initial.1 groups) initial.2.2.2.1 := by
  rw [current_cnf_nusslein_group_run_snapshot base vm groups initial hl hb hf]
  exact current_cnf_nusslein_snapshot_group_metadata_stream base vm groups initial

theorem current_cnf_nusslein_packet_metadata_frame
    (packets : List (Fin 8 × String × String × String × String))
    (initial : String → Option (List String × Nat × Nat)) (name : String)
    (hn : ∀ p∈packets,name≠p.2.2.2.2) :
    cnfNussleinPacketMetadataRun packets initial name=initial name := by
  induction packets generalizing initial with
  | nil => rfl
  | cons p rest ih =>
    change cnfNussleinPacketMetadataRun rest
      (Function.update initial p.2.2.2.2 (some (cnfNussleinMetadataValue p.1 p.2.1 p.2.2.1 p.2.2.2.1))) name=_
    rw [ih _ (fun q hq => hn q (List.mem_cons_of_mem p hq))]
    exact Function.update_of_ne (hn p (by simp)) _ _

theorem current_cnf_nusslein_packet_metadata_lookup
    (packets : List (Fin 8 × String × String × String × String))
    (initial : String → Option (List String × Nat × Nat))
    (hd : (packets.map (fun p => p.2.2.2.2)).Nodup)
    (p : Fin 8 × String × String × String × String) (hp : p∈packets) :
    cnfNussleinPacketMetadataRun packets initial p.2.2.2.2=
      some (cnfNussleinMetadataValue p.1 p.2.1 p.2.2.1 p.2.2.2.1) := by
  induction packets generalizing initial with
  | nil => simp at hp
  | cons q rest ih =>
    simp only [List.map_cons,List.nodup_cons] at hd
    change cnfNussleinPacketMetadataRun rest
      (Function.update initial q.2.2.2.2 (some (cnfNussleinMetadataValue q.1 q.2.1 q.2.2.1 q.2.2.2.1))) p.2.2.2.2=_
    rcases List.mem_cons.mp hp with he|hp
    · subst p
      rw [current_cnf_nusslein_packet_metadata_frame]
      · simp
      · intro p hp he
        exact hd.1 (List.mem_map.mpr ⟨p,hp,he.symm⟩)
    · exact ih _ hd.2 hp

end CryptoQUBO
