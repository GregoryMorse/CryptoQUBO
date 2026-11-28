module
public import CryptoQUBO.CurrentCnfNussleinStreamProjection
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_group_packet_inputs_reserved (vm : Nat → Option String)
    (used : List String) (start : Nat) (groups : List (List (List Int)))
    (hv : ∀ key name,vm key=some name → name∈used)
    (hl : ∀ group∈groups,∀ row∈group,row.length=3)
    (hi : ∀ group∈groups,∀ row∈group,∀ lit∈row,∃ name,vm lit.natAbs=some name) :
    ∀ packet∈cnfNussleinGroupPackets vm used start groups,
      packet.2.1∈used ∧ packet.2.2.1∈used ∧ packet.2.2.2.1∈used := by
  intro packet hp
  have hm' : (packet.1,packet.2.1,packet.2.2.1,packet.2.2.2.1)∈
      (cnfNussleinGroupPackets vm used start groups).map
        (fun p => (p.1,p.2.1,p.2.2.1,p.2.2.2.1)) := List.mem_map.mpr ⟨packet,hp,rfl⟩
  rw [current_cnf_nusslein_group_packets_inputs] at hm'
  obtain ⟨row,hr,he⟩ := List.mem_map.mp hm'
  obtain ⟨group,hg,hr⟩ := List.mem_flatten.mp hr
  have ha := current_cnf_nusslein_row_inputs_reserved row (hl group hg row hr) vm used hv (hi group hg row hr) 0
  have hb := current_cnf_nusslein_row_inputs_reserved row (hl group hg row hr) vm used hv (hi group hg row hr) 1
  have hc := current_cnf_nusslein_row_inputs_reserved row (hl group hg row hr) vm used hv (hi group hg row hr) 2
  have hA : cnfNussleinRowName vm row 0=packet.2.1 := congrArg (fun p => p.2.1) he
  have hB : cnfNussleinRowName vm row 1=packet.2.2.1 := congrArg (fun p => p.2.2.1) he
  have hC : cnfNussleinRowName vm row 2=packet.2.2.2.1 := congrArg (fun p => p.2.2.2) he
  exact ⟨hA ▸ ha,hB ▸ hb,hC ▸ hc⟩

theorem current_cnf_nusslein_group_packet_truth (vm : Nat → Option String)
    (used : List String) (start : Nat) (groups : List (List (List Int)))
    (hl : ∀ group∈groups,∀ row∈group,row.length=3)
    (hn : ∀ group∈groups,∀ row∈group,∀ lit∈row,lit≠0) (original : String → Bool) :
    (∀ packet∈cnfNussleinGroupPackets vm used start groups,
      cnfCommonAuxTruth packet.1 (original packet.2.1) (original packet.2.2.1)
        (original packet.2.2.2.1)=true) ↔
      ∀ group∈groups,∀ row∈group,cnfSignedTruth row (fun v => original ((vm v).getD ""))=true := by
  have he := congrArg (fun xs : List (Fin 8 × String × String × String) =>
    ∀ p∈xs,cnfCommonAuxTruth p.1 (original p.2.1) (original p.2.2.1) (original p.2.2.2)=true)
      (current_cnf_nusslein_group_packets_inputs vm used start groups)
  simp only [List.forall_mem_map] at he
  rw [he]
  constructor
  · intro ht group hg row hr
    rw [←current_cnf_nusslein_row_truth row (hl group hg row hr) (hn group hg row hr) vm original]
    exact ht row (List.mem_flatten.mpr ⟨group,hg,hr⟩)
  · intro ht row hr
    obtain ⟨group,hg,hr⟩ := List.mem_flatten.mp hr
    rw [current_cnf_nusslein_row_truth row (hl group hg row hr) (hn group hg row hr) vm original]
    exact ht group hg row hr

theorem current_cnf_nusslein_group_physical_energy (base : Nat) (groups : List (List (List Int)))
    (initial : CnfNussleinGroupState)
    (hv : ∀ key name,initial.2.2.1 key=some name → name∈initial.2.1)
    (hl : ∀ group∈groups,∀ row∈group,row.length=3)
    (hb : ∀ group∈groups,∀ row∈group,∀ lit∈row,lit.natAbs≤base)
    (hinputs : ∀ group∈groups,∀ row∈group,∀ lit∈row,∃ name,initial.2.2.1 lit.natAbs=some name)
    (x : String → Bool) :
    let names := cnfCommonTraceNames initial.2.1 initial.1 (groups.map List.length).sum
    let packets := cnfNussleinGroupPackets initial.2.2.1 initial.2.1 initial.1 groups
    pesNamedFiniteEnergy names (cnfNussleinGroupRun base groups initial).2.2.2.2 x=
      pesNamedFiniteEnergy names initial.2.2.2.2 x+
        (packets.map (fun p => cnfNussleinSignedEnergy p.1
          (x p.2.1) (x p.2.2.1) (x p.2.2.2.1) (x p.2.2.2.2))).sum := by
  intro names packets
  have haux : packets.map (fun p => p.2.2.2.2)=cnfCommonAllocationLabels initial.2.1 initial.1 packets.length := by
    rw [current_cnf_nusslein_group_packets_length]
    exact current_cnf_nusslein_group_packets_aux _ _ _ _
  rw [current_cnf_nusslein_dynamic_group_stream base initial.2.2.1 groups initial hl hb (fun _ _ => rfl)]
  have he := current_cnf_nusslein_stream_physical_energy packets initial.2.1 initial.1 haux
    (current_cnf_nusslein_group_packet_inputs_reserved _ _ _ groups hv hl hinputs) initial.2.2.2.2 x
  dsimp only [packets] at he
  rw [current_cnf_nusslein_group_packets_length] at he
  exact he

theorem current_cnf_nusslein_group_fresh_zero_set (base : Nat) (groups : List (List (List Int)))
    (initial : CnfNussleinGroupState)
    (hv : ∀ key name,initial.2.2.1 key=some name → name∈initial.2.1)
    (hl : ∀ group∈groups,∀ row∈group,row.length=3)
    (hn : ∀ group∈groups,∀ row∈group,∀ lit∈row,lit≠0)
    (hb : ∀ group∈groups,∀ row∈group,∀ lit∈row,lit.natAbs≤base)
    (hinputs : ∀ group∈groups,∀ row∈group,∀ lit∈row,∃ name,initial.2.2.1 lit.natAbs=some name)
    (hi : ∀ u v,(initial.2.2.2.2.entries (u,v)).getD 0≠0 → u∈initial.2.1 ∧ v∈initial.2.1)
    (original : String → Bool) :
    let names := cnfCommonTraceNames initial.2.1 initial.1 (groups.map List.length).sum
    (∃ x : String → Bool,(∀ name∈initial.2.1,x name=original name) ∧
      pesNamedFiniteEnergy names (cnfNussleinGroupRun base groups initial).2.2.2.2 x=
        pesNamedFiniteEnergy names initial.2.2.2.2 original) ↔
      ∀ group∈groups,∀ row∈group,cnfSignedTruth row (fun v => original ((initial.2.2.1 v).getD ""))=true := by
  intro names
  let packets := cnfNussleinGroupPackets initial.2.2.1 initial.2.1 initial.1 groups
  have haux : packets.map (fun p => p.2.2.2.2)=cnfCommonAllocationLabels initial.2.1 initial.1 packets.length := by
    rw [current_cnf_nusslein_group_packets_length]
    exact current_cnf_nusslein_group_packets_aux _ _ _ _
  have hz := (current_cnf_nusslein_stream_projected_zero packets initial.2.1 initial.1 haux
    (current_cnf_nusslein_group_packet_inputs_reserved _ _ _ groups hv hl hinputs)
    initial.2.2.2.2 hi original).trans
      (current_cnf_nusslein_group_packet_truth _ _ _ groups hl hn original)
  rw [current_cnf_nusslein_dynamic_group_stream base initial.2.2.1 groups initial hl hb (fun _ _ => rfl)]
  dsimp only [packets] at hz
  rw [current_cnf_nusslein_group_packets_length] at hz
  exact hz

end CryptoQUBO
