module
public import CryptoQUBO.CurrentCnfNussleinStreamMinimum
public import CryptoQUBO.CurrentCnfSignedCostAccounting
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_group_packet_cost (vm : Nat → Option String)
    (used : List String) (start : Nat) (groups : List (List (List Int)))
    (hl : ∀ group∈groups,∀ row∈group,row.length=3)
    (hn : ∀ group∈groups,∀ row∈group,∀ lit∈row,lit≠0) (original : String → Bool) :
    cnfNussleinStreamViolationCost (cnfNussleinGroupPackets vm used start groups) original=
      cnfSignedViolationCost groups.flatten (fun v => original ((vm v).getD "")) := by
  have he := congrArg (fun xs : List (Fin 8 × String × String × String) =>
    (xs.map (fun p => (if cnfCommonAuxTruth p.1 (original p.2.1)
      (original p.2.2.1) (original p.2.2.2) then 0 else 1 : Int))).sum)
      (current_cnf_nusslein_group_packets_inputs vm used start groups)
  simp only [List.map_map,Function.comp_def] at he
  unfold cnfNussleinStreamViolationCost
  rw [he]
  congr 1
  apply List.map_congr_left
  intro row hr
  obtain ⟨group,hg,hr⟩ := List.mem_flatten.mp hr
  rw [current_cnf_nusslein_row_truth row (hl group hg row hr) (hn group hg row hr) vm original]

theorem current_cnf_nusslein_group_unit_minimum (base : Nat) (groups : List (List (List Int)))
    (initial : CnfNussleinGroupState)
    (hv : ∀ key name,initial.2.2.1 key=some name → name∈initial.2.1)
    (hl : ∀ group∈groups,∀ row∈group,row.length=3)
    (hn : ∀ group∈groups,∀ row∈group,∀ lit∈row,lit≠0)
    (hb : ∀ group∈groups,∀ row∈group,∀ lit∈row,lit.natAbs≤base)
    (hinputs : ∀ group∈groups,∀ row∈group,∀ lit∈row,∃ name,initial.2.2.1 lit.natAbs=some name)
    (hi : ∀ u v,(initial.2.2.2.2.entries (u,v)).getD 0≠0 → u∈initial.2.1 ∧ v∈initial.2.1)
    (original : String → Bool) :
    let names := cnfCommonTraceNames initial.2.1 initial.1 (groups.map List.length).sum
    let energy := fun x => pesNamedFiniteEnergy names (cnfNussleinGroupRun base groups initial).2.2.2.2 x
    let minimum := pesNamedFiniteEnergy names initial.2.2.2.2 original+
      cnfSignedViolationCost groups.flatten (fun v => original ((initial.2.2.1 v).getD ""))
    (∀ x : String → Bool,(∀ name∈initial.2.1,x name=original name) → minimum≤energy x) ∧
      ∃ x : String → Bool,(∀ name∈initial.2.1,x name=original name) ∧ energy x=minimum := by
  intro names energy minimum
  let packets := cnfNussleinGroupPackets initial.2.2.1 initial.2.1 initial.1 groups
  have haux : packets.map (fun p => p.2.2.2.2)=cnfCommonAllocationLabels initial.2.1 initial.1 packets.length := by
    rw [current_cnf_nusslein_group_packets_length]
    exact current_cnf_nusslein_group_packets_aux _ _ _ _
  have h := current_cnf_nusslein_stream_unit_minimum packets initial.2.1 initial.1 haux
    (current_cnf_nusslein_group_packet_inputs_reserved _ _ _ groups hv hl hinputs)
    initial.2.2.2.2 hi original
  dsimp only [energy,minimum]
  rw [current_cnf_nusslein_dynamic_group_stream base initial.2.2.1 groups initial hl hb (fun _ _ => rfl)]
  dsimp only [packets] at h
  rw [current_cnf_nusslein_group_packets_length,
    current_cnf_nusslein_group_packet_cost _ _ _ groups hl hn original] at h
  exact h

end CryptoQUBO
