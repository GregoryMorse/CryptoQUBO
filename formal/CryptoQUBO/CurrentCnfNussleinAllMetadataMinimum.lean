module
public import CryptoQUBO.CurrentCnfNussleinAllMetadataCaller
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_long_all_metadata_minimum (base : Nat) (variableKeys : List Nat)
    (rows : List (List Int)) (initial : CnfNussleinLongState)
    (hw : cnfNussleinLongWellFormed base initial)
    (hv : cnfNussleinLongRowsValid base initial (rows.map (List.map cnfNussleinNumericLiteral)))
    (ho : rows.Nodup) (hi : ∀ row∈rows,row.Nodup) (hn : ∀ row∈rows,∀ lit∈row,lit≠0)
    (normalizeGroup : List (List Int) → List (List Int)) (original : String → Bool)
    (hm : cnfNussleinLongMetadataConsistent initial.2.2.2.1 original) :
    let result := cnfNussleinLongPhase base (rows.map (List.map cnfNussleinNumericLiteral)) initial
    let terminalRows := result.2.map (List.map cnfNussleinSignedLiteral)
    let groups := cnfNussleinFinderGroups terminalRows normalizeGroup
    let names := cnfCommonTraceNames result.1.2.1 0 (groups.map List.length).sum
    let final := cnfNussleinFilteredCaller variableKeys result.1.2.1 result.1.2.2.1 result.1.2.2.2.1
      terminalRows normalizeGroup result.1.2.2.2.2
    let minimum := pesNamedFiniteEnergy names initial.2.2.2.2 original+
      cnfSignedViolationCost rows (fun key => original ((initial.2.2.1 key).getD ""))
    (∀ g∈cnfCommonFilteredFind terminalRows (fun _ => false),(normalizeGroup g.2).Perm g.2) →
    (∀ x : String → Bool,(∀ name∈initial.2.1,x name=original name) →
      minimum≤pesNamedFiniteEnergy names final.2.2.2.2 x) ∧
    (∃ x : String → Bool,(∀ name∈initial.2.1,x name=original name) ∧
      pesNamedFiniteEnergy names final.2.2.2.2 x=minimum ∧
      cnfNussleinLongMetadataConsistent final.2.2.2.1 x) := by
  intro result terminalRows groups names final minimum hp
  have hcover : ∀ name∈result.1.2.1,∃ k,names k=name := by
    intro name hname
    exact ⟨cnfCommonTraceIndex result.1.2.1 0 (groups.map List.length).sum name,
      current_cnf_common_trace_index_used result.1.2.1 0 (groups.map List.length).sum name hname⟩
  have hphase := current_cnf_nusslein_long_signed_phase_minimum names base rows initial hw hv hn hcover original hm
  obtain ⟨houter,hinner,hnonzero,hwidth,hinputs⟩ := current_cnf_nusslein_long_terminal_caller_handoff base rows initial hw hv ho hi hn
  obtain ⟨hwF,huF,_,_,_,_,_⟩ := current_cnf_nusslein_long_phase_invariants base _ initial hw hv
  have hcaller := fun y => current_cnf_nusslein_filtered_caller_unit_minimum variableKeys result.1.2.1
    result.1.2.2.1 hwF.2.1 result.1.2.2.2.1 terminalRows houter hinner hnonzero hwidth
    normalizeGroup hp result.1.2.2.2.2 hwF.2.2.2 hinputs y
  constructor
  · intro x hx
    exact le_trans (hphase.1 x hx) ((hcaller x).1 x (fun _ _ => rfl))
  · obtain ⟨y,hy,hE,hmY⟩ := hphase.2
    obtain ⟨z,hz,hmZ,hZ⟩ := (current_cnf_nusslein_filtered_caller_all_metadata_minimum variableKeys result.1.2.1
      result.1.2.2.1 hwF.2.1 result.1.2.2.2.1 terminalRows houter hinner hnonzero hwidth
      normalizeGroup hp result.1.2.2.2.2 hwF.2.2.2 hinputs y hmY hwF.2.2.1).2
    exact ⟨z,fun name hname => (hz name (huF name hname)).trans (hy name hname),hZ.trans hE,hmZ⟩

end CryptoQUBO
