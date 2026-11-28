module
public import CryptoQUBO.CurrentCnfNussleinTerminalNormalizationCost
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_double_normalized_minimum (base : Nat) (variableKeys : List Nat)
    (rows : List (List Int)) (initial : CnfNussleinLongState)
    (hw : cnfNussleinLongWellFormed base initial)
    (hv : cnfNussleinLongRowsValid base initial (rows.map (List.map cnfNussleinNumericLiteral)))
    (hs : (rows.map List.toFinset).Nodup) (hi : ∀ row∈rows,row.Nodup) (hn : ∀ row∈rows,∀ lit∈row,lit≠0)
    (normalKeys : List (Finset Int)) (enumerate : Finset Int → List Int)
    (normalizeGroup : List (List Int) → List (List Int)) (original : String → Bool)
    (hm : cnfNussleinLongMetadataConsistent initial.2.2.2.1 original) :
    let result := cnfNussleinLongPhase base (rows.map (List.map cnfNussleinNumericLiteral)) initial
    let rawTerminal := result.2.map (List.map cnfNussleinSignedLiteral)
    let terminalRows := cnfNormalizeWithKeys normalKeys enumerate
    let groups := cnfNussleinFinderGroups terminalRows normalizeGroup
    let names := cnfCommonTraceNames result.1.2.1 0 (groups.map List.length).sum
    let final := cnfNussleinFilteredCaller variableKeys result.1.2.1 result.1.2.2.1 result.1.2.2.2.1
      terminalRows normalizeGroup result.1.2.2.2.2
    let minimum := pesNamedFiniteEnergy names initial.2.2.2.2 original+
      cnfSignedViolationCost rows (fun key => original ((initial.2.2.1 key).getD ""))
    normalKeys.Perm (cnfNormalizationKeys rawTerminal) →
    (∀ key∈normalKeys,(enumerate key).toFinset=key) →
    (∀ key∈normalKeys,(enumerate key).Nodup) →
    (∀ g∈cnfCommonFilteredFind terminalRows (fun _ => false),(normalizeGroup g.2).Perm g.2) →
    (∀ x : String → Bool,(∀ name∈initial.2.1,x name=original name) →
      minimum≤pesNamedFiniteEnergy names final.2.2.2.2 x) ∧
    (∃ x : String → Bool,(∀ name∈initial.2.1,x name=original name) ∧
      pesNamedFiniteEnergy names final.2.2.2.2 x=minimum ∧
      cnfNussleinLongMetadataConsistent final.2.2.2.1 x) := by
  intro result rawTerminal terminalRows groups names final minimum hkeys hrep hnd hp
  have hcover : ∀ name∈result.1.2.1,∃ k,names k=name := by
    intro name hname
    exact ⟨cnfCommonTraceIndex result.1.2.1 0 (groups.map List.length).sum name,
      current_cnf_common_trace_index_used result.1.2.1 0 (groups.map List.length).sum name hname⟩
  have hphase := current_cnf_nusslein_long_signed_phase_minimum names base rows initial hw hv hn hcover original hm
  obtain ⟨_,hinner,hnonzero,hwidth,hinputs⟩ := current_cnf_nusslein_long_terminal_caller_handoff base rows initial hw hv hs.of_map hi hn
  have hsets := current_cnf_nusslein_signed_phase_set_keys base rows initial hw hv hs hn
  have houter := (current_cnf_normalize_with_keys_outer_nodup rawTerminal normalKeys hkeys enumerate hrep).1
  have hinnerN := current_cnf_normalize_with_keys_inner_nodup normalKeys enumerate hnd
  have hnN := current_cnf_nusslein_normalized_initial_nonzero rawTerminal normalKeys hkeys enumerate hrep hnonzero
  have hinputsN := current_cnf_nusslein_normalized_initial_inputs rawTerminal normalKeys hkeys enumerate hrep result.1.2.2.1 hinputs
  have hwidthN := current_cnf_normalize_with_keys_width rawTerminal normalKeys hkeys enumerate hrep hnd 3
    (fun row hr => by rw [List.toFinset_card_of_nodup (hinner row hr)];exact hwidth row hr)
  have hcost := fun y : String → Bool => current_cnf_normalize_distinct_sets_cost rawTerminal hsets normalKeys hkeys enumerate hrep
    (fun v => y ((result.1.2.2.1 v).getD ""))
  obtain ⟨hwF,huF,_,_,_,_,_⟩ := current_cnf_nusslein_long_phase_invariants base _ initial hw hv
  have hcaller := fun y => current_cnf_nusslein_filtered_caller_unit_minimum variableKeys result.1.2.1
    result.1.2.2.1 hwF.2.1 result.1.2.2.2.1 terminalRows houter hinnerN hnN hwidthN
    normalizeGroup hp result.1.2.2.2.2 hwF.2.2.2 hinputsN y
  constructor
  · intro x hx
    have hC := (hcaller x).1 x (fun _ _ => rfl)
    rw [hcost x] at hC
    exact le_trans (hphase.1 x hx) hC
  · obtain ⟨y,hy,hE,hmY⟩ := hphase.2
    obtain ⟨z,hz,hmZ,hZ⟩ := (current_cnf_nusslein_filtered_caller_all_metadata_minimum variableKeys result.1.2.1
      result.1.2.2.1 hwF.2.1 result.1.2.2.2.1 terminalRows houter hinnerN hnN hwidthN
      normalizeGroup hp result.1.2.2.2.2 hwF.2.2.2 hinputsN y hmY hwF.2.2.1).2
    rw [hcost y] at hZ
    exact ⟨z,fun name hname => (hz name (huF name hname)).trans (hy name hname),hZ.trans hE,hmZ⟩

theorem current_cnf_nusslein_double_normalized_same_enumerator_minimum (base : Nat) (variableKeys : List Nat)
    (rows : List (List Int)) (initial : CnfNussleinLongState)
    (hw : cnfNussleinLongWellFormed base initial)
    (hv : cnfNussleinLongRowsValid base initial (rows.map (List.map cnfNussleinNumericLiteral)))
    (hs : (rows.map List.toFinset).Nodup) (hi : ∀ row∈rows,row.Nodup) (hn : ∀ row∈rows,∀ lit∈row,lit≠0)
    (normalKeys : List (Finset Int)) (enumerate : Finset Int → List Int)
    (groupKeys : List (List Int) → List (Finset Int)) (original : String → Bool)
    (hm : cnfNussleinLongMetadataConsistent initial.2.2.2.1 original) :
    let result := cnfNussleinLongPhase base (rows.map (List.map cnfNussleinNumericLiteral)) initial
    let rawTerminal := result.2.map (List.map cnfNussleinSignedLiteral)
    let terminalRows := cnfNormalizeWithKeys normalKeys enumerate
    let normalizeGroup := fun group => cnfNormalizeWithKeys (groupKeys group) enumerate
    let groups := cnfNussleinFinderGroups terminalRows normalizeGroup
    let names := cnfCommonTraceNames result.1.2.1 0 (groups.map List.length).sum
    let final := cnfNussleinFilteredCaller variableKeys result.1.2.1 result.1.2.2.1 result.1.2.2.2.1
      terminalRows normalizeGroup result.1.2.2.2.2
    let minimum := pesNamedFiniteEnergy names initial.2.2.2.2 original+
      cnfSignedViolationCost rows (fun key => original ((initial.2.2.1 key).getD ""))
    normalKeys.Perm (cnfNormalizationKeys rawTerminal) →
    (∀ key∈normalKeys,(enumerate key).toFinset=key) →
    (∀ key∈normalKeys,(enumerate key).Nodup) →
    (∀ g∈cnfCommonFilteredFind terminalRows (fun _ => false),(groupKeys g.2).Perm (cnfNormalizationKeys g.2)) →
    (∀ x : String → Bool,(∀ name∈initial.2.1,x name=original name) →
      minimum≤pesNamedFiniteEnergy names final.2.2.2.2 x) ∧
    (∃ x : String → Bool,(∀ name∈initial.2.1,x name=original name) ∧
      pesNamedFiniteEnergy names final.2.2.2.2 x=minimum ∧
      cnfNussleinLongMetadataConsistent final.2.2.2.1 x) := by
  intro result rawTerminal terminalRows normalizeGroup groups names final minimum hkeys hrep hnd hg
  exact current_cnf_nusslein_double_normalized_minimum base variableKeys rows initial hw hv hs hi hn normalKeys enumerate
    normalizeGroup original hm hkeys hrep hnd
    (current_cnf_normalize_helper_perm rawTerminal normalKeys hkeys enumerate hrep hnd groupKeys hg)

end CryptoQUBO
