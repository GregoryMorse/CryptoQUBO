module
public import CryptoQUBO.CurrentCnfNussleinLongTerminalDistinct
public import CryptoQUBO.CurrentCnfNussleinCallerMinimum
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_long_numeric_literal_injective : Function.Injective cnfNussleinNumericLiteral := by
  intro a b he
  have h := congrArg cnfNussleinSignedLiteral he
  simpa only [current_cnf_nusslein_long_encode_decode] using h

theorem current_cnf_nusslein_long_encoded_row_roundtrip (row : List (Bool × Nat))
    (hp : ∀ lit∈row,0<lit.2) :
    (row.map cnfNussleinSignedLiteral).map cnfNussleinNumericLiteral=row := by
  rw [List.map_map]
  have hm : row.map (cnfNussleinNumericLiteral ∘ cnfNussleinSignedLiteral)=row.map id :=
    List.map_congr_left (fun lit hl => current_cnf_nusslein_long_decode_encode lit (hp lit hl))
  simpa only [List.map_id] using hm

theorem current_cnf_nusslein_long_encoded_nodup (rows : List (List (Bool × Nat)))
    (hp : ∀ row∈rows,∀ lit∈row,0<lit.2) (ho : rows.Nodup) (hi : ∀ row∈rows,row.Nodup) :
    (rows.map (List.map cnfNussleinSignedLiteral)).Nodup ∧
      (∀ row∈rows.map (List.map cnfNussleinSignedLiteral),row.Nodup) := by
  constructor
  · apply List.Nodup.map_on _ ho
    intro a ha b hb he
    have h := congrArg (List.map cnfNussleinNumericLiteral) he
    simpa only [current_cnf_nusslein_long_encoded_row_roundtrip a (hp a ha),
      current_cnf_nusslein_long_encoded_row_roundtrip b (hp b hb)] using h
  · intro row hr
    obtain ⟨source,hs,rfl⟩ := List.mem_map.mp hr
    apply List.Nodup.map_on _ (hi source hs)
    intro a ha b hb he
    have h := congrArg cnfNussleinNumericLiteral he
    simpa only [current_cnf_nusslein_long_decode_encode a (hp source hs a ha),
      current_cnf_nusslein_long_decode_encode b (hp source hs b hb)] using h

theorem current_cnf_nusslein_long_terminal_caller_handoff (base : Nat) (rows : List (List Int))
    (initial : CnfNussleinLongState) (hw : cnfNussleinLongWellFormed base initial)
    (hv : cnfNussleinLongRowsValid base initial (rows.map (List.map cnfNussleinNumericLiteral)))
    (ho : rows.Nodup) (hi : ∀ row∈rows,row.Nodup) (hn : ∀ row∈rows,∀ lit∈row,lit≠0) :
    let result := cnfNussleinLongPhase base (rows.map (List.map cnfNussleinNumericLiteral)) initial
    let terminalRows := result.2.map (List.map cnfNussleinSignedLiteral)
    terminalRows.Nodup ∧ (∀ row∈terminalRows,row.Nodup) ∧
    (∀ row∈terminalRows,∀ lit∈row,lit≠0) ∧ (∀ row∈terminalRows,row.length≤3) ∧
    (∀ row∈terminalRows,∀ lit∈row,∃ name,result.1.2.2.1 lit.natAbs=some name) := by
  intro result terminalRows
  have hdecodedOuter := ho.map current_cnf_nusslein_long_numeric_literal_injective.list_map
  have hdecodedInner : ∀ row∈rows.map (List.map cnfNussleinNumericLiteral),row.Nodup := by
    intro row hr
    obtain ⟨source,hs,rfl⟩ := List.mem_map.mp hr
    exact (hi source hs).map current_cnf_nusslein_long_numeric_literal_injective
  obtain ⟨houter,hinner⟩ := current_cnf_nusslein_long_phase_distinct base _ initial hw hv hdecodedOuter hdecodedInner
  have hp := current_cnf_nusslein_long_phase_positive base _ initial (current_cnf_nusslein_long_decoded_positive rows hn)
  obtain ⟨hencodedOuter,hencodedInner⟩ := current_cnf_nusslein_long_encoded_nodup _ hp houter hinner
  obtain ⟨_,_,_,_,_,hvalid,hwidth⟩ := current_cnf_nusslein_long_phase_invariants base _ initial hw hv
  refine ⟨hencodedOuter,hencodedInner,?_,?_,?_⟩
  · intro row hr lit hl
    obtain ⟨source,hs,rfl⟩ := List.mem_map.mp hr
    obtain ⟨value,hv,rfl⟩ := List.mem_map.mp hl
    exact (current_cnf_nusslein_long_encoded_fields value (hp source hs value hv)).2
  · intro row hr
    obtain ⟨source,hs,rfl⟩ := List.mem_map.mp hr
    simpa only [List.length_map] using hwidth source hs
  · intro row hr lit hl
    obtain ⟨source,hs,rfl⟩ := List.mem_map.mp hr
    obtain ⟨value,hv,rfl⟩ := List.mem_map.mp hl
    rw [(current_cnf_nusslein_long_encoded_fields value (hp source hs value hv)).1]
    obtain ⟨_,name,he,_⟩ := hvalid source hs value hv
    exact ⟨name,he⟩

theorem current_cnf_nusslein_long_seeded_caller_minimum (base : Nat) (variableKeys : List Nat)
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
      pesNamedFiniteEnergy names final.2.2.2.2 x=minimum) := by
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
  · obtain ⟨y,hy,hE,_⟩ := hphase.2
    obtain ⟨z,hz,hZ⟩ := (hcaller y).2
    exact ⟨z,fun name hname => (hz name (huF name hname)).trans (hy name hname),hZ.trans hE⟩

end CryptoQUBO
