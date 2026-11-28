module
public import CryptoQUBO.CurrentMixedSourceCnfInventory
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_mixed_source_cnf_source_attainment
    (base : Nat) (used : List String) (vm : Nat → Option String)
    (limit : Option Nat) (maps : List MixedSourceMap)
    (operations : List MixedPreludeOperation)
    (he : mixedSourceOperations limit (cnfPreludeEmptyState used) maps=some operations)
    (hinputs : ∀ map∈maps,∀ name∈mixedSourceWires map,name∈used)
    (hproviders : ∀ map∈maps,MixedSourceProvider map)
    (hb : ∀ key name,vm key=some name → key≤base)
    (hvm : ∀ key name,vm key=some name → name∈used)
    (rows : List (List Int))
    (hrows : ∀ row∈rows.map (List.map cnfNussleinNumericLiteral),∀ lit∈row,
      lit.2≤base ∧ ∃ name,vm lit.2=some name ∧ name∈used)
    (hs : (rows.map List.toFinset).Nodup) (hi : ∀ row∈rows,row.Nodup)
    (hn : ∀ row∈rows,∀ lit∈row,lit≠0)
    (variableKeys : List Nat) (hda : variableKeys.Nodup)
    (normalKeys : List (Finset Int)) (enumerate : Finset Int → List Int)
    (hr : ∀ key,(enumerate key).toFinset=key) (hd : ∀ key,(enumerate key).Nodup)
    (groupKeys : List (List Int) → List (Finset Int))
    (dictionaryKeys : List (String × String)) (hk : dictionaryKeys.Nodup)
    (original : String → Bool)
    (ho : ∀ map∈maps,MixedSourceSatisfied original map) :
    let state := cnfPreludeEmptyState used
    let afterPrelude := mixedPreludeCallerRun state operations
    let initial := mixedPreludeIncomingState base state vm operations cnfNussleinEmptyStore
    let result := cnfNussleinLongPhase base (rows.map (List.map cnfNussleinNumericLiteral)) initial
    let rawTerminal := result.2.map (List.map cnfNussleinSignedLiteral)
    let terminalRows := cnfNormalizeWithKeys normalKeys enumerate
    let normalizeGroup := fun group => cnfNormalizeWithKeys (groupKeys group) enumerate
    let groups := cnfNussleinFinderGroups terminalRows normalizeGroup
    let names := cnfCommonTraceNames result.1.2.1 0 (groups.map List.length).sum
    let returned := cnfNussleinReturnedState
      (cnfNussleinSourceFinal variableKeys result.1 terminalRows normalizeGroup dictionaryKeys)
    normalKeys.Perm (cnfNormalizationKeys rawTerminal) →
    (∀ g∈cnfCommonFilteredFind terminalRows (fun _ => false),(groupKeys g.2).Perm (cnfNormalizationKeys g.2)) →
    (∀ key,result.1.2.2.1 key≠none ↔ key∈variableKeys) →
    (∀ key,key∈dictionaryKeys ↔ (cnfNussleinFilteredCaller variableKeys result.1.2.1 result.1.2.2.1
      (fun _ => none) terminalRows normalizeGroup cnfNussleinEmptyStore).2.2.2.2.entries key≠none) →
    ∃ middle final : String → Bool,
      (∀ name∈used,middle name=original name) ∧
      cnfPreludeTaggedConsistent afterPrelude.dictionary.values middle ∧
      pesNamedFiniteEnergy names initial.2.2.2.2 middle=0 ∧
      (∀ name∈used,final name=original name) ∧
      pesNamedFiniteEnergy names returned.2.2.2 final=
        cnfSignedViolationCost rows (fun key => original ((vm key).getD "")) ∧
      cnfPreludeTaggedConsistent (cnfMixedMetadata afterPrelude.dictionary.values returned.2.2.1) final ∧
      (∀ name value,afterPrelude.dictionary.values name=some value →
        cnfMixedMetadata afterPrelude.dictionary.values returned.2.2.1 name=some value) ∧
      (∀ x : String → Bool,(∀ name∈initial.2.1,x name=middle name) →
        cnfSignedViolationCost rows (fun key => original ((vm key).getD ""))≤
          pesNamedFiniteEnergy names returned.2.2.2 x) := by
  intro state afterPrelude initial result rawTerminal terminalRows normalizeGroup groups names returned
    hnormal hgroup hdomain hdict
  have hw := current_mixed_source_empty_incoming_well_formed base used vm limit maps operations he hinputs hproviders hb hvm
  have hv := current_mixed_prelude_incoming_rows_valid base state vm operations cnfNussleinEmptyStore _ hrows
  have hc := current_mixed_source_empty_incoming_canonical base used vm operations
  have hcover : ∀ name∈afterPrelude.used,∃ i,names i=name :=
    current_cnf_prelude_phase_inventory_covers base initial _ hw hv _ _
  obtain ⟨middle,hprefix,hmeta,hzero⟩ := current_mixed_source_joint_witness names limit state used maps operations he
    (current_cnf_prelude_empty_ready used) current_cnf_prelude_dictionary_empty hinputs hproviders hcover
    cnfNussleinEmptyStore (by simp [cnfNussleinEmptyStore]) original
    (by intro name value heV; cases heV) ho
  have hE : pesNamedFiniteEnergy names initial.2.2.2.2 middle=0 := by
    simpa [initial,mixedPreludeIncomingState,cnfNussleinEmptyStore,pesNamedFiniteEnergy] using hzero
  obtain ⟨initialKeys,hdi,hkeys⟩ := current_mixed_prelude_incoming_exact_map_domain base state vm operations
    cnfNussleinEmptyStore (by change (0 : Int)≤0; omega) (by simpa [state,cnfPreludeEmptyState] using hb)
  have hready := current_cnf_prelude_empty_ready used
  have hexec := current_mixed_source_ready limit state used maps operations he hready hinputs hproviders
  have ht := current_mixed_prelude_incoming_tagged_reserved base state used vm operations cnfNussleinEmptyStore hready
    current_cnf_prelude_dictionary_empty hexec.1
  have hdelta := current_mixed_prelude_incoming_function_delta base state vm operations cnfNussleinEmptyStore
  have hass := current_cnf_nusslein_mixed_source_assembly base initial rows hw hv hc hdelta.1 hs hi hn
    initialKeys variableKeys hkeys hdi hda normalKeys enumerate hr hd groupKeys dictionaryKeys hk
    afterPrelude.dictionary.values ht hdelta.2.2 middle (hdelta.2.1 middle) hmeta hnormal hgroup hdomain hdict
  obtain ⟨_,_,_,hframe,hlower,final,hfinal,henergy,hmixed⟩ := hass
  have hcost : cnfSignedViolationCost rows (fun key => middle ((initial.2.2.1 key).getD ""))=
      cnfSignedViolationCost rows (fun key => original ((vm key).getD "")) := by
    apply current_mixed_source_original_clause_cost base used vm operations rows _ middle original hprefix
    intro row hrow lit hlit
    exact hrows _ (List.mem_map.mpr ⟨row,hrow,rfl⟩) _ (List.mem_map.mpr ⟨lit,hlit,rfl⟩)
  change pesNamedFiniteEnergy names returned.2.2.2 final=
    pesNamedFiniteEnergy names initial.2.2.2.2 middle+
      cnfSignedViolationCost rows (fun key => middle ((initial.2.2.1 key).getD "")) at henergy
  rw [hE,zero_add,hcost] at henergy
  refine ⟨middle,final,hprefix,hmeta,hE,?_,?_,hmixed,hframe,?_⟩
  · intro name hnUsed
    exact (hfinal name (current_mixed_prelude_run_used_mono state operations name hnUsed)).trans (hprefix name hnUsed)
  · exact henergy
  · intro x hx
    have hl := hlower x hx
    change pesNamedFiniteEnergy names initial.2.2.2.2 middle+
      cnfSignedViolationCost rows (fun key => middle ((initial.2.2.1 key).getD ""))≤
        pesNamedFiniteEnergy names returned.2.2.2 x at hl
    simpa only [hE,zero_add,hcost] using hl

end CryptoQUBO
