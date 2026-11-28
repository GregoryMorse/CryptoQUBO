module
public import CryptoQUBO.CurrentCnfPreludeCnfInventory
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_prelude_cnf_source_attainment
    (base : Nat) (used : List String) (vm : Nat → Option String)
    (limit : Option Nat) (maps : List (Bool × List String × String))
    (operations : List PesLiteralCallerOperation)
    (he : cnfPreludeSourceFamilyOperations limit (cnfPreludeEmptyState used) (cnfPreludeSourceRows maps)=some operations)
    (hinputs : ∀ row∈cnfPreludeSourceRows maps,∀ p∈row,p.2∈used)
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
    (ho : ∀ row∈cnfPreludeSourceRows maps,pesCallerSignedCount row original%2=1) :
    let state := cnfPreludeEmptyState used
    let afterPrelude := pesLiteralCallerRun state operations
    let initial := cnfPreludeIncomingState base state vm operations cnfNussleinEmptyStore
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
  have hw := current_cnf_prelude_empty_incoming_well_formed base used vm limit maps operations he hinputs hb hvm
  have hv := current_cnf_prelude_incoming_rows_valid base state vm operations cnfNussleinEmptyStore _ hrows
  have hc := current_cnf_prelude_empty_incoming_canonical base used vm operations
  have hcover : ∀ name∈afterPrelude.used,∃ i,names i=name :=
    current_cnf_prelude_phase_inventory_covers base initial _ hw hv _ _
  obtain ⟨middle,hprefix,hmeta,hzero⟩ := current_cnf_prelude_empty_covered_witness used limit maps operations he hinputs original ho
  have hE : pesNamedFiniteEnergy names initial.2.2.2.2 middle=0 := hzero _ names hcover
  obtain ⟨initialKeys,hdi,hkeys⟩ := current_cnf_prelude_incoming_exact_map_domain base state vm operations
    cnfNussleinEmptyStore (by change (0 : Int)≤0; omega) (by simpa [state,cnfPreludeEmptyState] using hb)
  have hready := current_cnf_prelude_empty_ready used
  have havail : ∀ row∈cnfPreludeSourceRows maps,∀ p∈row,p.2∈
      pesTaggedAvailableNames state.dictionary.values state.dictionary.keys used := by
    simpa [state,cnfPreludeEmptyState,pesTaggedAvailableNames] using hinputs
  have hexec := current_cnf_prelude_source_execution_ready limit state maps operations he used hready havail
  have ht := current_cnf_prelude_incoming_tagged_reserved base state used vm operations cnfNussleinEmptyStore hready
    current_cnf_prelude_dictionary_empty hexec.1
  have hdelta := current_cnf_prelude_incoming_function_delta base state vm operations cnfNussleinEmptyStore
  have hass := current_cnf_nusslein_mixed_source_assembly base initial rows hw hv hc hdelta.1 hs hi hn
    initialKeys variableKeys hkeys hdi hda normalKeys enumerate hr hd groupKeys dictionaryKeys hk
    afterPrelude.dictionary.values ht hdelta.2.2 middle (hdelta.2.1 middle) hmeta hnormal hgroup hdomain hdict
  obtain ⟨_,_,_,hframe,hlower,final,hfinal,henergy,hmixed⟩ := hass
  have hcost : cnfSignedViolationCost rows (fun key => middle ((initial.2.2.1 key).getD ""))=
      cnfSignedViolationCost rows (fun key => original ((vm key).getD "")) := by
    apply current_cnf_prelude_original_clause_cost base used vm operations rows _ middle original hprefix
    intro row hrow lit hlit
    exact hrows _ (List.mem_map.mpr ⟨row,hrow,rfl⟩) _ (List.mem_map.mpr ⟨lit,hlit,rfl⟩)
  change pesNamedFiniteEnergy names returned.2.2.2 final=
    pesNamedFiniteEnergy names initial.2.2.2.2 middle+
      cnfSignedViolationCost rows (fun key => middle ((initial.2.2.1 key).getD "")) at henergy
  rw [hE,zero_add,hcost] at henergy
  refine ⟨middle,final,hprefix,hmeta,hE,?_,?_,hmixed,hframe,?_⟩
  · intro name hnUsed
    exact (hfinal name (current_pes_literal_run_used_mono state operations name hnUsed)).trans (hprefix name hnUsed)
  · exact henergy
  · intro x hx
    have hl := hlower x hx
    change pesNamedFiniteEnergy names initial.2.2.2.2 middle+
      cnfSignedViolationCost rows (fun key => middle ((initial.2.2.1 key).getD ""))≤
        pesNamedFiniteEnergy names returned.2.2.2 x at hl
    simpa only [hE,zero_add,hcost] using hl

end CryptoQUBO
