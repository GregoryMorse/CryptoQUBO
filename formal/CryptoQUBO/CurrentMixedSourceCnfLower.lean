module
public import CryptoQUBO.CurrentMixedSourceCnfComposition
public import CryptoQUBO.CurrentCnfPreludeSourceCost
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_mixed_source_cnf_source_energy_bound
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
    :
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
    ∀ original x : String → Bool,(∀ name∈used,x name=original name) →
      pesNamedFiniteEnergy names initial.2.2.2.2 x+
        cnfSignedViolationCost rows (fun key => original ((vm key).getD ""))≤
          pesNamedFiniteEnergy names returned.2.2.2 x := by
  intro state afterPrelude initial result rawTerminal terminalRows normalizeGroup groups names returned
    hnormal hgroup hdomain hdict original x hx
  have hw := current_mixed_source_empty_incoming_well_formed base used vm limit maps operations he hinputs hproviders hb hvm
  have hv := current_mixed_prelude_incoming_rows_valid base state vm operations cnfNussleinEmptyStore _ hrows
  have hc := current_mixed_source_empty_incoming_canonical base used vm operations
  obtain ⟨initialKeys,hdi,hkeys⟩ := current_mixed_prelude_incoming_exact_map_domain base state vm operations
    cnfNussleinEmptyStore (by change (0 : Int)≤0; omega) (by simpa [state,cnfPreludeEmptyState] using hb)
  have hdelta := current_mixed_prelude_incoming_function_delta base state vm operations cnfNussleinEmptyStore
  have ht : cnfPreludeTaggedReserved initial.2.1 (fun _ => none) := by
    intro name value heV
    cases heV
  have hz : ∀ name value,(fun _ : String => (none : Option PesTaggedMetadata)) name=some value → initial.2.2.2.1 name=none := by
    intro name value heV
    cases heV
  have hmT : cnfPreludeTaggedConsistent (fun _ => none) x := by
    intro name value heV
    cases heV
  have hass := current_cnf_nusslein_mixed_source_assembly base initial rows hw hv hc hdelta.1 hs hi hn
    initialKeys variableKeys hkeys hdi hda normalKeys enumerate hr hd groupKeys dictionaryKeys hk
    (fun _ => none) ht hz x (hdelta.2.1 x) hmT hnormal hgroup hdomain hdict
  have hlower := hass.2.2.2.2.1 x (fun _ _ => rfl)
  have hcost : cnfSignedViolationCost rows (fun key => x ((initial.2.2.1 key).getD ""))=
      cnfSignedViolationCost rows (fun key => original ((vm key).getD "")) := by
    apply current_mixed_source_original_clause_cost base used vm operations rows _ x original hx
    intro row hrow lit hlit
    exact hrows _ (List.mem_map.mpr ⟨row,hrow,rfl⟩) _ (List.mem_map.mpr ⟨lit,hlit,rfl⟩)
  change pesNamedFiniteEnergy names initial.2.2.2.2 x+
    cnfSignedViolationCost rows (fun key => x ((initial.2.2.1 key).getD ""))≤
      pesNamedFiniteEnergy names returned.2.2.2 x at hlower
  simpa only [hcost] using hlower

end CryptoQUBO
