module
public import CryptoQUBO.CurrentCnfNussleinInitializedDomain
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_initialized_source_assembly
    (raw : List (List Int)) (keys : List (Finset Int))
    (hp : keys.Perm (cnfNormalizationKeys raw)) (enumerate : Finset Int → List Int)
    (hr : ∀ key,(enumerate key).toFinset=key) (hd : ∀ key,(enumerate key).Nodup)
    (hn : ∀ row∈raw,∀ lit∈row,lit≠0)
    (initialKeys variableKeys : List Nat) (used : List String) (vm : Nat → Option String)
    (hkeys : ∀ key,vm key≠none ↔ key∈initialKeys) (hi : initialKeys.Nodup) (ha : variableKeys.Nodup)
    (hv : ∀ key name,vm key=some name → name∈used)
    (hinputs : ∀ row∈raw,∀ lit∈row,∃ name,vm lit.natAbs=some name)
    (normalKeys : List (Finset Int)) (groupKeys : List (List Int) → List (Finset Int))
    (dictionaryKeys : List (String × String)) (hk : dictionaryKeys.Nodup) (original : String → Bool) :
    let rows := cnfNormalizeWithKeys keys enumerate
    let base := cnfCallerSourceBase rows initialKeys
    let result := cnfNussleinLongPhase base (rows.map (List.map cnfNussleinNumericLiteral)) (cnfNussleinSourceInitial used vm)
    let rawTerminal := result.2.map (List.map cnfNussleinSignedLiteral)
    let terminalRows := cnfNormalizeWithKeys normalKeys enumerate
    let normalizeGroup := fun group => cnfNormalizeWithKeys (groupKeys group) enumerate
    let groups := cnfNussleinFinderGroups terminalRows normalizeGroup
    let names := cnfCommonTraceNames result.1.2.1 0 (groups.map List.length).sum
    let accumulated := cnfNussleinFilteredCaller variableKeys result.1.2.1 result.1.2.2.1 result.1.2.2.2.1
      terminalRows normalizeGroup result.1.2.2.2.2
    let final := cnfNussleinSeparateCaller variableKeys result.1.2.1 result.1.2.2.1 result.1.2.2.2.1
      result.1.2.2.2.2 terminalRows normalizeGroup dictionaryKeys
    let minimum := cnfSignedViolationCost rows (fun key => original ((vm key).getD ""))
    normalKeys.Perm (cnfNormalizationKeys rawTerminal) →
    (∀ g∈cnfCommonFilteredFind terminalRows (fun _ => false),(groupKeys g.2).Perm (cnfNormalizationKeys g.2)) →
    (∀ key,result.1.2.2.1 key≠none ↔ key∈variableKeys) →
    (∀ key,key∈dictionaryKeys ↔ (cnfNussleinFilteredCaller variableKeys result.1.2.1 result.1.2.2.1
      (fun _ => none) terminalRows normalizeGroup cnfNussleinEmptyStore).2.2.2.2.entries key≠none) →
    final=accumulated ∧
    variableKeys.Perm (cnfNussleinFinalNumericDomain base 0 result.1.1 initialKeys) ∧
    (∀ key,result.1.2.2.1 key≠none → key≤cnfCallerSourceBase terminalRows variableKeys) ∧
    (∀ x : String → Bool,(∀ name∈used,x name=original name) →
      minimum≤pesNamedFiniteEnergy names final.2.2.2.2 x) ∧
    (∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      pesNamedFiniteEnergy names final.2.2.2.2 x=minimum ∧
      cnfNussleinLongMetadataConsistent final.2.2.2.1 x) := by
  intro rows base result rawTerminal terminalRows normalizeGroup groups names accumulated final minimum
    hnormal hgroup hdomain hdict
  have he : final=accumulated := current_cnf_nusslein_separate_actual_dictionary variableKeys
    result.1.2.1 result.1.2.2.1 result.1.2.2.2.1 result.1.2.2.2.2
    (current_cnf_nusslein_initialized_store_canonical rows initialKeys used vm)
    terminalRows normalizeGroup dictionaryKeys hk hdict
  obtain ⟨hperm,hbound⟩ := current_cnf_nusslein_initialized_actual_domain rows initialKeys variableKeys used vm hkeys hi hv ha hdomain
  have hmin := current_cnf_nusslein_initialized_double_minimum raw keys hp enumerate hr hd hn
    initialKeys variableKeys used vm (fun key h => (hkeys key).mp h) hv hinputs normalKeys groupKeys original hnormal hgroup
  refine ⟨he,hperm,hbound terminalRows,?_⟩
  rw [he]
  exact hmin

end CryptoQUBO
