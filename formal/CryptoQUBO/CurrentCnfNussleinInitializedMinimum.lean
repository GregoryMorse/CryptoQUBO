module
public import CryptoQUBO.CurrentCnfNussleinSourceMinimum
public import CryptoQUBO.CurrentCnfNussleinDoubleNormalizedMinimum
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_initialized_double_minimum
    (raw : List (List Int)) (keys : List (Finset Int))
    (hp : keys.Perm (cnfNormalizationKeys raw)) (enumerate : Finset Int → List Int)
    (hr : ∀ key,(enumerate key).toFinset=key) (hd : ∀ key,(enumerate key).Nodup)
    (hn : ∀ row∈raw,∀ lit∈row,lit≠0)
    (initialKeys variableKeys : List Nat) (used : List String) (vm : Nat → Option String)
    (hkeys : ∀ key,vm key≠none → key∈initialKeys)
    (hv : ∀ key name,vm key=some name → name∈used)
    (hinputs : ∀ row∈raw,∀ lit∈row,∃ name,vm lit.natAbs=some name)
    (normalKeys : List (Finset Int)) (groupKeys : List (List Int) → List (Finset Int))
    (original : String → Bool) :
    let rows := cnfNormalizeWithKeys keys enumerate
    let base := cnfCallerSourceBase rows initialKeys
    let result := cnfNussleinLongPhase base (rows.map (List.map cnfNussleinNumericLiteral)) (cnfNussleinSourceInitial used vm)
    let rawTerminal := result.2.map (List.map cnfNussleinSignedLiteral)
    let terminalRows := cnfNormalizeWithKeys normalKeys enumerate
    let normalizeGroup := fun group => cnfNormalizeWithKeys (groupKeys group) enumerate
    let groups := cnfNussleinFinderGroups terminalRows normalizeGroup
    let names := cnfCommonTraceNames result.1.2.1 0 (groups.map List.length).sum
    let final := cnfNussleinFilteredCaller variableKeys result.1.2.1 result.1.2.2.1 result.1.2.2.2.1
      terminalRows normalizeGroup result.1.2.2.2.2
    let minimum := cnfSignedViolationCost rows (fun key => original ((vm key).getD ""))
    normalKeys.Perm (cnfNormalizationKeys rawTerminal) →
    (∀ g∈cnfCommonFilteredFind terminalRows (fun _ => false),(groupKeys g.2).Perm (cnfNormalizationKeys g.2)) →
    (∀ x : String → Bool,(∀ name∈used,x name=original name) →
      minimum≤pesNamedFiniteEnergy names final.2.2.2.2 x) ∧
    (∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      pesNamedFiniteEnergy names final.2.2.2.2 x=minimum ∧
      cnfNussleinLongMetadataConsistent final.2.2.2.1 x) := by
  intro rows base result rawTerminal terminalRows normalizeGroup groups names final minimum hnormal hgroup
  have h := current_cnf_nusslein_double_normalized_same_enumerator_minimum base variableKeys rows
    (cnfNussleinSourceInitial used vm)
    (current_cnf_nusslein_source_initial_well_formed rows initialKeys used vm hkeys hv)
    (current_cnf_nusslein_normalized_initial_valid raw keys hp enumerate (fun key _ => hr key) initialKeys used vm hv hinputs)
    (current_cnf_normalize_with_keys_outer_nodup raw keys hp enumerate (fun key _ => hr key)).2
    (current_cnf_normalize_with_keys_inner_nodup keys enumerate (fun key _ => hd key))
    (current_cnf_nusslein_normalized_initial_nonzero raw keys hp enumerate (fun key _ => hr key) hn)
    normalKeys enumerate groupKeys original (current_cnf_nusslein_source_initial_metadata used vm original)
    hnormal (fun key _ => hr key) (fun key _ => hd key) hgroup
  change (∀ x : String → Bool,(∀ name∈used,x name=original name) →
      pesNamedFiniteEnergy names (cnfNussleinSourceInitial used vm).2.2.2.2 original+minimum≤
        pesNamedFiniteEnergy names final.2.2.2.2 x) ∧
    (∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      pesNamedFiniteEnergy names final.2.2.2.2 x=
        pesNamedFiniteEnergy names (cnfNussleinSourceInitial used vm).2.2.2.2 original+minimum ∧
      cnfNussleinLongMetadataConsistent final.2.2.2.1 x) at h
  rw [current_cnf_nusslein_source_initial_energy,zero_add] at h
  exact h

end CryptoQUBO
