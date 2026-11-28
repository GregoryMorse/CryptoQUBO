module
public import CryptoQUBO.CurrentCnfNussleinSourceEmpty
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_normalized_source_minimum
    (raw : List (List Int)) (keys : List (Finset Int))
    (hp : keys.Perm (cnfNormalizationKeys raw)) (enumerate : Finset Int → List Int)
    (hr : ∀ key∈keys,(enumerate key).toFinset=key) (hd : ∀ key∈keys,(enumerate key).Nodup)
    (hn : ∀ row∈raw,∀ lit∈row,lit≠0)
    (initialKeys variableKeys : List Nat) (used : List String) (vm : Nat → Option String)
    (hkeys : ∀ key,vm key≠none → key∈initialKeys)
    (hv : ∀ key name,vm key=some name → name∈used)
    (hinputs : ∀ row∈raw,∀ lit∈row,∃ name,vm lit.natAbs=some name)
    (normalizeGroup : List (List Int) → List (List Int)) (original : String → Bool) :
    let rows := cnfNormalizeWithKeys keys enumerate
    let base := cnfCallerSourceBase rows initialKeys
    let result := cnfNussleinLongPhase base (rows.map (List.map cnfNussleinNumericLiteral)) (cnfNussleinSourceInitial used vm)
    let terminalRows := result.2.map (List.map cnfNussleinSignedLiteral)
    let groups := cnfNussleinFinderGroups terminalRows normalizeGroup
    let names := cnfCommonTraceNames result.1.2.1 0 (groups.map List.length).sum
    let final := cnfNussleinFilteredCaller variableKeys result.1.2.1 result.1.2.2.1 result.1.2.2.2.1
      terminalRows normalizeGroup result.1.2.2.2.2
    let minimum := cnfSignedViolationCost rows (fun key => original ((vm key).getD ""))
    (∀ g∈cnfCommonFilteredFind terminalRows (fun _ => false),(normalizeGroup g.2).Perm g.2) →
    (∀ x : String → Bool,(∀ name∈used,x name=original name) →
      minimum≤pesNamedFiniteEnergy names final.2.2.2.2 x) ∧
    (∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      pesNamedFiniteEnergy names final.2.2.2.2 x=minimum ∧
      cnfNussleinLongMetadataConsistent final.2.2.2.1 x) := by
  intro rows base result terminalRows groups names final minimum hgroup
  have h := current_cnf_nusslein_long_all_metadata_minimum base variableKeys rows (cnfNussleinSourceInitial used vm)
    (current_cnf_nusslein_source_initial_well_formed rows initialKeys used vm hkeys hv)
    (current_cnf_nusslein_normalized_initial_valid raw keys hp enumerate hr initialKeys used vm hv hinputs)
    (current_cnf_normalize_with_keys_outer_nodup raw keys hp enumerate hr).1
    (current_cnf_normalize_with_keys_inner_nodup keys enumerate hd)
    (current_cnf_nusslein_normalized_initial_nonzero raw keys hp enumerate hr hn)
    normalizeGroup original (current_cnf_nusslein_source_initial_metadata used vm original) hgroup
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
