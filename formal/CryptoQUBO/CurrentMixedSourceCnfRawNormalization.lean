module
public import CryptoQUBO.CurrentMixedSourceCnfTotal
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def MixedSourceRawCnfCorrect
    (base : Nat) (used : List String) (vm : Nat → Option String)
    (maps : List MixedSourceMap) (operations : List MixedPreludeOperation)
    (raw rows : List (List Int)) (variableKeys : List Nat)
    (normalKeys : List (Finset Int)) (enumerate : Finset Int → List Int)
    (groupKeys : List (List Int) → List (Finset Int))
    (dictionaryKeys : List (String × String)) : Prop :=
    let state := cnfPreludeEmptyState used
    let afterPrelude := mixedPreludeCallerRun state operations
    let initial := mixedPreludeIncomingState base state vm operations cnfNussleinEmptyStore
    let result := cnfNussleinLongPhase base (rows.map (List.map cnfNussleinNumericLiteral)) initial
    let terminalRows := cnfNormalizeWithKeys normalKeys enumerate
    let normalizeGroup := fun group => cnfNormalizeWithKeys (groupKeys group) enumerate
    let groups := cnfNussleinFinderGroups terminalRows normalizeGroup
    let names := cnfCommonTraceNames result.1.2.1 0 (groups.map List.length).sum
    let returned := cnfNussleinReturnedState
      (cnfNussleinSourceFinal variableKeys result.1 terminalRows normalizeGroup dictionaryKeys)
    ∀ original : String → Bool,
      ((∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
          pesNamedFiniteEnergy names returned.2.2.2 x=0) ↔
        (∀ map∈maps,MixedSourceSatisfied original map) ∧
          (∀ row∈raw,cnfSignedTruth row (fun key => original ((vm key).getD ""))=true)) ∧
      (((∀ map∈maps,MixedSourceSatisfied original map) ∧
          (∀ row∈raw,cnfSignedTruth row (fun key => original ((vm key).getD ""))=true)) →
        ∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
          pesNamedFiniteEnergy names returned.2.2.2 x=0 ∧
          cnfPreludeTaggedConsistent (cnfMixedMetadata afterPrelude.dictionary.values returned.2.2.1) x) ∧
      (∀ x : String → Bool,(∀ name∈used,x name=original name) →
        0≤pesNamedFiniteEnergy names returned.2.2.2 x)

theorem current_mixed_source_raw_cnf_correct_of_normalized
    (base : Nat) (used : List String) (vm : Nat → Option String)
    (maps : List MixedSourceMap) (operations : List MixedPreludeOperation)
    (raw : List (List Int)) (entryKeys : List (Finset Int))
    (hp : entryKeys.Perm (cnfNormalizationKeys raw)) (enumerate : Finset Int → List Int)
    (hr : ∀ key∈entryKeys,(enumerate key).toFinset=key)
    (variableKeys : List Nat) (normalKeys : List (Finset Int))
    (groupKeys : List (List Int) → List (Finset Int)) (dictionaryKeys : List (String × String))
    (hc : MixedSourceCnfCorrect base used vm maps operations (cnfNormalizeWithKeys entryKeys enumerate)
      variableKeys normalKeys enumerate groupKeys dictionaryKeys) :
    MixedSourceRawCnfCorrect base used vm maps operations raw (cnfNormalizeWithKeys entryKeys enumerate)
      variableKeys normalKeys enumerate groupKeys dictionaryKeys := by
  intro original
  have h := hc original
  have ht := current_cnf_normalize_with_keys_truth raw entryKeys hp enumerate hr (fun key => original ((vm key).getD ""))
  exact ⟨h.1.trans (and_congr Iff.rfl ht),(fun ho => h.2.1 ⟨ho.1,ht.mpr ho.2⟩),h.2.2⟩

end CryptoQUBO
