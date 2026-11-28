module
public import CryptoQUBO.CurrentMixedSourceCnfZeroSet
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def MixedSourceCnfCorrect
    (base : Nat) (used : List String) (vm : Nat → Option String)
    (maps : List MixedSourceMap) (operations : List MixedPreludeOperation)
    (rows : List (List Int)) (variableKeys : List Nat)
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
          (∀ row∈rows,cnfSignedTruth row (fun key => original ((vm key).getD ""))=true)) ∧
      (((∀ map∈maps,MixedSourceSatisfied original map) ∧
          (∀ row∈rows,cnfSignedTruth row (fun key => original ((vm key).getD ""))=true)) →
        ∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
          pesNamedFiniteEnergy names returned.2.2.2 x=0 ∧
          cnfPreludeTaggedConsistent (cnfMixedMetadata afterPrelude.dictionary.values returned.2.2.1) x) ∧
      (∀ x : String → Bool,(∀ name∈used,x name=original name) →
        0≤pesNamedFiniteEnergy names returned.2.2.2 x)

def MixedSourceCnfEnumerationValid
    (base : Nat) (used : List String) (vm : Nat → Option String)
    (operations : List MixedPreludeOperation)
    (rows : List (List Int)) (variableKeys : List Nat)
    (normalKeys : List (Finset Int)) (enumerate : Finset Int → List Int)
    (groupKeys : List (List Int) → List (Finset Int))
    (dictionaryKeys : List (String × String)) : Prop :=
    let state := cnfPreludeEmptyState used
    let initial := mixedPreludeIncomingState base state vm operations cnfNussleinEmptyStore
    let result := cnfNussleinLongPhase base (rows.map (List.map cnfNussleinNumericLiteral)) initial
    let rawTerminal := result.2.map (List.map cnfNussleinSignedLiteral)
    let terminalRows := cnfNormalizeWithKeys normalKeys enumerate
    let normalizeGroup := fun group => cnfNormalizeWithKeys (groupKeys group) enumerate
    variableKeys.Nodup ∧ dictionaryKeys.Nodup ∧
    normalKeys.Perm (cnfNormalizationKeys rawTerminal) ∧
    (∀ g∈cnfCommonFilteredFind terminalRows (fun _ => false),(groupKeys g.2).Perm (cnfNormalizationKeys g.2)) ∧
    (∀ key,result.1.2.2.1 key≠none ↔ key∈variableKeys) ∧
    (∀ key,key∈dictionaryKeys ↔ (cnfNussleinFilteredCaller variableKeys result.1.2.1 result.1.2.2.1
      (fun _ => none) terminalRows normalizeGroup cnfNussleinEmptyStore).2.2.2.2.entries key≠none)

theorem current_cnf_source_final_domains_exist (base : Nat)
    (rows : List (List (Bool × Nat))) (initial : CnfNussleinLongState)
    (initialKeys : List Nat) (hw : cnfNussleinLongWellFormed base initial)
    (hkeys : ∀ key,initial.2.2.1 key≠none ↔ key∈initialKeys) (hi : initialKeys.Nodup)
    (terminalRows : List (List Int)) (normalizeGroup : List (List Int) → List (List Int)) :
    let result := cnfNussleinLongPhase base rows initial
    ∃ variableKeys : List Nat,∃ dictionaryKeys : List (String × String),
      variableKeys.Nodup ∧ dictionaryKeys.Nodup ∧
      (∀ key,result.1.2.2.1 key≠none ↔ key∈variableKeys) ∧
      (∀ key,key∈dictionaryKeys ↔ (cnfNussleinFilteredCaller variableKeys result.1.2.1 result.1.2.2.1
        (fun _ => none) terminalRows normalizeGroup cnfNussleinEmptyStore).2.2.2.2.entries key≠none) := by
  intro result
  let variableKeys := cnfNussleinFinalNumericDomain base initial.1 result.1.1 initialKeys
  have hv : variableKeys.Nodup := current_cnf_nusslein_final_domain_nodup base initial.1 result.1.1 initialKeys hi (by
    intro key hk
    have hm := (hkeys key).mpr hk
    cases he : initial.2.2.1 key with
    | none => exact False.elim (hm he)
    | some name => exact hw.1 key name he)
  obtain ⟨dictionaryKeys,hd,he⟩ := current_cnf_nusslein_delta_finite_domain variableKeys result.1.2.1
    result.1.2.2.1 terminalRows normalizeGroup
  exact ⟨variableKeys,dictionaryKeys,hv,hd,
    current_cnf_nusslein_phase_numeric_domain_exact base rows initial initialKeys hkeys,he⟩

end CryptoQUBO
