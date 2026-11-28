module
public import CryptoQUBO.CurrentCnfPreludeCnfZeroSet
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_prelude_source_total_zero_set
    (used : List String) (vm : Nat → Option String)
    (limit : Option Nat) (maps : List (Bool × List String × String))
    (hl : ∀ bound,limit=some bound → 3≤bound)
    (hinputs : ∀ row∈cnfPreludeSourceRows maps,∀ p∈row,p.2∈used)
    (hvm : ∀ key name,vm key=some name → name∈used)
    (rows : List (List Int))
    (oldVariableKeys : List Nat)
    (hkeys : ∀ key,vm key≠none → key∈oldVariableKeys)
    (hsourceRows : ∀ row∈rows,∀ lit∈row,∃ name,vm lit.natAbs=some name)
    (hs : (rows.map List.toFinset).Nodup) (hi : ∀ row∈rows,row.Nodup)
    (hn : ∀ row∈rows,∀ lit∈row,lit≠0)
    (variableKeys : List Nat) (hda : variableKeys.Nodup)
    (normalKeys : List (Finset Int)) (enumerate : Finset Int → List Int)
    (hr : ∀ key,(enumerate key).toFinset=key) (hd : ∀ key,(enumerate key).Nodup)
    (groupKeys : List (List Int) → List (Finset Int))
    (dictionaryKeys : List (String × String)) (hk : dictionaryKeys.Nodup)
    :
    ∃ operations : List PesLiteralCallerOperation,
    cnfPreludeSourceFamilyOperations limit (cnfPreludeEmptyState used) (cnfPreludeSourceRows maps)=some operations ∧
    let base := cnfCallerSourceBase rows oldVariableKeys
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
    ∀ original : String → Bool,
      ((∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
          pesNamedFiniteEnergy names returned.2.2.2 x=0) ↔
        (∀ row∈cnfPreludeSourceRows maps,pesCallerSignedCount row original%2=1) ∧
          (∀ row∈rows,cnfSignedTruth row (fun key => original ((vm key).getD ""))=true)) ∧
      (((∀ row∈cnfPreludeSourceRows maps,pesCallerSignedCount row original%2=1) ∧
          (∀ row∈rows,cnfSignedTruth row (fun key => original ((vm key).getD ""))=true)) →
        ∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
          pesNamedFiniteEnergy names returned.2.2.2 x=0 ∧
          cnfPreludeTaggedConsistent (cnfMixedMetadata afterPrelude.dictionary.values returned.2.2.1) x) ∧
      (∀ x : String → Bool,(∀ name∈used,x name=original name) →
        0≤pesNamedFiniteEnergy names returned.2.2.2 x) := by
  obtain ⟨operations,he⟩ := current_cnf_prelude_source_family_total limit hl
    (cnfPreludeEmptyState used) (cnfPreludeSourceRows maps)
  refine ⟨operations,he,?_⟩
  have hbase := current_cnf_prelude_source_fixed_base_contracts rows oldVariableKeys used vm hkeys hvm hsourceRows
  exact current_cnf_prelude_cnf_source_zero_set (cnfCallerSourceBase rows oldVariableKeys) used vm limit maps operations
    he hinputs hbase.1 hvm rows hbase.2 hs hi hn variableKeys hda normalKeys enumerate hr hd groupKeys dictionaryKeys hk

end CryptoQUBO
