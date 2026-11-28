module
public import CryptoQUBO.CurrentMixedSourceCnfRawNormalization
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_mixed_source_raw_cnf_total_zero_set
    (used : List String) (vm : Nat → Option String)
    (limit : Option Nat) (maps : List MixedSourceMap)
    (hl : ∀ bound,limit=some bound → 3≤bound)
    (hinputs : ∀ map∈maps,∀ name∈mixedSourceWires map,name∈used)
    (hproviders : ∀ map∈maps,MixedSourceProvider map)
    (hvm : ∀ key name,vm key=some name → name∈used)
    (raw : List (List Int)) (oldVariableKeys : List Nat)
    (hkeys : ∀ key,vm key≠none → key∈oldVariableKeys)
    (hsourceRows : ∀ row∈raw,∀ lit∈row,∃ name,vm lit.natAbs=some name)
    (hn : ∀ row∈raw,∀ lit∈row,lit≠0)
    (entryKeys : List (Finset Int)) (hp : entryKeys.Perm (cnfNormalizationKeys raw))
    (enumerate : Finset Int → List Int)
    (hr : ∀ key,(enumerate key).toFinset=key) (hd : ∀ key,(enumerate key).Nodup) :
    let rows := cnfNormalizeWithKeys entryKeys enumerate
    let base := cnfCallerSourceBase rows oldVariableKeys
    ∃ operations : List MixedPreludeOperation,∃ variableKeys : List Nat,∃ normalKeys : List (Finset Int),
      ∃ groupKeys : List (List Int) → List (Finset Int),∃ dictionaryKeys : List (String × String),
        mixedSourceOperations limit (cnfPreludeEmptyState used) maps=some operations ∧
        MixedSourceCnfEnumerationValid base used vm operations rows variableKeys normalKeys enumerate groupKeys dictionaryKeys ∧
        MixedSourceCnfCorrect base used vm maps operations rows variableKeys normalKeys enumerate groupKeys dictionaryKeys ∧
        MixedSourceRawCnfCorrect base used vm maps operations raw rows variableKeys normalKeys enumerate groupKeys dictionaryKeys := by
  intro rows base
  have hr' : ∀ key∈entryKeys,(enumerate key).toFinset=key := fun key _ => hr key
  have hd' : ∀ key∈entryKeys,(enumerate key).Nodup := fun key _ => hd key
  have hs := (current_cnf_normalize_with_keys_outer_nodup raw entryKeys hp enumerate hr').2
  have hi := current_cnf_normalize_with_keys_inner_nodup entryKeys enumerate hd'
  have hn' := current_cnf_nusslein_normalized_initial_nonzero raw entryKeys hp enumerate hr' hn
  have hlookup := current_cnf_nusslein_normalized_initial_inputs raw entryKeys hp enumerate hr' vm hsourceRows
  obtain ⟨operations,he,hw⟩ := current_mixed_source_cnf_total_enumerated_zero_set used vm limit maps hl hinputs hproviders hvm
    rows oldVariableKeys hkeys hlookup hs hi hn'
  obtain ⟨variableKeys,normalKeys,groupKeys,dictionaryKeys,hvalid,hcorrect⟩ := hw enumerate hr hd
  exact ⟨operations,variableKeys,normalKeys,groupKeys,dictionaryKeys,he,hvalid,hcorrect,
    current_mixed_source_raw_cnf_correct_of_normalized base used vm maps operations raw entryKeys hp enumerate hr'
      variableKeys normalKeys groupKeys dictionaryKeys hcorrect⟩

theorem current_mixed_source_raw_cnf_closed_zero_set
    (used : List String) (vm : Nat → Option String)
    (limit : Option Nat) (maps : List MixedSourceMap)
    (hl : ∀ bound,limit=some bound → 3≤bound)
    (hinputs : ∀ map∈maps,∀ name∈mixedSourceWires map,name∈used)
    (hproviders : ∀ map∈maps,MixedSourceProvider map)
    (hvm : ∀ key name,vm key=some name → name∈used)
    (raw : List (List Int)) (oldVariableKeys : List Nat)
    (hkeys : ∀ key,vm key≠none → key∈oldVariableKeys)
    (hsourceRows : ∀ row∈raw,∀ lit∈row,∃ name,vm lit.natAbs=some name)
    (hn : ∀ row∈raw,∀ lit∈row,lit≠0) :
    ∃ entryKeys : List (Finset Int),∃ enumerate : Finset Int → List Int,
      ∃ operations : List MixedPreludeOperation,∃ variableKeys : List Nat,∃ normalKeys : List (Finset Int),
        ∃ groupKeys : List (List Int) → List (Finset Int),∃ dictionaryKeys : List (String × String),
          entryKeys.Perm (cnfNormalizationKeys raw) ∧
          (∀ key,(enumerate key).toFinset=key) ∧ (∀ key,(enumerate key).Nodup) ∧
          mixedSourceOperations limit (cnfPreludeEmptyState used) maps=some operations ∧
          let rows := cnfNormalizeWithKeys entryKeys enumerate
          let base := cnfCallerSourceBase rows oldVariableKeys
          MixedSourceCnfEnumerationValid base used vm operations rows variableKeys normalKeys enumerate groupKeys dictionaryKeys ∧
          MixedSourceCnfCorrect base used vm maps operations rows variableKeys normalKeys enumerate groupKeys dictionaryKeys ∧
          MixedSourceRawCnfCorrect base used vm maps operations raw rows variableKeys normalKeys enumerate groupKeys dictionaryKeys := by
  obtain ⟨operations,variableKeys,normalKeys,groupKeys,dictionaryKeys,he,hvalid,hcorrect,hraw⟩ :=
    current_mixed_source_raw_cnf_total_zero_set used vm limit maps hl hinputs hproviders hvm raw oldVariableKeys
      hkeys hsourceRows hn (cnfNormalizationKeys raw) (List.Perm.refl _) Finset.toList Finset.toList_toFinset Finset.nodup_toList
  exact ⟨cnfNormalizationKeys raw,Finset.toList,operations,variableKeys,normalKeys,groupKeys,dictionaryKeys,
    List.Perm.refl _,Finset.toList_toFinset,Finset.nodup_toList,he,hvalid,hcorrect,hraw⟩

end CryptoQUBO
