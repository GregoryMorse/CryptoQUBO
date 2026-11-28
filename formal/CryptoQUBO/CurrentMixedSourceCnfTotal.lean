module
public import CryptoQUBO.CurrentMixedSourceCnfEnumeration
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

set_option maxHeartbeats 800000 in
theorem current_mixed_source_cnf_enumerated_zero_set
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
    (enumerate : Finset Int → List Int)
    (hr : ∀ key,(enumerate key).toFinset=key) (hd : ∀ key,(enumerate key).Nodup) :
    ∃ variableKeys : List Nat,∃ normalKeys : List (Finset Int),
      ∃ groupKeys : List (List Int) → List (Finset Int),∃ dictionaryKeys : List (String × String),
        MixedSourceCnfEnumerationValid base used vm operations rows variableKeys normalKeys enumerate groupKeys dictionaryKeys ∧
        MixedSourceCnfCorrect base used vm maps operations rows variableKeys normalKeys enumerate groupKeys dictionaryKeys := by
  let state := cnfPreludeEmptyState used
  let initial := mixedPreludeIncomingState base state vm operations cnfNussleinEmptyStore
  let result := cnfNussleinLongPhase base (rows.map (List.map cnfNussleinNumericLiteral)) initial
  let normalKeys := cnfNormalizationKeys (result.2.map (List.map cnfNussleinSignedLiteral))
  let terminalRows := cnfNormalizeWithKeys normalKeys enumerate
  let groupKeys := cnfNormalizationKeys
  let normalizeGroup := fun group => cnfNormalizeWithKeys (groupKeys group) enumerate
  have hw := current_mixed_source_empty_incoming_well_formed base used vm limit maps operations he hinputs hproviders hb hvm
  obtain ⟨initialKeys,hdi,hkeys⟩ := current_mixed_prelude_incoming_exact_map_domain base state vm operations
    cnfNussleinEmptyStore (by change (0 : Int)≤0; omega) (by simpa [state,cnfPreludeEmptyState] using hb)
  obtain ⟨variableKeys,dictionaryKeys,hda,hk,hdomain,hdict⟩ := current_cnf_source_final_domains_exist base
    (rows.map (List.map cnfNussleinNumericLiteral)) initial initialKeys hw hkeys hdi terminalRows normalizeGroup
  refine ⟨variableKeys,normalKeys,groupKeys,dictionaryKeys,⟨hda,hk,List.Perm.refl _,fun _ _ => List.Perm.refl _,hdomain,hdict⟩,?_⟩
  exact current_mixed_source_cnf_source_zero_set base used vm limit maps operations he hinputs hproviders hb hvm
    rows hrows hs hi hn variableKeys hda normalKeys enumerate hr hd groupKeys dictionaryKeys hk
    (List.Perm.refl _) (fun _ _ => List.Perm.refl _) hdomain hdict

theorem current_mixed_source_cnf_total_enumerated_zero_set
    (used : List String) (vm : Nat → Option String)
    (limit : Option Nat) (maps : List MixedSourceMap)
    (hl : ∀ bound,limit=some bound → 3≤bound)
    (hinputs : ∀ map∈maps,∀ name∈mixedSourceWires map,name∈used)
    (hproviders : ∀ map∈maps,MixedSourceProvider map)
    (hvm : ∀ key name,vm key=some name → name∈used)
    (rows : List (List Int)) (oldVariableKeys : List Nat)
    (hkeys : ∀ key,vm key≠none → key∈oldVariableKeys)
    (hsourceRows : ∀ row∈rows,∀ lit∈row,∃ name,vm lit.natAbs=some name)
    (hs : (rows.map List.toFinset).Nodup) (hi : ∀ row∈rows,row.Nodup)
    (hn : ∀ row∈rows,∀ lit∈row,lit≠0) :
    ∃ operations : List MixedPreludeOperation,
      mixedSourceOperations limit (cnfPreludeEmptyState used) maps=some operations ∧
      ∀ enumerate : Finset Int → List Int,
        (∀ key,(enumerate key).toFinset=key) → (∀ key,(enumerate key).Nodup) →
        ∃ variableKeys : List Nat,∃ normalKeys : List (Finset Int),
          ∃ groupKeys : List (List Int) → List (Finset Int),∃ dictionaryKeys : List (String × String),
            MixedSourceCnfEnumerationValid (cnfCallerSourceBase rows oldVariableKeys) used vm operations rows
              variableKeys normalKeys enumerate groupKeys dictionaryKeys ∧
            MixedSourceCnfCorrect (cnfCallerSourceBase rows oldVariableKeys) used vm maps operations rows
              variableKeys normalKeys enumerate groupKeys dictionaryKeys := by
  obtain ⟨operations,he⟩ := current_mixed_source_total limit hl (cnfPreludeEmptyState used) maps
  refine ⟨operations,he,?_⟩
  intro enumerate hr hd
  have hbase := current_cnf_prelude_source_fixed_base_contracts rows oldVariableKeys used vm hkeys hvm hsourceRows
  exact current_mixed_source_cnf_enumerated_zero_set (cnfCallerSourceBase rows oldVariableKeys) used vm limit maps operations
    he hinputs hproviders hbase.1 hvm rows hbase.2 hs hi hn enumerate hr hd

theorem current_mixed_source_cnf_closed_zero_set
    (used : List String) (vm : Nat → Option String)
    (limit : Option Nat) (maps : List MixedSourceMap)
    (hl : ∀ bound,limit=some bound → 3≤bound)
    (hinputs : ∀ map∈maps,∀ name∈mixedSourceWires map,name∈used)
    (hproviders : ∀ map∈maps,MixedSourceProvider map)
    (hvm : ∀ key name,vm key=some name → name∈used)
    (rows : List (List Int)) (oldVariableKeys : List Nat)
    (hkeys : ∀ key,vm key≠none → key∈oldVariableKeys)
    (hsourceRows : ∀ row∈rows,∀ lit∈row,∃ name,vm lit.natAbs=some name)
    (hs : (rows.map List.toFinset).Nodup) (hi : ∀ row∈rows,row.Nodup)
    (hn : ∀ row∈rows,∀ lit∈row,lit≠0) :
    ∃ operations : List MixedPreludeOperation,∃ enumerate : Finset Int → List Int,
      ∃ variableKeys : List Nat,∃ normalKeys : List (Finset Int),
        ∃ groupKeys : List (List Int) → List (Finset Int),∃ dictionaryKeys : List (String × String),
          mixedSourceOperations limit (cnfPreludeEmptyState used) maps=some operations ∧
          (∀ key,(enumerate key).toFinset=key) ∧ (∀ key,(enumerate key).Nodup) ∧
          MixedSourceCnfEnumerationValid (cnfCallerSourceBase rows oldVariableKeys) used vm operations rows
            variableKeys normalKeys enumerate groupKeys dictionaryKeys ∧
          MixedSourceCnfCorrect (cnfCallerSourceBase rows oldVariableKeys) used vm maps operations rows
            variableKeys normalKeys enumerate groupKeys dictionaryKeys := by
  obtain ⟨operations,he,hw⟩ := current_mixed_source_cnf_total_enumerated_zero_set used vm limit maps hl hinputs hproviders hvm
    rows oldVariableKeys hkeys hsourceRows hs hi hn
  obtain ⟨variableKeys,normalKeys,groupKeys,dictionaryKeys,hvalid,hcorrect⟩ := hw Finset.toList Finset.toList_toFinset Finset.nodup_toList
  exact ⟨operations,Finset.toList,variableKeys,normalKeys,groupKeys,dictionaryKeys,he,
    Finset.toList_toFinset,Finset.nodup_toList,hvalid,hcorrect⟩

end CryptoQUBO
