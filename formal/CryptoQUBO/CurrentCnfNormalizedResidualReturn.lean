module
public import CryptoQUBO.CurrentCnfResidualReturn
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_normalized_residual_input_guards
    (used : List String) (vm : Nat → Option String) (raw : List (List Int))
    (keys : List (Finset Int)) (hk : keys.Perm (cnfNormalizationKeys raw))
    (enumerate : Finset Int → List Int) (hr : ∀ key∈keys,(enumerate key).toFinset=key)
    (hd : ∀ key∈keys,(enumerate key).Nodup)
    (hn : ∀ row∈raw,∀ lit∈row,lit≠0)
    (hi : ∀ row∈raw,∀ lit∈row,∃ name,vm lit.natAbs=some name ∧ name∈used) :
    let rows := cnfNormalizeWithKeys keys enumerate
    rows.Nodup ∧ (∀ row∈rows,row.Nodup) ∧
      (∀ row∈rows,∀ lit∈row,lit≠0) ∧
      (∀ row∈rows,∀ lit∈row,∃ name,vm lit.natAbs=some name ∧ name∈used) := by
  intro rows
  refine ⟨(current_cnf_normalize_with_keys_outer_nodup raw keys hk enumerate hr).1,
    current_cnf_normalize_with_keys_inner_nodup keys enumerate hd,?_,?_⟩
  · intro row hm lit ht
    obtain ⟨original,ho,hl⟩ := current_cnf_normalize_with_keys_literal raw keys hk enumerate hr row hm lit ht
    exact hn original ho lit hl
  · intro row hm lit ht
    obtain ⟨original,ho,hl⟩ := current_cnf_normalize_with_keys_literal raw keys hk enumerate hr row hm lit ht
    exact hi original ho lit hl

theorem current_cnf_normalized_residual_return_complete_correct
    (limit : Option Nat) (hl : ∀ bound,limit=some bound → 3≤bound)
    (used : List String) (vm : Nat → Option String) (oldKeys : List Nat)
    (hvKeys : ∀ key,vm key≠none → key∈oldKeys)
    (hv : ∀ key name,vm key=some name → name∈used)
    (maps : List MixedSourceMap) (operations : List MixedPreludeOperation)
    (he : mixedSourceOperations limit (cnfPreludeEmptyState used) maps=some operations)
    (hinputs : ∀ map∈maps,∀ name∈mixedSourceWires map,name∈used)
    (hp : ∀ map∈maps,MixedSourceProvider map)
    (raw : List (List Int)) (keys : List (Finset Int))
    (hk : keys.Perm (cnfNormalizationKeys raw)) (enumerate : Finset Int → List Int)
    (hr : ∀ key∈keys,(enumerate key).toFinset=key) (hd : ∀ key∈keys,(enumerate key).Nodup)
    (hn : ∀ row∈raw,∀ lit∈row,lit≠0)
    (hi : ∀ row∈raw,∀ lit∈row,∃ name,vm lit.natAbs=some name ∧ name∈used) :
    let rows := cnfNormalizeWithKeys keys enumerate
    let base := cnfCallerSourceBase rows oldKeys
    let longRows := cnfSourceResidualLongRows rows
    let shortRows := cnfSourceResidualShortRows rows
    let long := mixedSourceCnfNumericRun base limit hl used vm operations longRows
    ∃ variableKeys : List Nat,variableKeys.Nodup ∧ (∀ key,long.2 key≠none ↔ key∈variableKeys) ∧
      (∀ key,long.2 key≠none →
        (mixedSourceCnfFullReturn base limit hl used vm operations longRows shortRows variableKeys).2.2.1 key=long.2 key) ∧
      (∀ name∈long.1.1.used,
        (mixedSourceCnfFullReturn base limit hl used vm operations longRows shortRows variableKeys).2.2.2 name=
          long.1.1.dictionary.values name) ∧
      ∀ (N : Nat) (names : Fin N ↪o String),
        (∀ name∈mixedSourceCnfFullUsed base limit hl used vm operations longRows shortRows variableKeys,
          ∃ i,names i=name) →
        CnfSourceResidualReturnCorrect names used vm maps raw
          (mixedSourceCnfFullReturn base limit hl used vm operations longRows shortRows variableKeys) := by
  intro rows base longRows shortRows long
  have hg := current_cnf_normalized_residual_input_guards used vm raw keys hk enumerate hr hd hn hi
  obtain ⟨variableKeys,hkeys,hexact,hframe,htag,hcorrect⟩ :=
    current_cnf_source_residual_return_complete_correct limit hl used vm oldKeys hvKeys hv maps operations he
      hinputs hp rows hg.1 hg.2.1 hg.2.2.1 hg.2.2.2
  refine ⟨variableKeys,hkeys,hexact,hframe,htag,?_⟩
  intro N names hc original
  have h := hcorrect N names hc original
  simpa only [rows,current_cnf_normalize_with_keys_truth raw keys hk enumerate hr] using h

end CryptoQUBO
