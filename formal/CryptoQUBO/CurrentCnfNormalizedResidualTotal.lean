module
public import CryptoQUBO.CurrentCnfNormalizedResidualReturn
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Actual operation list, complete numeric domain AND finite covering names exist.
-- Typed provider correctness remains an explicit source-function obligation.
theorem current_cnf_normalized_residual_return_total
    (limit : Option Nat) (hl : ∀ bound,limit=some bound → 3≤bound)
    (used : List String) (vm : Nat → Option String) (oldKeys : List Nat)
    (hvKeys : ∀ key,vm key≠none → key∈oldKeys)
    (hv : ∀ key name,vm key=some name → name∈used)
    (maps : List MixedSourceMap)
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
    ∃ operations : List MixedPreludeOperation,
      mixedSourceOperations limit (cnfPreludeEmptyState used) maps=some operations ∧
      ∃ variableKeys : List Nat,variableKeys.Nodup ∧
        (∀ key,(mixedSourceCnfNumericRun base limit hl used vm operations longRows).2 key≠none ↔ key∈variableKeys) ∧
        ∃ (N : Nat) (names : Fin N ↪o String),
          (∀ name∈mixedSourceCnfFullUsed base limit hl used vm operations longRows shortRows variableKeys,
            ∃ i,names i=name) ∧
          CnfSourceResidualReturnCorrect names used vm maps raw
            (mixedSourceCnfFullReturn base limit hl used vm operations longRows shortRows variableKeys) := by
  intro rows base longRows shortRows
  obtain ⟨operations,he⟩ := current_mixed_source_total limit hl (cnfPreludeEmptyState used) maps
  obtain ⟨variableKeys,hkeys,hexact,_,_,hcorrect⟩ :=
    current_cnf_normalized_residual_return_complete_correct limit hl used vm oldKeys hvKeys hv maps operations he
      hinputs hp raw keys hk enumerate hr hd hn hi
  let finalUsed := mixedSourceCnfFullUsed base limit hl used vm operations longRows shortRows variableKeys
  let names := cnfCommonTraceNames finalUsed 0 0
  have hc : ∀ name∈finalUsed,∃ i,names i=name := by
    intro name hm
    apply current_cnf_common_trace_inventory_covers finalUsed 0 0 name
    simp [cnfCommonTraceInventory,hm]
  exact ⟨operations,he,variableKeys,hkeys,hexact,_,names,hc,hcorrect _ names hc⟩

-- A concrete canonical enumerator supplies all representation guards; no width cap.
theorem current_cnf_canonical_residual_return_total
    (limit : Option Nat) (hl : ∀ bound,limit=some bound → 3≤bound)
    (used : List String) (vm : Nat → Option String) (oldKeys : List Nat)
    (hvKeys : ∀ key,vm key≠none → key∈oldKeys)
    (hv : ∀ key name,vm key=some name → name∈used)
    (maps : List MixedSourceMap)
    (hinputs : ∀ map∈maps,∀ name∈mixedSourceWires map,name∈used)
    (hp : ∀ map∈maps,MixedSourceProvider map)
    (raw : List (List Int)) (hn : ∀ row∈raw,∀ lit∈row,lit≠0)
    (hi : ∀ row∈raw,∀ lit∈row,∃ name,vm lit.natAbs=some name ∧ name∈used) :
    let rows := cnfNormalizeWithKeys (cnfNormalizationKeys raw) Finset.toList
    let base := cnfCallerSourceBase rows oldKeys
    let longRows := cnfSourceResidualLongRows rows
    let shortRows := cnfSourceResidualShortRows rows
    ∃ operations : List MixedPreludeOperation,
      mixedSourceOperations limit (cnfPreludeEmptyState used) maps=some operations ∧
      ∃ variableKeys : List Nat,variableKeys.Nodup ∧
        (∀ key,(mixedSourceCnfNumericRun base limit hl used vm operations longRows).2 key≠none ↔ key∈variableKeys) ∧
        ∃ (N : Nat) (names : Fin N ↪o String),
          (∀ name∈mixedSourceCnfFullUsed base limit hl used vm operations longRows shortRows variableKeys,
            ∃ i,names i=name) ∧
          CnfSourceResidualReturnCorrect names used vm maps raw
            (mixedSourceCnfFullReturn base limit hl used vm operations longRows shortRows variableKeys) :=
  current_cnf_normalized_residual_return_total limit hl used vm oldKeys hvKeys hv maps hinputs hp raw
    (cnfNormalizationKeys raw) (List.Perm.refl _) Finset.toList
    (fun key _ => Finset.toList_toFinset key) (fun key _ => Finset.nodup_toList key) hn hi

end CryptoQUBO
