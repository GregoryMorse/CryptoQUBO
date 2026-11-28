module
public import CryptoQUBO.CurrentCnfPythonNormalizationLookup
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Actual typed frozen-object construction derives keys and immutable iteration.
-- Compose its outputs with the accepted cache/finder and ENTIRE four-object
-- return, retaining every original callback, source and caller assumption.
-- Full CPython and optional third-party trie correspondence are separate.
theorem current_cnf_python_normalized_group_raw_return_total
    (limit : Option Nat) (hl : ∀ bound,limit=some bound → 3≤bound)
    (incoming : List String) (bindings : List (Nat × String))
    (preMaps : List MixedSourceMap)
    (hpreProviders : ∀ map∈preMaps,MixedSourceProvider map)
    (trie : Bool) (orders : Nat → LinearOrder Int) (outerOrder : LinearOrder Nat)
    (formmaps : List (Finset Nat)) (raw : List (List Int))
    (hn : ∀ row∈raw,∀ lit∈row,lit≠0)
    (hbound : ∀ row∈raw,∀ lit∈row,lit.natAbs∈bindings.map Prod.fst)
    (offer : (group : List (List Int)) →
      Option (CnfCheckedCachePacket (cnfFormmapGroupOrder group).length))
    (results : List CnfCheckedCacheGroupResult) (last : CnfCheckedCacheHeap)
    (hcache : cnfCheckedCacheRun offer cnfCheckedCacheEmpty
      (cnfFormmapFindRows (cnfSourceBucketOrder trie) cnfSourceClauseSort formmaps ((cnfPythonNormalizeIntegers orders outerOrder raw).map CnfPythonFrozenClause.iteration)).1=
        some (results,last)) :
    let used := cnfSourceBindingUsed incoming bindings preMaps
    let vm := cnfSourceBindingMap bindings
    let oldKeys := bindings.map Prod.fst
    let rows := (cnfPythonNormalizeIntegers orders outerOrder raw).map CnfPythonFrozenClause.iteration
    let groups := (cnfFormmapFindRows (cnfSourceBucketOrder trie) cnfSourceClauseSort formmaps rows).1
    let maps := preMaps++results.map (cnfCheckedCacheResultMap vm)
    let residual := cnfFormmapRemoveGroup rows groups.flatten
    let base := cnfCallerSourceBase residual oldKeys
    let longRows := cnfSourceResidualLongRows residual
    let shortRows := cnfSourceResidualShortRows residual
    ∃ operations : List MixedPreludeOperation,
      mixedSourceOperations limit (cnfPreludeEmptyState used) maps=some operations ∧
      ∃ variableKeys : List Nat,variableKeys.Nodup ∧
        (∀ key,(mixedSourceCnfNumericRun base limit hl used vm operations longRows).2 key≠none ↔ key∈variableKeys) ∧
        ∃ (N : Nat) (names : Fin N ↪o String),
          (∀ name∈mixedSourceCnfFullUsed base limit hl used vm operations longRows shortRows variableKeys,
            ∃ i,names i=name) ∧
          CnfSourceResidualReturnCorrect names used vm preMaps raw
            (mixedSourceCnfFullReturn base limit hl used vm operations longRows shortRows variableKeys) := by
  let objects := cnfPythonNormalizeIntegers orders outerOrder raw
  let keys := cnfPythonFrozenKeys objects
  let enumerate := cnfPythonFrozenLookup objects
  have representation := current_cnf_python_integer_normalization_representation orders outerOrder raw
  have exactRows : cnfNormalizeWithKeys keys enumerate =
      (cnfPythonNormalizeIntegers orders outerOrder raw).map CnfPythonFrozenClause.iteration :=
    representation.2.1
  have cache : cnfCheckedCacheRun offer cnfCheckedCacheEmpty
      (cnfFormmapFindRows (cnfSourceBucketOrder trie) cnfSourceClauseSort formmaps
        (cnfNormalizeWithKeys keys enumerate)).1 = some (results,last) := by
    simpa only [exactRows] using hcache
  simpa only [exactRows] using
    current_cnf_checked_group_raw_binding_return_total limit hl incoming bindings preMaps
      hpreProviders (cnfSourceBucketOrder trie) (current_cnf_source_bucket_order trie)
      cnfSourceClauseSort current_cnf_source_clause_sort formmaps raw hn hbound
      keys representation.1 enumerate representation.2.2.1 representation.2.2.2
      offer results last cache

end CryptoQUBO
