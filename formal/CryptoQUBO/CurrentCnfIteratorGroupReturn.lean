module
public import CryptoQUBO.CurrentCnfIteratorOrder
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Actual complete distinct iterator rows, exact empty-cache output sequence,
-- group extraction/removal and the entire original four-object return.
-- The versioned order codec realizes this exact iterator, including orders
-- different from the built-in signed integer order. Backend failure and the
-- optional third-party map protocol remain separate explicit boundaries.
theorem current_cnf_actual_iterator_group_raw_return_total
    (limit : Option Nat) (hl : ∀ bound,limit=some bound → 3≤bound)
    (incoming : List String) (bindings : List (Nat × String))
    (preMaps : List MixedSourceMap)
    (hpreProviders : ∀ map∈preMaps,MixedSourceProvider map)
    (trie : Bool) (iterator : Finset Int → List Int)
    (iteratorDistinct : ∀ key, (iterator key).Nodup)
    (iteratorComplete : ∀ key, (iterator key).toFinset = key)
    (formmaps : List (Finset Nat)) (raw : List (List Int))
    (hn : ∀ row∈raw,∀ lit∈row,lit≠0)
    (hbound : ∀ row∈raw,∀ lit∈row,lit.natAbs∈bindings.map Prod.fst)
    (offer : (group : List (List Int)) →
      Option (CnfCheckedCachePacket (cnfFormmapGroupOrder group).length))
    (results : List CnfCheckedCacheGroupResult) (last : CnfCheckedCacheHeap)
    (hcache : cnfCheckedCacheRun offer cnfCheckedCacheEmpty
      (cnfFormmapFindRows (cnfSourceBucketOrder trie) cnfSourceClauseSort formmaps (cnfNormalizeWithKeys (cnfSourceNormalizationKeys raw) iterator)).1=
        some (results,last)) :
    let used := cnfSourceBindingUsed incoming bindings preMaps
    let vm := cnfSourceBindingMap bindings
    let oldKeys := bindings.map Prod.fst
    let rows := cnfNormalizeWithKeys (cnfSourceNormalizationKeys raw) iterator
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
  let orders : Finset Int → LinearOrder Int := fun key => cnfSourceIteratorOrder (iterator key)
  have exactEnumeration : cnfSourceLiteralEnumerationV2 orders = iterator :=
    current_cnf_source_actual_iterator_enumeration iterator iteratorDistinct iteratorComplete
  have cache : cnfCheckedCacheRun offer cnfCheckedCacheEmpty
      (cnfFormmapFindRows (cnfSourceBucketOrder trie) cnfSourceClauseSort formmaps
        (cnfNormalizeWithKeys (cnfSourceNormalizationKeys raw) (cnfSourceLiteralEnumerationV2 orders))).1 =
      some (results,last) := by
    simpa only [exactEnumeration] using hcache
  simpa only [exactEnumeration] using
    current_cnf_checked_group_raw_binding_return_total limit hl incoming bindings preMaps
      hpreProviders (cnfSourceBucketOrder trie) (current_cnf_source_bucket_order trie)
      cnfSourceClauseSort current_cnf_source_clause_sort formmaps raw hn hbound
      (cnfSourceNormalizationKeys raw) (current_cnf_source_normalization_keys raw)
      (cnfSourceLiteralEnumerationV2 orders)
      (fun key _ => (current_cnf_source_literal_enumeration_v2 orders key).1)
      (fun key _ => (current_cnf_source_literal_enumeration_v2 orders key).2)
      offer results last cache

end CryptoQUBO
