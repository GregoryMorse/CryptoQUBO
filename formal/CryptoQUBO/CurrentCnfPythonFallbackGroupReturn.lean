module
public import CryptoQUBO.CurrentCnfPythonFrozenFinder
public import CryptoQUBO.CurrentCnfPythonNormalizedGroupReturn
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Typed fallback entry: normalize, build mutable clause buckets, scan each
-- formmap in order, and decode the actual emitted immutable objects.
def cnfPythonFrozenFallbackGroups (orders : Nat → LinearOrder Int)
    (outerOrder : LinearOrder Nat) (formmaps : List (Finset Nat)) (raw : List (List Int)) :
    List (List (List Int)) :=
  (cnfPythonFrozenBucketFind formmaps
    (cnfPythonFrozenBucketBuild (cnfPythonNormalizeIntegers orders outerOrder raw) [])).1.map
      (List.map CnfPythonFrozenClause.iteration)

theorem current_cnf_python_fallback_groups_decode (orders : Nat → LinearOrder Int)
    (outerOrder : LinearOrder Nat) (formmaps : List (Finset Nat)) (raw : List (List Int)) :
    cnfPythonFrozenFallbackGroups orders outerOrder formmaps raw =
      (cnfFormmapFindRows (cnfSourceBucketOrder false) cnfSourceClauseSort formmaps
        ((cnfPythonNormalizeIntegers orders outerOrder raw).map CnfPythonFrozenClause.iteration)).1 := by
  exact congrArg Prod.fst (current_cnf_python_normalized_fallback_finder orders outerOrder formmaps raw)

-- Preserve the ENTIRE previously proved four-object return and its actual
-- callback-success premise; only the computed source finder now supplies groups.
theorem current_cnf_python_fallback_group_raw_return_total
    (limit : Option Nat) (hl : ∀ bound,limit=some bound → 3≤bound)
    (incoming : List String) (bindings : List (Nat × String))
    (preMaps : List MixedSourceMap)
    (hpreProviders : ∀ map∈preMaps,MixedSourceProvider map)
    (orders : Nat → LinearOrder Int) (outerOrder : LinearOrder Nat)
    (formmaps : List (Finset Nat)) (raw : List (List Int))
    (hn : ∀ row∈raw,∀ lit∈row,lit≠0)
    (hbound : ∀ row∈raw,∀ lit∈row,lit.natAbs∈bindings.map Prod.fst)
    (offer : (group : List (List Int)) →
      Option (CnfCheckedCachePacket (cnfFormmapGroupOrder group).length))
    (results : List CnfCheckedCacheGroupResult) (last : CnfCheckedCacheHeap)
    (hcache : cnfCheckedCacheRun offer cnfCheckedCacheEmpty
      (cnfPythonFrozenFallbackGroups orders outerOrder formmaps raw)=
        some (results,last)) :
    let used := cnfSourceBindingUsed incoming bindings preMaps
    let vm := cnfSourceBindingMap bindings
    let oldKeys := bindings.map Prod.fst
    let rows := (cnfPythonNormalizeIntegers orders outerOrder raw).map CnfPythonFrozenClause.iteration
    let groups := cnfPythonFrozenFallbackGroups orders outerOrder formmaps raw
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
  have decoded := current_cnf_python_fallback_groups_decode orders outerOrder formmaps raw
  have cache : cnfCheckedCacheRun offer cnfCheckedCacheEmpty
      (cnfFormmapFindRows (cnfSourceBucketOrder false) cnfSourceClauseSort formmaps
        ((cnfPythonNormalizeIntegers orders outerOrder raw).map CnfPythonFrozenClause.iteration)).1 =
        some (results,last) := by
    rw [←decoded]
    exact hcache
  simpa only [decoded] using
    current_cnf_python_normalized_group_raw_return_total limit hl incoming bindings preMaps
      hpreProviders false orders outerOrder formmaps raw hn hbound offer results last cache

end CryptoQUBO
