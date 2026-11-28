module
public import CryptoQUBO.CurrentCnfPythonCacheSourceRun
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Concrete normalization/finder execution, EMPTY cache, and actual typed backend
-- requests. No successful group packet or abstract cache offer is supplied.
def currentCnfPythonCachedPhysicalSourceRun (orders : Nat → LinearOrder Int)
    (first second setOrder : LinearOrder Nat) (formmaps : List (Finset Nat)) (raw : List (List Int))
    (fixed : List (List Int) → List Nat → CurrentCnfPythonFixedReturn)
    (joint : List (List Int) → Option CurrentCnfPythonJointPacket) :
    Option (List CnfCheckedCacheGroupResult × CnfCheckedCacheHeap) :=
  (currentCnfPythonPhysicalSourceGroups orders first second setOrder formmaps raw).bind
    (fun groups => currentCnfPythonCacheSourceRunResult
      (currentCnfPythonCacheSourceRun fixed joint cnfCheckedCacheEmpty groups))

theorem current_cnf_python_cached_physical_source_run (orders : Nat → LinearOrder Int)
    (first second setOrder : LinearOrder Nat) (formmaps : List (Finset Nat)) (raw : List (List Int))
    (fixed : List (List Int) → List Nat → CurrentCnfPythonFixedReturn)
    (joint : List (List Int) → Option CurrentCnfPythonJointPacket) :
    currentCnfPythonCachedPhysicalSourceRun orders first second setOrder formmaps raw fixed joint =
      (currentCnfPythonPhysicalSourceGroups orders first second setOrder formmaps raw).bind
        (cnfCheckedCacheRun (currentCnfPythonCacheGroupOffer fixed joint) cnfCheckedCacheEmpty) := by
  unfold currentCnfPythonCachedPhysicalSourceRun
  simp only [current_cnf_python_cache_source_run]

theorem current_cnf_python_cached_physical_source_raw_return_total
    (limit : Option Nat) (hl : ∀ bound,limit=some bound → 3≤bound)
    (incoming : List String) (bindings : List (Nat × String))
    (preMaps : List MixedSourceMap)
    (hpreProviders : ∀ map∈preMaps,MixedSourceProvider map)
    (orders : Nat → LinearOrder Int) (first second setOrder : LinearOrder Nat)
    (formmaps : List (Finset Nat)) (raw : List (List Int))
    (hn : ∀ row∈raw,∀ lit∈row,lit≠0)
    (hbound : ∀ row∈raw,∀ lit∈row,lit.natAbs∈bindings.map Prod.fst)
    (fixed : List (List Int) → List Nat → CurrentCnfPythonFixedReturn)
    (joint : List (List Int) → Option CurrentCnfPythonJointPacket)
    (results : List CnfCheckedCacheGroupResult) (last : CnfCheckedCacheHeap)
    (hcache : currentCnfPythonCachedPhysicalSourceRun orders first second setOrder formmaps raw
      fixed joint = some (results,last)) :
    let used := cnfSourceBindingUsed incoming bindings preMaps
    let vm := cnfSourceBindingMap bindings
    let oldKeys := bindings.map Prod.fst
    let rows := (cnfPythonNormalizeIntegers orders first raw).map CnfPythonFrozenClause.iteration
    let groups := (currentCnfPythonPhysicalSourceGroups orders first second setOrder formmaps raw).getD []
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
  have cache : (currentCnfPythonPhysicalSourceGroups orders first second setOrder formmaps raw).bind
      (cnfCheckedCacheRun (currentCnfPythonCacheGroupOffer fixed joint) cnfCheckedCacheEmpty) =
        some (results,last) := by
    simpa only [current_cnf_python_cached_physical_source_run] using hcache
  exact current_cnf_python_physical_source_raw_return_total limit hl incoming bindings preMaps
    hpreProviders orders first second setOrder formmaps raw hn hbound
      (currentCnfPythonCacheGroupOffer fixed joint) results last cache

end CryptoQUBO
