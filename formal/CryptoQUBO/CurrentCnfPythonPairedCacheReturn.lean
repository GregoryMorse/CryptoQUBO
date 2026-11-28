module
public import CryptoQUBO.CurrentCnfPythonPairedCacheRun
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Actual visible normalized entries are returned; certificates and their source
-- metadata remain in the paired state. BOTH dictionaries are initially empty.
def currentCnfPythonPairedPhysicalSourceRun (orders : Nat → LinearOrder Int)
    (first second setOrder : LinearOrder Nat) (formmaps : List (Finset Nat)) (raw : List (List Int))
    (fixed : List (List Int) → List Nat → CurrentCnfPythonFixedReturn)
    (joint : List (List Int) → Option CurrentCnfPythonJointPacket) :
    Option (List CurrentCnfPythonCacheGroupEntry × CurrentCnfPythonPairedCache) :=
  (currentCnfPythonPhysicalSourceGroups orders first second setOrder formmaps raw).bind
    (fun groups => currentCnfPythonPairedCacheRunResult
      (currentCnfPythonPairedCacheRun fixed joint currentCnfPythonPairedCacheEmpty groups))

theorem current_cnf_python_paired_physical_source_run (orders : Nat → LinearOrder Int)
    (first second setOrder : LinearOrder Nat) (formmaps : List (Finset Nat)) (raw : List (List Int))
    (fixed : List (List Int) → List Nat → CurrentCnfPythonFixedReturn)
    (joint : List (List Int) → Option CurrentCnfPythonJointPacket) :
    (currentCnfPythonPairedPhysicalSourceRun orders first second setOrder formmaps raw fixed joint).map
        (fun result => (result.1, currentCnfPythonPairedCacheRaw result.2)) =
    (currentCnfPythonCachedPhysicalSourceRun orders first second setOrder formmaps raw fixed joint).map
        (fun result => (result.1.map currentCnfPythonCacheGroupEntryOf, result.2)) := by
  unfold currentCnfPythonPairedPhysicalSourceRun currentCnfPythonCachedPhysicalSourceRun
  cases grouping : currentCnfPythonPhysicalSourceGroups orders first second setOrder formmaps raw with
  | none => rfl
  | some groups =>
      simp only [Option.bind_some]
      exact current_cnf_python_paired_cache_run_result fixed joint currentCnfPythonPairedCacheEmpty
        current_cnf_python_paired_cache_empty groups

theorem current_cnf_python_paired_physical_source_raw_return_total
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
    (results : List CurrentCnfPythonCacheGroupEntry) (last : CurrentCnfPythonPairedCache)
    (hcache : currentCnfPythonPairedPhysicalSourceRun orders first second setOrder formmaps raw
      fixed joint = some (results,last)) :
    let used := cnfSourceBindingUsed incoming bindings preMaps
    let vm := cnfSourceBindingMap bindings
    let oldKeys := bindings.map Prod.fst
    let rows := (cnfPythonNormalizeIntegers orders first raw).map CnfPythonFrozenClause.iteration
    let groups := (currentCnfPythonPhysicalSourceGroups orders first second setOrder formmaps raw).getD []
    let maps := preMaps++results.map (currentCnfPythonCacheEntryMap vm)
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
  have projected := current_cnf_python_paired_physical_source_run orders first second setOrder
    formmaps raw fixed joint
  simp only [hcache, Option.map_some] at projected
  obtain ⟨rawResult, rawSuccess, equal⟩ := Option.map_eq_some_iff.mp projected.symm
  obtain ⟨rawResults, rawLast⟩ := rawResult
  have entries : rawResults.map currentCnfPythonCacheGroupEntryOf = results :=
    (Prod.mk.inj equal).1
  have accepted := current_cnf_python_cached_physical_source_raw_return_total limit hl
    incoming bindings preMaps hpreProviders orders first second setOrder formmaps raw hn hbound
      fixed joint rawResults rawLast rawSuccess
  simpa only [←entries, current_cnf_python_cache_entry_maps] using accepted

end CryptoQUBO
