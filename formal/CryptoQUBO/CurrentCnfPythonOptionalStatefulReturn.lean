module
public import CryptoQUBO.CurrentCnfPythonStatefulCache
public import CryptoQUBO.CurrentCnfPythonOptionalGroups
public import CryptoQUBO.CurrentCnfCheckedResultsReturn
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- The outer Option is normalization/finder failure; the inner Option is cache
-- failure. Both successful and failed cache runs retain their actual final state.
def currentCnfPythonOptionalStatefulSourceRun {St : Type} (trie : Bool) (orders : Nat → LinearOrder Int)
    (first second setOrder : LinearOrder Nat) (formmaps : List (Finset Nat)) (raw : List (List Int))
    (fixed : List (List Int) → St → List Nat → CurrentCnfPythonFixedReturn × St)
    (joint : List (List Int) → St → Option CurrentCnfPythonJointPacket × St) (state : St) :
    Option (Option (List CnfCheckedCacheGroupResult) × CnfCheckedCacheHeap × St ×
      List (List CurrentCnfPythonCacheBackendEvent)) :=
  (currentCnfPythonOptionalSourceGroups trie orders first second setOrder formmaps raw).map
    (currentCnfPythonStatefulCacheRun fixed joint cnfCheckedCacheEmpty state)

theorem current_cnf_python_optional_stateful_source_raw_return_total {St : Type}
    (limit : Option Nat) (hl : ∀ bound,limit=some bound → 3≤bound)
    (incoming : List String) (bindings : List (Nat × String))
    (preMaps : List MixedSourceMap)
    (hpreProviders : ∀ map∈preMaps,MixedSourceProvider map)
    (trie : Bool) (orders : Nat → LinearOrder Int) (first second setOrder : LinearOrder Nat)
    (formmaps : List (Finset Nat)) (raw : List (List Int))
    (hn : ∀ row∈raw,∀ lit∈row,lit≠0)
    (hbound : ∀ row∈raw,∀ lit∈row,lit.natAbs∈bindings.map Prod.fst)
    (fixed : List (List Int) → St → List Nat → CurrentCnfPythonFixedReturn × St)
    (joint : List (List Int) → St → Option CurrentCnfPythonJointPacket × St)
    (state finalState : St) (events : List (List CurrentCnfPythonCacheBackendEvent))
    (results : List CnfCheckedCacheGroupResult) (last : CnfCheckedCacheHeap)
    (hcache : currentCnfPythonOptionalStatefulSourceRun trie orders first second setOrder formmaps raw
      fixed joint state = some (some results,last,finalState,events)) :
    let used := cnfSourceBindingUsed incoming bindings preMaps
    let vm := cnfSourceBindingMap bindings
    let oldKeys := bindings.map Prod.fst
    let rows := (cnfPythonNormalizeIntegers orders first raw).map CnfPythonFrozenClause.iteration
    let groups := (currentCnfPythonOptionalSourceGroups trie orders first second setOrder formmaps raw).getD []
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
  have interpreted : currentCnfPythonOptionalSourceGroups trie orders first second setOrder formmaps raw =
      some ((cnfFormmapFindRows (cnfSourceBucketOrder trie) cnfSourceClauseSort formmaps
        ((cnfPythonNormalizeIntegers orders first raw).map CnfPythonFrozenClause.iteration)).1) := by
    exact current_cnf_python_optional_source_groups trie orders first second setOrder formmaps raw
  have succeeded : (currentCnfPythonStatefulCacheRun fixed joint cnfCheckedCacheEmpty state
      (cnfFormmapFindRows (cnfSourceBucketOrder trie) cnfSourceClauseSort formmaps
        ((cnfPythonNormalizeIntegers orders first raw).map CnfPythonFrozenClause.iteration)).1).1 =
      some results := by
    have projected := congrArg (fun run => run.bind (fun value => value.1)) hcache
    simpa only [currentCnfPythonOptionalStatefulSourceRun, interpreted, Option.map_some,
      Option.bind_some] using projected
  obtain ⟨groupOrder, providers⟩ := current_cnf_python_stateful_cache_run_providers fixed joint _
    state results succeeded (cnfSourceBindingMap bindings)
  let objects := cnfPythonNormalizeIntegers orders first raw
  let keys := cnfPythonFrozenKeys objects
  let enumerate := cnfPythonFrozenLookup objects
  have representation := current_cnf_python_integer_normalization_representation orders first raw
  have exactRows : cnfNormalizeWithKeys keys enumerate =
      (cnfPythonNormalizeIntegers orders first raw).map CnfPythonFrozenClause.iteration :=
    representation.2.1
  have normalizedGroups : results.map Sigma.fst =
      (cnfFormmapFindRows (cnfSourceBucketOrder trie) cnfSourceClauseSort formmaps
        (cnfNormalizeWithKeys keys enumerate)).1 := by
    simpa only [exactRows] using groupOrder
  simpa only [exactRows, interpreted, Option.getD_some] using
    current_cnf_checked_group_raw_results_return_total limit hl incoming bindings preMaps
      hpreProviders (cnfSourceBucketOrder trie) (current_cnf_source_bucket_order trie)
      cnfSourceClauseSort current_cnf_source_clause_sort formmaps raw hn hbound
      keys representation.1 enumerate representation.2.2.1 representation.2.2.2
      results normalizedGroups providers

end CryptoQUBO
