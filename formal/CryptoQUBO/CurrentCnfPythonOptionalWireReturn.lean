module
public import CryptoQUBO.CurrentCnfPythonStatefulWire
public import CryptoQUBO.CurrentCnfPythonOptionalStatefulReturn
public import CryptoQUBO.CurrentCnfPythonCacheWireReturn
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Successful and failed cache results retain the literal dictionaries, backend
-- state and event prefixes; the outer Option is normalization/finder failure.
def currentCnfPythonOptionalWireSourceRun {St : Type} (trie : Bool) (orders : Nat → LinearOrder Int)
    (first second setOrder : LinearOrder Nat) (formmaps : List (Finset Nat)) (raw : List (List Int))
    (fixed : List (List Int) → St → List Nat → CurrentCnfPythonFixedReturn × St)
    (joint : List (List Int) → St → Option CurrentCnfPythonJointPacket × St) (state : St) :
    Option (Option (List CurrentCnfPythonWireGroupEntry) × CurrentCnfPythonWireCache × St ×
      List (List CurrentCnfPythonCacheBackendEvent)) :=
  (currentCnfPythonOptionalSourceGroups trie orders first second setOrder formmaps raw).map
    (currentCnfPythonStatefulWireRun fixed joint currentCnfPythonWireCacheEmpty state)

theorem current_cnf_python_optional_wire_source_reflection {St : Type}
    (trie : Bool) (orders : Nat → LinearOrder Int) (first second setOrder : LinearOrder Nat)
    (formmaps : List (Finset Nat)) (raw : List (List Int))
    (fixed : List (List Int) → St → List Nat → CurrentCnfPythonFixedReturn × St)
    (joint : List (List Int) → St → Option CurrentCnfPythonJointPacket × St)
    (state finalState : St) (events : List (List CurrentCnfPythonCacheBackendEvent))
    (results : List CurrentCnfPythonWireGroupEntry) (last : CurrentCnfPythonWireCache)
    (success : currentCnfPythonOptionalWireSourceRun trie orders first second setOrder formmaps raw
      fixed joint state = some (some results,last,finalState,events)) :
    ∃ (rawResults : List CnfCheckedCacheGroupResult) (rawLast : CnfCheckedCacheHeap),
      currentCnfPythonOptionalStatefulSourceRun trie orders first second setOrder formmaps raw fixed joint state =
        some (some rawResults,rawLast,finalState,events) ∧
      (rawResults.map currentCnfPythonCacheGroupEntryOf).map currentCnfPythonWireGroupEntry = results := by
  cases groupsFound : currentCnfPythonOptionalSourceGroups trie orders first second setOrder formmaps raw with
  | none =>
      simp only [currentCnfPythonOptionalWireSourceRun, groupsFound, Option.map_none] at success
      cases success
  | some groups =>
      have complete : currentCnfPythonStatefulWireRun fixed joint currentCnfPythonWireCacheEmpty state groups =
          (some results,last,finalState,events) := by
        simpa only [currentCnfPythonOptionalWireSourceRun, groupsFound,
          Option.map_some, Option.some.injEq] using success
      rw [←current_cnf_python_wire_cache_empty, current_cnf_python_stateful_wire_run] at complete
      let pairedRun := currentCnfPythonStatefulPairedRun fixed joint currentCnfPythonPairedCacheEmpty state groups
      let rawRun := currentCnfPythonStatefulCacheRun fixed joint cnfCheckedCacheEmpty state groups
      have pairOutput := congrArg Prod.fst complete
      change pairedRun.1.map (List.map currentCnfPythonWireGroupEntry) = some results at pairOutput
      obtain ⟨_, paired, _, effects⟩ := current_cnf_python_stateful_paired_run fixed joint
        currentCnfPythonPairedCacheEmpty current_cnf_python_paired_cache_empty state groups
      change pairedRun.1 = rawRun.1.map (List.map currentCnfPythonCacheGroupEntryOf) at paired
      change pairedRun.2.2 = rawRun.2.2 at effects
      rw [paired] at pairOutput
      simp only [Option.map_map] at pairOutput
      obtain ⟨rawResults, rawSuccess, entries⟩ := Option.map_eq_some_iff.mp pairOutput
      have tail := congrArg (fun value => value.2.2) complete
      change pairedRun.2.2 = (finalState,events) at tail
      have backend : rawRun.2.2 = (finalState,events) := effects.symm.trans tail
      have rawWhole : rawRun = (some rawResults,rawRun.2.1,finalState,events) :=
        Prod.ext rawSuccess (Prod.ext rfl backend)
      refine ⟨rawResults,rawRun.2.1,?_,entries⟩
      simpa only [currentCnfPythonOptionalStatefulSourceRun, groupsFound, Option.map_some] using
        congrArg some rawWhole

theorem current_cnf_python_optional_wire_output_codec {St : Type}
    (trie : Bool) (orders : Nat → LinearOrder Int) (first second setOrder : LinearOrder Nat)
    (formmaps : List (Finset Nat)) (raw : List (List Int))
    (fixed : List (List Int) → St → List Nat → CurrentCnfPythonFixedReturn × St)
    (joint : List (List Int) → St → Option CurrentCnfPythonJointPacket × St)
    (state finalState : St) (events : List (List CurrentCnfPythonCacheBackendEvent))
    (results : List CurrentCnfPythonWireGroupEntry) (last : CurrentCnfPythonWireCache)
    (success : currentCnfPythonOptionalWireSourceRun trie orders first second setOrder formmaps raw
      fixed joint state = some (some results,last,finalState,events)) :
    ∀ result ∈ results, (∀ code ∈ result.2.2, 0 ≤ code) ∧
      ∃ entry : CurrentCnfPythonCacheEntry, currentCnfPythonWireEntryDecode result.2 = some entry := by
  obtain ⟨rawResults,_,_,rfl⟩ := current_cnf_python_optional_wire_source_reflection trie orders first second
    setOrder formmaps raw fixed joint state finalState events results last success
  intro result member
  obtain ⟨pair,_,rfl⟩ := List.mem_map.mp member
  exact ⟨current_cnf_python_wire_entry_nonnegative pair.2,
    pair.2,current_cnf_python_wire_entry_decode pair.2⟩

theorem current_cnf_python_optional_wire_source_raw_return_total {St : Type}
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
    (results : List CurrentCnfPythonWireGroupEntry) (last : CurrentCnfPythonWireCache)
    (hcache : currentCnfPythonOptionalWireSourceRun trie orders first second setOrder formmaps raw
      fixed joint state = some (some results,last,finalState,events)) :
    let used := cnfSourceBindingUsed incoming bindings preMaps
    let vm := cnfSourceBindingMap bindings
    let oldKeys := bindings.map Prod.fst
    let rows := (cnfPythonNormalizeIntegers orders first raw).map CnfPythonFrozenClause.iteration
    let groups := (currentCnfPythonOptionalSourceGroups trie orders first second setOrder formmaps raw).getD []
    let maps := preMaps++results.map (currentCnfPythonWireEntryMap vm)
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
  obtain ⟨rawResults,rawLast,rawSuccess,entries⟩ := current_cnf_python_optional_wire_source_reflection
    trie orders first second setOrder formmaps raw fixed joint state finalState events results last hcache
  have accepted := current_cnf_python_optional_stateful_source_raw_return_total limit hl incoming bindings
    preMaps hpreProviders trie orders first second setOrder formmaps raw hn hbound fixed joint state finalState
    events rawResults rawLast rawSuccess
  simpa only [←entries,current_cnf_python_wire_entry_maps,current_cnf_python_cache_entry_maps] using accepted

end CryptoQUBO
