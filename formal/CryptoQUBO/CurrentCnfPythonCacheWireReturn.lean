module
public import CryptoQUBO.CurrentCnfPythonCacheWireProgram
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Nat conversion here is used only for successful fresh-source outputs. The
-- output-codec theorem derives nonnegativity and successful guarded decoding.
def currentCnfPythonWireEntryMap (vm : Nat → Option String)
    (result : CurrentCnfPythonWireGroupEntry) : MixedSourceMap :=
  currentCnfPythonCacheEntryMap vm (result.1,
    currentCnfPythonEntryFromLists result.2.1 (result.2.2.map Int.toNat))

theorem current_cnf_python_wire_entry_maps (vm : Nat → Option String)
    (results : List CurrentCnfPythonCacheGroupEntry) :
    (results.map currentCnfPythonWireGroupEntry).map (currentCnfPythonWireEntryMap vm) =
      results.map (currentCnfPythonCacheEntryMap vm) := by
  induction results with
  | nil => rfl
  | cons result results ih =>
      have head : currentCnfPythonWireEntryMap vm (currentCnfPythonWireGroupEntry result) =
          currentCnfPythonCacheEntryMap vm result := by
        change currentCnfPythonCacheEntryMap vm (result.1,
          currentCnfPythonEntryFromLists (currentCnfPythonWireEntry result.2).1
            ((currentCnfPythonWireEntry result.2).2.map Int.toNat)) = _
        rw [current_cnf_python_wire_entry_value]
        cases result; rfl
      change currentCnfPythonWireEntryMap vm (currentCnfPythonWireGroupEntry result) ::
        (results.map currentCnfPythonWireGroupEntry).map (currentCnfPythonWireEntryMap vm) =
          currentCnfPythonCacheEntryMap vm result :: results.map (currentCnfPythonCacheEntryMap vm)
      exact congrArg₂ List.cons head ih

def currentCnfPythonWireCacheRunResult
    (run : Option (List CurrentCnfPythonWireGroupEntry) × CurrentCnfPythonWireCache ×
      List (List CurrentCnfPythonCacheBackendEvent)) :
    Option (List CurrentCnfPythonWireGroupEntry × CurrentCnfPythonWireCache) :=
  run.1.map (fun entries => (entries, run.2.1))

theorem current_cnf_python_wire_cache_run_result
    (fixed : List (List Int) → List Nat → CurrentCnfPythonFixedReturn)
    (joint : List (List Int) → Option CurrentCnfPythonJointPacket)
    (state : CurrentCnfPythonPairedCache) (groups : List (List (List Int))) :
    currentCnfPythonWireCacheRunResult
        (currentCnfPythonWireCacheRun fixed joint (currentCnfPythonWireCache state) groups) =
      (currentCnfPythonPairedCacheRunResult (currentCnfPythonPairedCacheRun fixed joint state groups)).map
        (fun result => (result.1.map currentCnfPythonWireGroupEntry, currentCnfPythonWireCache result.2)) := by
  rw [current_cnf_python_wire_cache_run]
  unfold currentCnfPythonWireCacheRunResult currentCnfPythonPairedCacheRunResult
  cases (currentCnfPythonPairedCacheRun fixed joint state groups).1 <;> rfl

def currentCnfPythonWirePhysicalSourceRun (orders : Nat → LinearOrder Int)
    (first second setOrder : LinearOrder Nat) (formmaps : List (Finset Nat)) (raw : List (List Int))
    (fixed : List (List Int) → List Nat → CurrentCnfPythonFixedReturn)
    (joint : List (List Int) → Option CurrentCnfPythonJointPacket) :
    Option (List CurrentCnfPythonWireGroupEntry × CurrentCnfPythonWireCache) :=
  (currentCnfPythonPhysicalSourceGroups orders first second setOrder formmaps raw).bind
    (fun groups => currentCnfPythonWireCacheRunResult
      (currentCnfPythonWireCacheRun fixed joint currentCnfPythonWireCacheEmpty groups))

theorem current_cnf_python_wire_physical_source_run (orders : Nat → LinearOrder Int)
    (first second setOrder : LinearOrder Nat) (formmaps : List (Finset Nat)) (raw : List (List Int))
    (fixed : List (List Int) → List Nat → CurrentCnfPythonFixedReturn)
    (joint : List (List Int) → Option CurrentCnfPythonJointPacket) :
    currentCnfPythonWirePhysicalSourceRun orders first second setOrder formmaps raw fixed joint =
      (currentCnfPythonPairedPhysicalSourceRun orders first second setOrder formmaps raw fixed joint).map
        (fun result => (result.1.map currentCnfPythonWireGroupEntry, currentCnfPythonWireCache result.2)) := by
  unfold currentCnfPythonWirePhysicalSourceRun currentCnfPythonPairedPhysicalSourceRun
  cases currentCnfPythonPhysicalSourceGroups orders first second setOrder formmaps raw with
  | none => rfl
  | some groups =>
      simpa only [Option.bind_some, ←current_cnf_python_wire_cache_empty] using
        current_cnf_python_wire_cache_run_result fixed joint currentCnfPythonPairedCacheEmpty groups

theorem current_cnf_python_wire_physical_source_output_codec
    (orders : Nat → LinearOrder Int) (first second setOrder : LinearOrder Nat)
    (formmaps : List (Finset Nat)) (raw : List (List Int))
    (fixed : List (List Int) → List Nat → CurrentCnfPythonFixedReturn)
    (joint : List (List Int) → Option CurrentCnfPythonJointPacket)
    (results : List CurrentCnfPythonWireGroupEntry) (last : CurrentCnfPythonWireCache)
    (success : currentCnfPythonWirePhysicalSourceRun orders first second setOrder formmaps raw
      fixed joint = some (results,last)) :
    ∀ result ∈ results, (∀ code ∈ result.2.2, 0 ≤ code) ∧
      ∃ entry : CurrentCnfPythonCacheEntry, currentCnfPythonWireEntryDecode result.2 = some entry := by
  rw [current_cnf_python_wire_physical_source_run] at success
  obtain ⟨pairedResult, _, equal⟩ := Option.map_eq_some_iff.mp success
  obtain ⟨pairedResults, pairedLast⟩ := pairedResult
  obtain ⟨rfl, _⟩ := Prod.mk.inj equal
  intro result member
  obtain ⟨pair, _, rfl⟩ := List.mem_map.mp member
  exact ⟨current_cnf_python_wire_entry_nonnegative pair.2,
    pair.2, current_cnf_python_wire_entry_decode pair.2⟩

theorem current_cnf_python_wire_physical_source_raw_return_total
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
    (results : List CurrentCnfPythonWireGroupEntry) (last : CurrentCnfPythonWireCache)
    (hcache : currentCnfPythonWirePhysicalSourceRun orders first second setOrder formmaps raw
      fixed joint = some (results,last)) :
    let used := cnfSourceBindingUsed incoming bindings preMaps
    let vm := cnfSourceBindingMap bindings
    let oldKeys := bindings.map Prod.fst
    let rows := (cnfPythonNormalizeIntegers orders first raw).map CnfPythonFrozenClause.iteration
    let groups := (currentCnfPythonPhysicalSourceGroups orders first second setOrder formmaps raw).getD []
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
  have projected : (currentCnfPythonPairedPhysicalSourceRun orders first second setOrder formmaps raw
      fixed joint).map (fun result => (result.1.map currentCnfPythonWireGroupEntry,
        currentCnfPythonWireCache result.2)) = some (results,last) := by
    simpa only [current_cnf_python_wire_physical_source_run] using hcache
  obtain ⟨pairedResult, pairedSuccess, equal⟩ := Option.map_eq_some_iff.mp projected
  obtain ⟨pairedResults, pairedLast⟩ := pairedResult
  have entries : pairedResults.map currentCnfPythonWireGroupEntry = results := (Prod.mk.inj equal).1
  have accepted := current_cnf_python_paired_physical_source_raw_return_total limit hl
    incoming bindings preMaps hpreProviders orders first second setOrder formmaps raw hn hbound
      fixed joint pairedResults pairedLast pairedSuccess
  simpa only [←entries, current_cnf_python_wire_entry_maps] using accepted

end CryptoQUBO
