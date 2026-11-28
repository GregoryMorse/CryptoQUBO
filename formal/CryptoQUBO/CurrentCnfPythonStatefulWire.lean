module
public import CryptoQUBO.CurrentCnfPythonStatefulPaired
public import CryptoQUBO.CurrentCnfPythonCacheWireProgram
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Preserve the literal (mask,width) dictionaries and raw joint origin; backend
-- state is distinct from cache state and survives every failure.
def currentCnfPythonStatefulWireResolve {St : Type} (state : CurrentCnfPythonWireCache) (n : Nat)
    (f : Assignment n → Bool) (fixed : St → List Nat → CurrentCnfPythonFixedReturn × St)
    (joint : St → Option CurrentCnfPythonJointPacket × St) (backendState : St) :
    Option (CurrentCnfPythonWireEntry × CurrentCnfPythonWireCache) ×
      St × List CurrentCnfPythonCacheBackendEvent :=
  let key := (currentCnfPythonWireMask n (currentCnfPythonWireTable n f), n)
  match state.1 key with
  | some entry => (some (entry,state), backendState, [])
  | none =>
      let missed := currentCnfPythonStatefulMissEval n f fixed joint
        currentCnfPythonCacheMissSourceProgram backendState .missing [] none []
      (missed.1.map (fun pair =>
        let packet := pair.1
        let entry := currentCnfPythonWireEntry (currentCnfPythonCacheEntryOf packet)
        (entry, currentCnfPythonWireCachePut state key
          (n, currentCnfPythonWireTable n packet.2.2.2, packet.2.2.1, entry.2, pair.2) entry)), missed.2)

theorem current_cnf_python_stateful_wire_resolve {St : Type} (state : CurrentCnfPythonPairedCache)
    (n : Nat) (f : Assignment n → Bool) (fixed : St → List Nat → CurrentCnfPythonFixedReturn × St)
    (joint : St → Option CurrentCnfPythonJointPacket × St) (backendState : St) :
    currentCnfPythonStatefulWireResolve (currentCnfPythonWireCache state) n f fixed joint backendState =
      ((currentCnfPythonStatefulPairedResolve state n f fixed joint backendState).1.map
        (fun result => (currentCnfPythonWireEntry result.1, currentCnfPythonWireCache result.2)),
        (currentCnfPythonStatefulPairedResolve state n f fixed joint backendState).2) := by
  cases hit : state.1 n (cnfNaryTruthMask n f) with
  | some entry =>
      simp only [currentCnfPythonStatefulWireResolve, current_cnf_python_wire_table_mask,
        currentCnfPythonWireCache, hit, Option.map_some, currentCnfPythonStatefulPairedResolve]
  | none =>
      simp only [currentCnfPythonStatefulWireResolve, current_cnf_python_wire_table_mask,
        currentCnfPythonWireCache, hit, Option.map_none, currentCnfPythonStatefulPairedResolve]
      cases missed : (currentCnfPythonStatefulMissEval n f fixed joint
          currentCnfPythonCacheMissSourceProgram backendState .missing [] none []).1 with
      | none => rfl
      | some result =>
          obtain ⟨packet,origin⟩ := result
          exact congrArg (fun cache : CurrentCnfPythonWireCache =>
            (some (currentCnfPythonWireEntry (currentCnfPythonCacheEntryOf packet), cache),
              (currentCnfPythonStatefulMissEval n f fixed joint
                currentCnfPythonCacheMissSourceProgram backendState .missing [] none []).2))
            (current_cnf_python_wire_cache_put state n (cnfNaryTruthMask n f) packet origin).symm


def currentCnfPythonStatefulWireRun {St : Type}
    (fixed : List (List Int) → St → List Nat → CurrentCnfPythonFixedReturn × St)
    (joint : List (List Int) → St → Option CurrentCnfPythonJointPacket × St) :
    CurrentCnfPythonWireCache → St → List (List (List Int)) →
      Option (List CurrentCnfPythonWireGroupEntry) × CurrentCnfPythonWireCache × St ×
        List (List CurrentCnfPythonCacheBackendEvent)
  | state, backendState, [] => (some [], state, backendState, [])
  | state, backendState, group :: groups =>
      let resolved := currentCnfPythonStatefulWireResolve state _ (cnfFormmapSortedFunction group)
        (fixed group) (joint group) backendState
      match resolved.1 with
      | none => (none, state, resolved.2.1, [resolved.2.2])
      | some (entry, next) =>
          let later := currentCnfPythonStatefulWireRun fixed joint next resolved.2.1 groups
          (later.1.map (fun rest => (group, entry) :: rest), later.2.1,
            later.2.2.1, resolved.2.2 :: later.2.2.2)

theorem current_cnf_python_stateful_wire_run {St : Type}
    (fixed : List (List Int) → St → List Nat → CurrentCnfPythonFixedReturn × St)
    (joint : List (List Int) → St → Option CurrentCnfPythonJointPacket × St)
    (state : CurrentCnfPythonPairedCache) (backendState : St) (groups : List (List (List Int))) :
    currentCnfPythonStatefulWireRun fixed joint (currentCnfPythonWireCache state) backendState groups =
      ((currentCnfPythonStatefulPairedRun fixed joint state backendState groups).1.map
          (List.map currentCnfPythonWireGroupEntry),
        currentCnfPythonWireCache (currentCnfPythonStatefulPairedRun fixed joint state backendState groups).2.1,
        (currentCnfPythonStatefulPairedRun fixed joint state backendState groups).2.2) := by
  induction groups generalizing state backendState with
  | nil => rfl
  | cons group groups ih =>
      cases step : (currentCnfPythonStatefulPairedResolve state _ (cnfFormmapSortedFunction group)
          (fixed group) (joint group) backendState).1 with
      | none =>
          simp only [currentCnfPythonStatefulWireRun, current_cnf_python_stateful_wire_resolve,
            step, Option.map_none, currentCnfPythonStatefulPairedRun]
      | some result =>
          obtain ⟨entry,next⟩ := result
          simp only [currentCnfPythonStatefulWireRun, current_cnf_python_stateful_wire_resolve,
            step, Option.map_some, currentCnfPythonStatefulPairedRun, ih]
          cases (currentCnfPythonStatefulPairedRun fixed joint next
            (currentCnfPythonStatefulPairedResolve state _ (cnfFormmapSortedFunction group)
              (fixed group) (joint group) backendState).2.1 groups).1 <;> rfl

end CryptoQUBO
