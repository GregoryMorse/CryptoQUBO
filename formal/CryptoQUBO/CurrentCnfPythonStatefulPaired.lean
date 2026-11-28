module
public import CryptoQUBO.CurrentCnfPythonStatefulCache
public import CryptoQUBO.CurrentCnfPythonPairedCacheRun
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Reuse accepted certificate-first stores; only decoded callback state is added.
def currentCnfPythonStatefulPairedResolve {St : Type} (state : CurrentCnfPythonPairedCache) (n : Nat)
    (f : Assignment n → Bool) (fixed : St → List Nat → CurrentCnfPythonFixedReturn × St)
    (joint : St → Option CurrentCnfPythonJointPacket × St) (backendState : St) :
    Option (CurrentCnfPythonCacheEntry × CurrentCnfPythonPairedCache) ×
      St × List CurrentCnfPythonCacheBackendEvent :=
  match state.1 n (cnfNaryTruthMask n f) with
  | some entry => (some (entry, state), backendState, [])
  | none =>
      let missed := currentCnfPythonStatefulMissEval n f fixed joint
        currentCnfPythonCacheMissSourceProgram backendState .missing [] none []
      (missed.1.map (fun pair =>
        (currentCnfPythonCacheEntryOf pair.1,
          currentCnfPythonPairedCachePut state n (cnfNaryTruthMask n f) pair.1 pair.2)), missed.2)

theorem current_cnf_python_stateful_paired_resolve_projection {St : Type} (state : CurrentCnfPythonPairedCache)
    (valid : CurrentCnfPythonPairedCacheInvariant state) (n : Nat)
    (f : Assignment n → Bool) (fixed : St → List Nat → CurrentCnfPythonFixedReturn × St)
    (joint : St → Option CurrentCnfPythonJointPacket × St) (backendState : St) :
    ((currentCnfPythonStatefulPairedResolve state n f fixed joint backendState).1.map
        (fun result => (result.1, currentCnfPythonPairedCacheRaw result.2)),
      (currentCnfPythonStatefulPairedResolve state n f fixed joint backendState).2) =
    ((currentCnfPythonStatefulCacheResolve (currentCnfPythonPairedCacheRaw state) n f fixed joint backendState).1.map
        (fun result => (currentCnfPythonCacheEntryOf result.1, result.2)),
      (currentCnfPythonStatefulCacheResolve (currentCnfPythonPairedCacheRaw state) n f fixed joint backendState).2) := by
  cases found : state.2 n (cnfNaryTruthMask n f) with
  | none =>
      have entries : state.1 n (cnfNaryTruthMask n f) = none := by
        simpa only [found, Option.map_none] using valid.1 n (cnfNaryTruthMask n f)
      have raw : currentCnfPythonPairedCacheRaw state n (cnfNaryTruthMask n f) = none := by
        simp only [currentCnfPythonPairedCacheRaw, found]
        rfl
      simp only [currentCnfPythonStatefulPairedResolve, entries, currentCnfPythonStatefulCacheResolve, raw]
      cases missed : (currentCnfPythonStatefulMissEval n f fixed joint
          currentCnfPythonCacheMissSourceProgram backendState .missing [] none []).1 with
      | none => simp only [Option.map_none]
      | some result =>
          obtain ⟨packet, origin⟩ := result
          simp only [Option.map_some, current_cnf_python_paired_cache_put_raw]
  | some cert =>
      have entries : state.1 n (cnfNaryTruthMask n f) =
          some (currentCnfPythonCacheEntryOf cert.1) := by
        simpa only [found, Option.map_some] using valid.1 n (cnfNaryTruthMask n f)
      have raw : currentCnfPythonPairedCacheRaw state n (cnfNaryTruthMask n f) = some cert.1 := by
        simp only [currentCnfPythonPairedCacheRaw, found]
        rfl
      simp only [currentCnfPythonStatefulPairedResolve, entries, currentCnfPythonStatefulCacheResolve,
        raw, Option.map_some]

theorem current_cnf_python_stateful_paired_resolve_invariant {St : Type} (state : CurrentCnfPythonPairedCache)
    (valid : CurrentCnfPythonPairedCacheInvariant state) (n : Nat)
    (f : Assignment n → Bool) (fixed : St → List Nat → CurrentCnfPythonFixedReturn × St)
    (joint : St → Option CurrentCnfPythonJointPacket × St) (backendState : St) (entry : CurrentCnfPythonCacheEntry)
    (next : CurrentCnfPythonPairedCache)
    (success : (currentCnfPythonStatefulPairedResolve state n f fixed joint backendState).1 = some (entry, next)) :
    CurrentCnfPythonPairedCacheInvariant next := by
  cases found : state.1 n (cnfNaryTruthMask n f) with
  | some stored =>
      simp only [currentCnfPythonStatefulPairedResolve, found, Option.some.injEq, Prod.mk.injEq] at success
      obtain ⟨rfl, rfl⟩ := success
      exact valid
  | none =>
      cases missed : (currentCnfPythonStatefulMissEval n f fixed joint
          currentCnfPythonCacheMissSourceProgram backendState .missing [] none []).1 with
      | none =>
          simp only [currentCnfPythonStatefulPairedResolve, found, missed, Option.map_none] at success
          cases success
      | some result =>
          obtain ⟨packet, origin⟩ := result
          simp only [currentCnfPythonStatefulPairedResolve, found, missed, Option.map_some,
            Option.some.injEq, Prod.mk.injEq] at success
          obtain ⟨rfl, rfl⟩ := success
          obtain ⟨target, checked⟩ := current_cnf_python_stateful_miss_checked n f fixed joint
            currentCnfPythonCacheMissSourceProgram backendState .missing [] none [] packet origin missed
          exact current_cnf_python_paired_cache_put state valid n _ packet origin
            (congrArg (cnfNaryTruthMask n) target) checked


def currentCnfPythonStatefulPairedRun {St : Type}
    (fixed : List (List Int) → St → List Nat → CurrentCnfPythonFixedReturn × St)
    (joint : List (List Int) → St → Option CurrentCnfPythonJointPacket × St) :
    CurrentCnfPythonPairedCache → St → List (List (List Int)) →
      Option (List CurrentCnfPythonCacheGroupEntry) × CurrentCnfPythonPairedCache × St ×
        List (List CurrentCnfPythonCacheBackendEvent)
  | state, backendState, [] => (some [], state, backendState, [])
  | state, backendState, group :: groups =>
      let resolved := currentCnfPythonStatefulPairedResolve state _ (cnfFormmapSortedFunction group)
        (fixed group) (joint group) backendState
      match resolved.1 with
      | none => (none, state, resolved.2.1, [resolved.2.2])
      | some (entry, next) =>
          let later := currentCnfPythonStatefulPairedRun fixed joint next resolved.2.1 groups
          (later.1.map (fun rest => (group, entry) :: rest), later.2.1,
            later.2.2.1, resolved.2.2 :: later.2.2.2)

theorem current_cnf_python_stateful_paired_run {St : Type}
    (fixed : List (List Int) → St → List Nat → CurrentCnfPythonFixedReturn × St)
    (joint : List (List Int) → St → Option CurrentCnfPythonJointPacket × St)
    (state : CurrentCnfPythonPairedCache) (valid : CurrentCnfPythonPairedCacheInvariant state)
    (backendState : St) (groups : List (List (List Int))) :
    CurrentCnfPythonPairedCacheInvariant (currentCnfPythonStatefulPairedRun fixed joint state backendState groups).2.1 ∧
    (currentCnfPythonStatefulPairedRun fixed joint state backendState groups).1 =
      (currentCnfPythonStatefulCacheRun fixed joint (currentCnfPythonPairedCacheRaw state) backendState groups).1.map
        (List.map currentCnfPythonCacheGroupEntryOf) ∧
    currentCnfPythonPairedCacheRaw (currentCnfPythonStatefulPairedRun fixed joint state backendState groups).2.1 =
      (currentCnfPythonStatefulCacheRun fixed joint (currentCnfPythonPairedCacheRaw state) backendState groups).2.1 ∧
    (currentCnfPythonStatefulPairedRun fixed joint state backendState groups).2.2 =
      (currentCnfPythonStatefulCacheRun fixed joint (currentCnfPythonPairedCacheRaw state) backendState groups).2.2 := by
  induction groups generalizing state backendState with
  | nil => exact ⟨valid, rfl, rfl, rfl⟩
  | cons group groups ih =>
      have projection := current_cnf_python_stateful_paired_resolve_projection state valid _
        (cnfFormmapSortedFunction group) (fixed group) (joint group) backendState
      have returned := congrArg Prod.fst projection
      have effects := congrArg Prod.snd projection
      dsimp only at returned effects
      have nextState := congrArg Prod.fst effects
      have tracePrefix := congrArg Prod.snd effects
      cases step : (currentCnfPythonStatefulPairedResolve state _ (cnfFormmapSortedFunction group)
          (fixed group) (joint group) backendState).1 with
      | none =>
          simp only [step, Option.map_none] at returned
          have failed := Option.map_eq_none_iff.mp returned.symm
          refine ⟨?_, ?_, ?_, ?_⟩
          · simpa only [currentCnfPythonStatefulPairedRun, step] using valid
          · simp only [currentCnfPythonStatefulPairedRun, step, currentCnfPythonStatefulCacheRun,
              failed, Option.map_none]
          · simp only [currentCnfPythonStatefulPairedRun, step, currentCnfPythonStatefulCacheRun, failed]
          · simpa only [currentCnfPythonStatefulPairedRun, step, currentCnfPythonStatefulCacheRun, failed]
              using congrArg (fun trace => (trace.1, [trace.2])) effects
      | some result =>
          obtain ⟨entry, next⟩ := result
          have nextValid := current_cnf_python_stateful_paired_resolve_invariant state valid _
            (cnfFormmapSortedFunction group) (fixed group) (joint group) backendState entry next step
          simp only [step, Option.map_some] at returned
          obtain ⟨rawResult, rawStep, equal⟩ := Option.map_eq_some_iff.mp returned.symm
          obtain ⟨packet, rawNext⟩ := rawResult
          obtain ⟨rfl, rfl⟩ := Prod.mk.inj equal
          have tail := ih next nextValid
            (currentCnfPythonStatefulPairedResolve state _ (cnfFormmapSortedFunction group)
              (fixed group) (joint group) backendState).2.1
          refine ⟨?_, ?_, ?_, ?_⟩
          · simpa only [currentCnfPythonStatefulPairedRun, step] using tail.1
          · simp only [currentCnfPythonStatefulPairedRun, step, currentCnfPythonStatefulCacheRun,
              rawStep, ←nextState]
            rw [tail.2.1]
            cases (currentCnfPythonStatefulCacheRun fixed joint (currentCnfPythonPairedCacheRaw next)
              (currentCnfPythonStatefulPairedResolve state _ (cnfFormmapSortedFunction group)
                (fixed group) (joint group) backendState).2.1 groups).1 <;> rfl
          · simpa only [currentCnfPythonStatefulPairedRun, step, currentCnfPythonStatefulCacheRun,
              rawStep, ←nextState] using tail.2.2.1
          · simpa only [currentCnfPythonStatefulPairedRun, step, currentCnfPythonStatefulCacheRun,
              rawStep, ←nextState, ←tracePrefix] using congrArg
                (fun rest => (rest.1,
                  (currentCnfPythonStatefulPairedResolve state _ (cnfFormmapSortedFunction group)
                    (fixed group) (joint group) backendState).2.2 :: rest.2)) tail.2.2.2

end CryptoQUBO
