module
public import CryptoQUBO.CurrentCnfPythonStatefulMiss
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def currentCnfPythonStatefulCacheResolve {St : Type} (heap : CnfCheckedCacheHeap)
    (n : Nat) (f : Assignment n → Bool)
    (fixed : St → List Nat → CurrentCnfPythonFixedReturn × St)
    (joint : St → Option CurrentCnfPythonJointPacket × St) (state : St) :
    Option (CnfCheckedCachePacket n × CnfCheckedCacheHeap) × St ×
      List CurrentCnfPythonCacheBackendEvent :=
  match heap n (cnfNaryTruthMask n f) with
  | some packet => (some (packet, heap), state, [])
  | none =>
      let missed := currentCnfPythonStatefulMissEval n f fixed joint
        currentCnfPythonCacheMissSourceProgram state .missing [] none []
      (missed.1.map (fun pair =>
        (pair.1, cnfCheckedCachePut heap n (cnfNaryTruthMask n f) pair.1)), missed.2)

theorem current_cnf_python_stateful_cache_hit {St : Type}
    (heap : CnfCheckedCacheHeap) (n : Nat) (f : Assignment n → Bool)
    (fixed : St → List Nat → CurrentCnfPythonFixedReturn × St)
    (joint : St → Option CurrentCnfPythonJointPacket × St) (state : St)
    (packet : CnfCheckedCachePacket n) (hit : heap n (cnfNaryTruthMask n f)=some packet) :
    currentCnfPythonStatefulCacheResolve heap n f fixed joint state =
      (some (packet, heap), state, []) := by
  simp only [currentCnfPythonStatefulCacheResolve, hit]

theorem current_cnf_python_stateful_cache_resolve {St : Type}
    (heap : CnfCheckedCacheHeap) (n : Nat) (f : Assignment n → Bool)
    (fixed : St → List Nat → CurrentCnfPythonFixedReturn × St)
    (joint : St → Option CurrentCnfPythonJointPacket × St) (state : St) :
    (currentCnfPythonStatefulCacheResolve heap n f fixed joint state).1 =
      cnfCheckedCacheResolve heap n f
        ((currentCnfPythonStatefulMissEval n f fixed joint currentCnfPythonCacheMissSourceProgram
          state .missing [] none []).1.map Prod.fst) := by
  cases lookup : heap n (cnfNaryTruthMask n f) with
  | some stored => simp only [currentCnfPythonStatefulCacheResolve, cnfCheckedCacheResolve, lookup]
  | none =>
      cases miss : (currentCnfPythonStatefulMissEval n f fixed joint
          currentCnfPythonCacheMissSourceProgram state .missing [] none []).1 with
      | none => simp only [currentCnfPythonStatefulCacheResolve, cnfCheckedCacheResolve,
          lookup, miss, Option.map_none]
      | some result =>
          obtain ⟨packet, origin⟩ := result
          obtain ⟨target, checked⟩ := current_cnf_python_stateful_miss_checked n f fixed joint
            currentCnfPythonCacheMissSourceProgram state .missing [] none [] packet origin miss
          have key : cnfCheckedCachePacketKey packet=cnfNaryTruthMask n f :=
            congrArg (cnfNaryTruthMask n) target
          simp only [currentCnfPythonStatefulCacheResolve, cnfCheckedCacheResolve,
            lookup, miss, Option.map_some, ite_eq_left (And.intro key checked)]

-- The cache, backend state, and callback prefixes survive failure of a later
-- group. A hit leaves backend state unchanged and invokes neither callback.
def currentCnfPythonStatefulCacheRun {St : Type}
    (fixed : List (List Int) → St → List Nat → CurrentCnfPythonFixedReturn × St)
    (joint : List (List Int) → St → Option CurrentCnfPythonJointPacket × St) :
    CnfCheckedCacheHeap → St → List (List (List Int)) →
      Option (List CnfCheckedCacheGroupResult) × CnfCheckedCacheHeap × St ×
        List (List CurrentCnfPythonCacheBackendEvent)
  | heap, state, [] => (some [], heap, state, [])
  | heap, state, group :: groups =>
      let resolved := currentCnfPythonStatefulCacheResolve heap _ (cnfFormmapSortedFunction group)
        (fixed group) (joint group) state
      match resolved.1 with
      | none => (none, heap, resolved.2.1, [resolved.2.2])
      | some (packet, next) =>
          let later := currentCnfPythonStatefulCacheRun fixed joint next resolved.2.1 groups
          (later.1.map (fun rest => ⟨group, packet⟩ :: rest), later.2.1,
            later.2.2.1, resolved.2.2 :: later.2.2.2)

theorem current_cnf_python_stateful_cache_run_sound {St : Type}
    (fixed : List (List Int) → St → List Nat → CurrentCnfPythonFixedReturn × St)
    (joint : List (List Int) → St → Option CurrentCnfPythonJointPacket × St)
    (groups : List (List (List Int))) (heap : CnfCheckedCacheHeap)
    (valid : CnfCheckedCacheInvariant heap) (state : St)
    (results : List CnfCheckedCacheGroupResult)
    (success : (currentCnfPythonStatefulCacheRun fixed joint heap state groups).1=some results) :
    CnfCheckedCacheInvariant (currentCnfPythonStatefulCacheRun fixed joint heap state groups).2.1 ∧
      results.map Sigma.fst=groups ∧ ∀ result∈results,
        cnfCheckedCachePacketKey result.2=cnfNaryTruthMask _ (cnfFormmapSortedFunction result.1) ∧
        cnfCheckedCachePacketCheck result.2=true := by
  induction groups generalizing heap state results with
  | nil =>
      simp only [currentCnfPythonStatefulCacheRun, Option.some.injEq] at success
      subst results
      exact ⟨valid, rfl, by intro result h; cases h⟩
  | cons group groups ih =>
      cases step : (currentCnfPythonStatefulCacheResolve heap _ (cnfFormmapSortedFunction group)
          (fixed group) (joint group) state).1 with
      | none => simp only [currentCnfPythonStatefulCacheRun, step] at success; cases success
      | some returned =>
          obtain ⟨packet, next⟩ := returned
          have checkedStep := current_cnf_python_stateful_cache_resolve heap _
            (cnfFormmapSortedFunction group) (fixed group) (joint group) state
          rw [step] at checkedStep
          obtain ⟨nextValid, key, check⟩ := current_cnf_checked_cache_success heap valid _ _ _
            packet next checkedStep.symm
          simp only [currentCnfPythonStatefulCacheRun, step] at success
          obtain ⟨rest, tailSuccess, rfl⟩ := Option.map_eq_some_iff.mp success
          obtain ⟨lastValid, groupOrder, packetChecks⟩ := ih next nextValid _ rest tailSuccess
          refine ⟨?_, ?_, ?_⟩
          · simpa only [currentCnfPythonStatefulCacheRun, step] using lastValid
          · change group :: rest.map Sigma.fst = group :: groups
            rw [groupOrder]
          · intro result member
            rcases List.mem_cons.mp member with equal | member
            · subst result; exact ⟨key, check⟩
            · exact packetChecks result member

theorem current_cnf_python_stateful_cache_run_providers {St : Type}
    (fixed : List (List Int) → St → List Nat → CurrentCnfPythonFixedReturn × St)
    (joint : List (List Int) → St → Option CurrentCnfPythonJointPacket × St)
    (groups : List (List (List Int))) (state : St)
    (results : List CnfCheckedCacheGroupResult)
    (success : (currentCnfPythonStatefulCacheRun fixed joint cnfCheckedCacheEmpty state groups).1=some results)
    (vm : Nat → Option String) :
    results.map Sigma.fst=groups ∧ ∀ result∈results,
      MixedSourceProvider (cnfCheckedCacheResultMap vm result) := by
  obtain ⟨_, order, checks⟩ := current_cnf_python_stateful_cache_run_sound fixed joint groups
    cnfCheckedCacheEmpty current_cnf_checked_cache_empty state results success
  refine ⟨order, ?_⟩
  intro result member
  obtain ⟨key, check⟩ := checks result member
  have target := current_cnf_nary_truth_mask_injective _ _ _ key
  have provider := current_ilp_fixed_return_checked_provider result.2.2.2.1 result.2.2.1
    result.2.2.2.2 check
  change IlpFunctionProvider _ _ (fun u => cnfFormmapSortedFunction result.1 u=true)
  simpa only [target] using provider.2

end CryptoQUBO
