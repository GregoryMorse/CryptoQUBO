module
public import CryptoQUBO.CurrentCnfPythonCacheMissProgram
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Cache lookup precedes every backend action. Failure leaves this request's
-- incoming cache intact; successful miss writes its OWN independently checked raw
-- packet. The returned event prefix exposes the actual source call order.
def currentCnfPythonCacheSourceResolve (heap : CnfCheckedCacheHeap) (n : Nat)
    (f : Assignment n → Bool) (fixed : List Nat → CurrentCnfPythonFixedReturn)
    (joint : Option CurrentCnfPythonJointPacket) :
    Option (CnfCheckedCachePacket n × CnfCheckedCacheHeap) × List CurrentCnfPythonCacheBackendEvent :=
  match heap n (cnfNaryTruthMask n f) with
  | some packet => (some (packet, heap), [])
  | none =>
      let missed := currentCnfPythonCacheMissEval n f fixed joint
        currentCnfPythonCacheMissSourceProgram .missing [] none []
      (missed.1.map (fun pair =>
        (pair.1, cnfCheckedCachePut heap n (cnfNaryTruthMask n f) pair.1)), missed.2)

theorem current_cnf_python_cache_source_hit (heap : CnfCheckedCacheHeap) (n : Nat)
    (f : Assignment n → Bool) (fixed : List Nat → CurrentCnfPythonFixedReturn)
    (joint : Option CurrentCnfPythonJointPacket) (packet : CnfCheckedCachePacket n)
    (hit : heap n (cnfNaryTruthMask n f) = some packet) :
    currentCnfPythonCacheSourceResolve heap n f fixed joint = (some (packet, heap), []) := by
  simp only [currentCnfPythonCacheSourceResolve, hit]

theorem current_cnf_python_cache_source_resolve (heap : CnfCheckedCacheHeap) (n : Nat)
    (f : Assignment n → Bool) (fixed : List Nat → CurrentCnfPythonFixedReturn)
    (joint : Option CurrentCnfPythonJointPacket) :
    (currentCnfPythonCacheSourceResolve heap n f fixed joint).1 =
      cnfCheckedCacheResolve heap n f (currentCnfPythonCacheMissOffer n f fixed joint) := by
  cases lookup : heap n (cnfNaryTruthMask n f) with
  | some stored => simp only [currentCnfPythonCacheSourceResolve, cnfCheckedCacheResolve, lookup]
  | none =>
      cases miss : (currentCnfPythonCacheMissEval n f fixed joint
          currentCnfPythonCacheMissSourceProgram .missing [] none []).1 with
      | none =>
          simp only [currentCnfPythonCacheSourceResolve, cnfCheckedCacheResolve,
            currentCnfPythonCacheMissOffer, lookup, miss, Option.map_none]
      | some result =>
          obtain ⟨packet, origin⟩ := result
          have offered : currentCnfPythonCacheMissOffer n f fixed joint = some packet := by
            simp only [currentCnfPythonCacheMissOffer, miss, Option.map_some]
          have checked := current_cnf_python_cache_miss_offer_checked n f fixed joint packet offered
          simp only [currentCnfPythonCacheSourceResolve, cnfCheckedCacheResolve,
            lookup, miss, offered, Option.map_some, ite_eq_left checked]

def currentCnfPythonCacheGroupOffer
    (fixed : List (List Int) → List Nat → CurrentCnfPythonFixedReturn)
    (joint : List (List Int) → Option CurrentCnfPythonJointPacket)
    (group : List (List Int)) :
    Option (CnfCheckedCachePacket (cnfFormmapGroupOrder group).length) :=
  currentCnfPythonCacheMissOffer _ (cnfFormmapSortedFunction group) (fixed group) (joint group)

-- Retain the partial cache and callback prefixes EVEN IF a later request fails.
-- This is stronger than the accepted run's successful-result projection.
def currentCnfPythonCacheSourceRun
    (fixed : List (List Int) → List Nat → CurrentCnfPythonFixedReturn)
    (joint : List (List Int) → Option CurrentCnfPythonJointPacket) :
    CnfCheckedCacheHeap → List (List (List Int)) →
      Option (List CnfCheckedCacheGroupResult) × CnfCheckedCacheHeap ×
        List (List CurrentCnfPythonCacheBackendEvent)
  | heap, [] => (some [], heap, [])
  | heap, group :: groups =>
      let resolved := currentCnfPythonCacheSourceResolve heap _ (cnfFormmapSortedFunction group)
        (fixed group) (joint group)
      match resolved.1 with
      | none => (none, heap, [resolved.2])
      | some (packet, next) =>
          let later := currentCnfPythonCacheSourceRun fixed joint next groups
          (later.1.map (fun rest => ⟨group, packet⟩ :: rest), later.2.1, resolved.2 :: later.2.2)

def currentCnfPythonCacheSourceRunResult
    (run : Option (List CnfCheckedCacheGroupResult) × CnfCheckedCacheHeap ×
      List (List CurrentCnfPythonCacheBackendEvent)) :
    Option (List CnfCheckedCacheGroupResult × CnfCheckedCacheHeap) :=
  run.1.map (fun results => (results, run.2.1))

theorem current_cnf_python_cache_source_run
    (fixed : List (List Int) → List Nat → CurrentCnfPythonFixedReturn)
    (joint : List (List Int) → Option CurrentCnfPythonJointPacket)
    (heap : CnfCheckedCacheHeap) (groups : List (List (List Int))) :
    currentCnfPythonCacheSourceRunResult (currentCnfPythonCacheSourceRun fixed joint heap groups) =
      cnfCheckedCacheRun (currentCnfPythonCacheGroupOffer fixed joint) heap groups := by
  induction groups generalizing heap with
  | nil => rfl
  | cons group groups ih =>
      have resolved := current_cnf_python_cache_source_resolve heap _
        (cnfFormmapSortedFunction group) (fixed group) (joint group)
      change (currentCnfPythonCacheSourceResolve heap _ (cnfFormmapSortedFunction group)
        (fixed group) (joint group)).1 =
          cnfCheckedCacheResolve heap _ (cnfFormmapSortedFunction group)
            (currentCnfPythonCacheGroupOffer fixed joint group) at resolved
      cases step : (currentCnfPythonCacheSourceResolve heap _ (cnfFormmapSortedFunction group)
          (fixed group) (joint group)).1 with
      | none =>
          simp only [currentCnfPythonCacheSourceRun, step, currentCnfPythonCacheSourceRunResult,
            cnfCheckedCacheRun, ←resolved, Option.map_none]
      | some result =>
          obtain ⟨packet, next⟩ := result
          have tail := ih next
          cases remaining : currentCnfPythonCacheSourceRun fixed joint next groups with
          | mk returned state =>
              obtain ⟨last, events⟩ := state
              cases returned with
              | none =>
                  simp only [currentCnfPythonCacheSourceRunResult, remaining, Option.map_none] at tail
                  simp only [currentCnfPythonCacheSourceRun, step, remaining,
                    currentCnfPythonCacheSourceRunResult, cnfCheckedCacheRun, ←resolved,
                    ←tail, Option.map_none]
              | some rest =>
                  simp only [currentCnfPythonCacheSourceRunResult, remaining, Option.map_some] at tail
                  simp only [currentCnfPythonCacheSourceRun, step, remaining,
                    currentCnfPythonCacheSourceRunResult, cnfCheckedCacheRun, ←resolved,
                    ←tail, Option.map_some]

end CryptoQUBO
