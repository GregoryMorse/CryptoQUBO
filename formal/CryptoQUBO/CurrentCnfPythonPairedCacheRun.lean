module
public import CryptoQUBO.CurrentCnfPythonPairedCacheState
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def CurrentCnfPythonCacheGroupEntry : Type := List (List Int) × CurrentCnfPythonCacheEntry

def currentCnfPythonCacheGroupEntryOf (result : CnfCheckedCacheGroupResult) :
    CurrentCnfPythonCacheGroupEntry :=
  (result.1, currentCnfPythonCacheEntryOf result.2)

def currentCnfPythonPairedCacheRun
    (fixed : List (List Int) → List Nat → CurrentCnfPythonFixedReturn)
    (joint : List (List Int) → Option CurrentCnfPythonJointPacket) :
    CurrentCnfPythonPairedCache → List (List (List Int)) →
      Option (List CurrentCnfPythonCacheGroupEntry) × CurrentCnfPythonPairedCache ×
        List (List CurrentCnfPythonCacheBackendEvent)
  | state, [] => (some [], state, [])
  | state, group :: groups =>
      let resolved := currentCnfPythonPairedCacheResolve state _ (cnfFormmapSortedFunction group)
        (fixed group) (joint group)
      match resolved.1 with
      | none => (none, state, [resolved.2])
      | some (entry, next) =>
          let later := currentCnfPythonPairedCacheRun fixed joint next groups
          (later.1.map (fun rest => (group, entry) :: rest), later.2.1, resolved.2 :: later.2.2)

-- Both runs retain their actual partial heap and event prefixes on failure.
-- The fresh-state invariant is derived below rather than supplied by the caller.
theorem current_cnf_python_paired_cache_run
    (fixed : List (List Int) → List Nat → CurrentCnfPythonFixedReturn)
    (joint : List (List Int) → Option CurrentCnfPythonJointPacket)
    (state : CurrentCnfPythonPairedCache) (valid : CurrentCnfPythonPairedCacheInvariant state)
    (groups : List (List (List Int))) :
    CurrentCnfPythonPairedCacheInvariant (currentCnfPythonPairedCacheRun fixed joint state groups).2.1 ∧
    (currentCnfPythonPairedCacheRun fixed joint state groups).1 =
      (currentCnfPythonCacheSourceRun fixed joint (currentCnfPythonPairedCacheRaw state) groups).1.map
        (List.map currentCnfPythonCacheGroupEntryOf) ∧
    currentCnfPythonPairedCacheRaw (currentCnfPythonPairedCacheRun fixed joint state groups).2.1 =
      (currentCnfPythonCacheSourceRun fixed joint (currentCnfPythonPairedCacheRaw state) groups).2.1 ∧
    (currentCnfPythonPairedCacheRun fixed joint state groups).2.2 =
      (currentCnfPythonCacheSourceRun fixed joint (currentCnfPythonPairedCacheRaw state) groups).2.2 := by
  induction groups generalizing state with
  | nil => exact ⟨valid, rfl, rfl, rfl⟩
  | cons group groups ih =>
      have projection := current_cnf_python_paired_cache_resolve_projection state valid _
        (cnfFormmapSortedFunction group) (fixed group) (joint group)
      have returned := congrArg Prod.fst projection
      have events := congrArg Prod.snd projection
      dsimp only at returned events
      cases step : (currentCnfPythonPairedCacheResolve state _ (cnfFormmapSortedFunction group)
          (fixed group) (joint group)).1 with
      | none =>
          simp only [step, Option.map_none] at returned
          have failed := Option.map_eq_none_iff.mp returned.symm
          refine ⟨?_, ?_, ?_, ?_⟩
          · simpa only [currentCnfPythonPairedCacheRun, step] using valid
          · simp only [currentCnfPythonPairedCacheRun, step, currentCnfPythonCacheSourceRun,
              failed, Option.map_none]
          · simp only [currentCnfPythonPairedCacheRun, step, currentCnfPythonCacheSourceRun, failed]
          · simpa only [currentCnfPythonPairedCacheRun, step, currentCnfPythonCacheSourceRun, failed]
              using congrArg (fun trace => [trace]) events
      | some result =>
          obtain ⟨entry, next⟩ := result
          have nextValid := current_cnf_python_paired_cache_resolve_invariant state valid _
            (cnfFormmapSortedFunction group) (fixed group) (joint group) entry next step
          simp only [step, Option.map_some] at returned
          obtain ⟨rawResult, rawStep, equal⟩ := Option.map_eq_some_iff.mp returned.symm
          obtain ⟨packet, rawNext⟩ := rawResult
          obtain ⟨rfl, rfl⟩ := Prod.mk.inj equal
          have tail := ih next nextValid
          refine ⟨?_, ?_, ?_, ?_⟩
          · simpa only [currentCnfPythonPairedCacheRun, step] using tail.1
          · simp only [currentCnfPythonPairedCacheRun, step, currentCnfPythonCacheSourceRun, rawStep]
            rw [tail.2.1]
            cases (currentCnfPythonCacheSourceRun fixed joint (currentCnfPythonPairedCacheRaw next) groups).1 <;> rfl
          · simpa only [currentCnfPythonPairedCacheRun, step, currentCnfPythonCacheSourceRun,
              rawStep] using tail.2.2.1
          · simpa only [currentCnfPythonPairedCacheRun, step, currentCnfPythonCacheSourceRun,
              rawStep, events] using congrArg
                (fun prefixes => (currentCnfPythonCacheSourceResolve
                  (currentCnfPythonPairedCacheRaw state) _ (cnfFormmapSortedFunction group)
                  (fixed group) (joint group)).2 :: prefixes) tail.2.2.2

def currentCnfPythonPairedCacheRunResult
    (run : Option (List CurrentCnfPythonCacheGroupEntry) × CurrentCnfPythonPairedCache ×
      List (List CurrentCnfPythonCacheBackendEvent)) :
    Option (List CurrentCnfPythonCacheGroupEntry × CurrentCnfPythonPairedCache) :=
  run.1.map (fun entries => (entries, run.2.1))

theorem current_cnf_python_paired_cache_run_result
    (fixed : List (List Int) → List Nat → CurrentCnfPythonFixedReturn)
    (joint : List (List Int) → Option CurrentCnfPythonJointPacket)
    (state : CurrentCnfPythonPairedCache) (valid : CurrentCnfPythonPairedCacheInvariant state)
    (groups : List (List (List Int))) :
    (currentCnfPythonPairedCacheRunResult (currentCnfPythonPairedCacheRun fixed joint state groups)).map
        (fun result => (result.1, currentCnfPythonPairedCacheRaw result.2)) =
    (currentCnfPythonCacheSourceRunResult
      (currentCnfPythonCacheSourceRun fixed joint (currentCnfPythonPairedCacheRaw state) groups)).map
        (fun result => (result.1.map currentCnfPythonCacheGroupEntryOf, result.2)) := by
  obtain ⟨_, returned, last, _⟩ := current_cnf_python_paired_cache_run fixed joint state valid groups
  simp only [currentCnfPythonPairedCacheRunResult, currentCnfPythonCacheSourceRunResult,
    returned, Option.map_map]
  congr 1
  funext results
  exact Prod.ext rfl last

def currentCnfPythonCacheEntryMap (vm : Nat → Option String)
    (result : CurrentCnfPythonCacheGroupEntry) : MixedSourceMap :=
  cnfFormmapGroupMap result.1 vm result.2.1 result.2.2.1
    (ilpPackedExtract (cnfFormmapGroupOrder result.1).length result.2.1 result.2.2.2)

theorem current_cnf_python_cache_entry_maps (vm : Nat → Option String)
    (results : List CnfCheckedCacheGroupResult) :
    (results.map currentCnfPythonCacheGroupEntryOf).map (currentCnfPythonCacheEntryMap vm) =
      results.map (cnfCheckedCacheResultMap vm) := by
  simp only [List.map_map]
  rfl

theorem current_cnf_python_paired_cache_fresh
    (fixed : List (List Int) → List Nat → CurrentCnfPythonFixedReturn)
    (joint : List (List Int) → Option CurrentCnfPythonJointPacket)
    (groups : List (List (List Int))) :
    CurrentCnfPythonPairedCacheInvariant
      (currentCnfPythonPairedCacheRun fixed joint currentCnfPythonPairedCacheEmpty groups).2.1 :=
  (current_cnf_python_paired_cache_run fixed joint currentCnfPythonPairedCacheEmpty
    current_cnf_python_paired_cache_empty groups).1

end CryptoQUBO
