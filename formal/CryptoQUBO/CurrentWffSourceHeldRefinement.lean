module
public import CryptoQUBO.CurrentWffSourceProgramProjection
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- These are observations of actual output state, not successful providers.
-- Only the just-cleared owner's name is used by a single closing phase.
def currentWffSourceChosenNames {N : Nat} {Payload : Type}
    (state : CurrentWffSourceState N Payload) (node : Fin N) : String :=
  (state.2.2.2.1 node).getD ""

def currentWffSourceChosenConstants {N : Nat} {Payload : Type}
    (state : CurrentWffSourceState N Payload) (_value : Bool) : String :=
  match state.2.1 with
  | some (.variable wire) => wire
  | _ => ""

-- A marker instruction's arity comes from the CURRENT live object read.
def currentWffSourceHeldInstruction {N : Nat} {Payload : Type}
    (original : Fin N → CurrentWffHeapShape N) (state : CurrentWffSourceState N Payload)
    (token : CurrentWffToken N) : Option (CurrentWffStackInstruction N) :=
  match token with
  | .marker node => match currentWffReadHeap original state.2.2.2.1 node with
    | .marker _ _ _ children => some (.marker node children.length)
    | _ => none
  | token => some (.token token)

-- Gate evaluation changes only the registered program and accumulated events.
theorem current_wff_source_apply_gate_controls {N : Nat} {Payload : Type} [DecidableEq Payload]
    (input : CurrentWffScalarLogicalEventInput Payload) (index : Nat)
    (before after : CurrentWffSourceState N Payload) (wire : String)
    (step : currentWffSourceApplyGate input index before = some (wire,after)) :
    after.1 = before.1 ∧ after.2.1 = before.2.1 ∧
      after.2.2.1 = before.2.2.1 ∧ after.2.2.2.1 = before.2.2.2.1 := by
  cases hg : currentWffSourceGate input index before.2.2.2.2.1 with
  | none => simp [currentWffSourceApplyGate,hg] at step
  | some pair =>
    rcases pair with ⟨selected,program⟩
    simp only [currentWffSourceApplyGate,hg,bind,Option.bind_some,pure] at step
    have eq := Prod.mk.inj (Option.some.inj step)
    rcases eq with ⟨_,eq⟩
    subst after
    exact ⟨rfl,rfl,rfl,rfl⟩

-- No Ready, semantic callback, externally chosen name, or global witness premise.
-- This is the syntactic SINGLE held-phase refinement. Consistency of these
-- observations across an entire execution is a separate ownership obligation.
theorem current_wff_source_successful_held_phase {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (before after : CurrentWffSourceState N Payload) (token : CurrentWffToken N)
    (held : before.2.1 = some token)
    (step : currentWffSourceMicroStep original payloads before = some after) :
    ∃ instruction, currentWffSourceHeldInstruction original before token = some instruction ∧
      currentWffHeldStep (currentWffSourceChosenNames after) (currentWffSourceChosenConstants after)
        instruction before.2.2.1 = some (after.2.1.map CurrentWffStackInstruction.token,after.2.2.1) := by
  cases token with
  | constant value =>
    cases hg : currentWffSourceApplyGate (.inl (.constant value)) 0 before with
    | none => simp [currentWffSourceMicroStep,held,hg] at step
    | some pair =>
      rcases pair with ⟨wire,next⟩
      simp only [currentWffSourceMicroStep,held,hg,bind,Option.bind_some,pure] at step
      have eq := Option.some.inj step
      subst after
      have frame := current_wff_source_apply_gate_controls _ 0 before next wire hg
      refine ⟨.token (.constant value),rfl,?_⟩
      simpa only [currentWffHeldStep,currentWffSourceChosenConstants,Option.map_some] using
        congrArg (fun stack => some (some (CurrentWffStackInstruction.token (.variable wire)),stack)) frame.2.2.1.symm
  | «variable» input =>
    simp only [currentWffSourceMicroStep,held] at step
    split at step
    · rename_i owner rest hs
      cases hg : currentWffSourceApplyGate (.inl (.negative input)) 0 before with
      | none => simp [hg] at step
      | some pair =>
        rcases pair with ⟨wire,next⟩
        simp only [hg,bind,Option.bind_some,pure] at step
        have eq := Option.some.inj step
        subst after
        refine ⟨.token (.variable input),rfl,?_⟩
        simp [currentWffHeldStep,hs,currentWffSourceChosenNames]
    · have eq := Option.some.inj step
      subst after
      refine ⟨.token (.variable input),rfl,?_⟩
      simp only [currentWffHeldStep]
      rfl
  | rightParen owner =>
    simp only [currentWffSourceMicroStep,held] at step
    split at step
    · rename_i right code left rest hs
      cases hg : currentWffSourceApplyGate (.inl (.binary code left right)) 0 before with
      | none => simp [hg] at step
      | some pair =>
        rcases pair with ⟨wire,next⟩
        simp only [hg,bind,Option.bind_some,pure] at step
        have eq := Option.some.inj step
        subst after
        refine ⟨.token (.rightParen owner),rfl,?_⟩
        simp [currentWffHeldStep,hs,currentWffSourceChosenNames]
    · simp at step
  | marker owner =>
    simp only [currentWffSourceMicroStep,held] at step
    cases hl : currentWffReadHeap original before.2.2.2.1 owner <;> try (solve | simp [hl] at step)
    rename_i code index payload children
    simp only [hl] at step
    cases hk : currentWffSourceLogicalKind code with
    | none => simp [hk] at step
    | some kind =>
      simp only [hk,bind,Option.bind_some] at step
      cases hp : currentWffStackPop children.length before.2.2.1 with
      | none => simp [hp] at step
      | some pair =>
        rcases pair with ⟨inputs,rest⟩
        simp only [hp,Option.bind_some] at step
        split at step
        · rename_i tail hr
          cases hg : currentWffSourceApplyGate (.inr (kind,payloads payload,inputs)) index before with
          | none => simp [hg] at step
          | some pair =>
            rcases pair with ⟨wire,next⟩
            simp only [hg,Option.bind_some,pure] at step
            have eq := Option.some.inj step
            subst after
            refine ⟨.marker owner children.length,?_,?_⟩
            · simp [currentWffSourceHeldInstruction,hl]
            · simp_all [currentWffHeldStep,currentWffSourceChosenNames]
        · simp at step
  | negative owner =>
    simp only [currentWffSourceMicroStep,held] at step
    have eq := Option.some.inj step
    subst after
    exact ⟨.token (.negative owner),rfl,rfl⟩
  | leftParen =>
    simp only [currentWffSourceMicroStep,held] at step
    have eq := Option.some.inj step
    subst after
    exact ⟨.token .leftParen,rfl,rfl⟩
  | binary code =>
    simp only [currentWffSourceMicroStep,held] at step
    have eq := Option.some.inj step
    subst after
    exact ⟨.token (.binary code),rfl,rfl⟩

-- A yielded token is recorded only when the actual generator resumes.
-- A compiler-held result is not counted as another generator token.
def currentWffSourceFetchYield {N : Nat} {Payload : Type}
    (original : Fin N → CurrentWffHeapShape N) (state : CurrentWffSourceState N Payload) :
    Option (CurrentWffToken N) :=
  match state.2.1,state.1 with
  | none,task::_ => some (currentWffTokenPlan (currentWffReadHeap original state.2.2.2.1) task).1
  | _,_ => none

-- EVERY successful actual transition is a current-heap yield, an exact clear,
-- or no change to generator/heap. The trace is derived, never a caller premise.
theorem current_wff_source_microstep_token_trace {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (before after : CurrentWffSourceState N Payload)
    (step : currentWffSourceMicroStep original payloads before = some after) :
    CurrentWffObjectTokenTrace original before.1 before.2.2.2.1
      (currentWffSourceFetchYield original before).toList after.1 after.2.2.2.1 := by
  cases held : before.2.1 with
  | none =>
    cases tasks : before.1 with
    | nil => simp [currentWffSourceMicroStep,held,tasks] at step
    | cons task rest =>
      simp only [currentWffSourceMicroStep,held,tasks] at step
      have eq := Option.some.inj step
      subst after
      simpa only [currentWffSourceFetchYield,held,tasks,Option.toList_some] using
        (CurrentWffObjectTokenTrace.yield (original:=original) task rest _ before.2.2.2.1
          before.2.2.2.1 [] (.done _ _))
  | some token =>
    simp only [currentWffSourceFetchYield,held,Option.toList_none]
    cases token with
    | constant value =>
      cases hg : currentWffSourceApplyGate (.inl (.constant value)) 0 before with
      | none => simp [currentWffSourceMicroStep,held,hg] at step
      | some pair =>
        rcases pair with ⟨wire,next⟩
        simp only [currentWffSourceMicroStep,held,hg,bind,Option.bind_some,pure] at step
        have eq := Option.some.inj step
        subst after
        have frame := current_wff_source_apply_gate_controls _ 0 before next wire hg
        simpa only [frame.1,frame.2.2.2] using
          (CurrentWffObjectTokenTrace.done (original:=original) before.1 before.2.2.2.1)
    | «variable» input =>
      simp only [currentWffSourceMicroStep,held] at step
      split at step
      · rename_i owner rest hs
        cases hg : currentWffSourceApplyGate (.inl (.negative input)) 0 before with
        | none => simp [hg] at step
        | some pair =>
          rcases pair with ⟨wire,next⟩
          simp only [hg,bind,Option.bind_some,pure] at step
          have eq := Option.some.inj step
          subst after
          have frame := current_wff_source_apply_gate_controls _ 0 before next wire hg
          rw [frame.1]
          exact .clear owner wire _ _ _ _ [] (.done _ _)
      · have eq := Option.some.inj step
        subst after
        exact .done _ _
    | rightParen owner =>
      simp only [currentWffSourceMicroStep,held] at step
      split at step
      · rename_i right code left rest hs
        cases hg : currentWffSourceApplyGate (.inl (.binary code left right)) 0 before with
        | none => simp [hg] at step
        | some pair =>
          rcases pair with ⟨wire,next⟩
          simp only [hg,bind,Option.bind_some,pure] at step
          have eq := Option.some.inj step
          subst after
          have frame := current_wff_source_apply_gate_controls _ 0 before next wire hg
          rw [frame.1]
          exact .clear owner wire _ _ _ _ [] (.done _ _)
      · simp at step
    | marker owner =>
      simp only [currentWffSourceMicroStep,held] at step
      cases hl : currentWffReadHeap original before.2.2.2.1 owner <;> try (solve | simp [hl] at step)
      rename_i code index payload children
      simp only [hl] at step
      cases hk : currentWffSourceLogicalKind code with
      | none => simp [hk] at step
      | some kind =>
        simp only [hk,bind,Option.bind_some] at step
        cases hp : currentWffStackPop children.length before.2.2.1 with
        | none => simp [hp] at step
        | some pair =>
          rcases pair with ⟨inputs,rest⟩
          simp only [hp,Option.bind_some] at step
          split at step
          · cases hg : currentWffSourceApplyGate (.inr (kind,payloads payload,inputs)) index before with
            | none => simp [hg] at step
            | some pair =>
              rcases pair with ⟨wire,next⟩
              simp only [hg,Option.bind_some,pure] at step
              have eq := Option.some.inj step
              subst after
              have frame := current_wff_source_apply_gate_controls _ index before next wire hg
              rw [frame.1]
              exact .clear owner wire _ _ _ _ [] (.done _ _)
          · simp at step
    | negative owner =>
      simp only [currentWffSourceMicroStep,held] at step
      have eq := Option.some.inj step
      subst after
      exact .done _ _
    | leftParen =>
      simp only [currentWffSourceMicroStep,held] at step
      have eq := Option.some.inj step
      subst after
      exact .done _ _
    | binary code =>
      simp only [currentWffSourceMicroStep,held] at step
      have eq := Option.some.inj step
      subst after
      exact .done _ _

-- Fuel is the observed finite run length, not a termination or resource cap.
-- The recorded tokens come from actual transition execution at each prefix.
def currentWffSourceObservedRun {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload) :
    Nat → CurrentWffSourceState N Payload → Option (List (CurrentWffToken N) × CurrentWffSourceState N Payload)
  | 0,state => some ([],state)
  | n+1,state => do
      let next ← currentWffSourceMicroStep original payloads state
      let result ← currentWffSourceObservedRun original payloads n next
      pure ((currentWffSourceFetchYield original state).toList++result.1,result.2)

theorem current_wff_source_run_observed_token_trace {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (n : Nat) (before after : CurrentWffSourceState N Payload)
    (run : CurrentWffSourceRun original payloads n before after) :
    ∃ tokens, currentWffSourceObservedRun original payloads n before = some (tokens,after) ∧
      CurrentWffObjectTokenTrace original before.1 before.2.2.2.1 tokens after.1 after.2.2.2.1 := by
  induction run with
  | zero state => exact ⟨[],rfl,.done _ _⟩
  | step n before middle after one tail ih =>
    obtain ⟨tokens,observed,trace⟩ := ih
    refine ⟨(currentWffSourceFetchYield original before).toList++tokens,?_,?_⟩
    · simp only [currentWffSourceObservedRun,one,bind,Option.bind_some,observed,pure]
    · exact current_wff_object_token_trace_append original _ _ _ _ _ _ _ _
        (current_wff_source_microstep_token_trace original payloads before middle one) trace

-- Lookup entries are immutable once present. This is syntactic cache state,
-- independent of truth assignments, Ready, or the recipe's output arity.
theorem current_wff_registered_step_cache_frame {Key : Type} [DecidableEq Key]
    (recipe : CurrentWffCacheRecipe Key) (event : CurrentWffRegisteredCacheEvent Key)
    (state : CurrentWffRegisteredCacheState Key) :
    (currentWffRegisteredCacheStep recipe event state).2.1.2.1 event.1 =
      some (currentWffRegisteredCacheStep recipe event state).1 ∧
    ∀ key outputs, state.1.2.1 key = some outputs →
      (currentWffRegisteredCacheStep recipe event state).2.1.2.1 key = some outputs := by
  cases hit : state.1.2.1 event.1 with
  | some outputs => simp only [currentWffRegisteredCacheStep,hit]; exact ⟨trivial,fun _ _ h => h⟩
  | none =>
    simp only [currentWffRegisteredCacheStep,hit,currentWffBlockCacheStep]
    refine ⟨by simp,?_⟩
    intro key outputs found
    have different : key ≠ event.1 := by intro h; subst key; rw [hit] at found; contradiction
    simp [Function.update,different,found]

theorem current_wff_source_apply_gate_cached_output {N : Nat} {Payload : Type} [DecidableEq Payload]
    (input : CurrentWffScalarLogicalEventInput Payload) (index : Nat)
    (before after : CurrentWffSourceState N Payload) (wire : String)
    (step : currentWffSourceApplyGate input index before = some (wire,after)) :
    ∃ outputs, after.2.2.2.2.1.1.2.1 (currentWffScalarLogicalRegisteredEvent input).1 = some outputs ∧
      outputs[index]? = some wire := by
  have projection := current_wff_source_apply_gate_projection before input index wire after step
  let result := currentWffRegisteredCacheStep (currentWffScalarLogicalRecipe Payload)
    (currentWffScalarLogicalRegisteredEvent input) before.2.2.2.2.1
  have selected : result.1[index]? = some wire := by
    cases hg : currentWffSourceGate input index before.2.2.2.2.1 with
    | none => simp [currentWffSourceApplyGate,hg] at step
    | some pair =>
      rcases pair with ⟨chosen,program⟩
      simp only [currentWffSourceApplyGate,hg,bind,Option.bind_some,pure] at step
      have eq := (Prod.mk.inj (Option.some.inj step)).1
      unfold currentWffSourceGate at hg
      change (result.1[index]?.map (fun w => (w,result.2))) = some (chosen,program) at hg
      cases hi : result.1[index]? with
      | none => simp [hi] at hg
      | some value =>
        simp only [hi,Option.map_some,Option.some.injEq,Prod.mk.injEq] at hg
        exact congrArg some (hg.1.trans eq)
  refine ⟨result.1,?_,selected⟩
  rw [projection.1]
  exact (current_wff_registered_step_cache_frame _ _ _).1

-- Reachable availability and program invariants are carried inductively; no
-- independent event stream or successful provider is assumed for the suffix.
theorem current_wff_source_run_cache_frame {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (n : Nat) (before after : CurrentWffSourceState N Payload)
    (run : CurrentWffSourceRun original payloads n before after)
    (available : CurrentWffSourceAvailable original before)
    (hi : CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
      currentWffScalarLogicalRegisteredDeps before.2.2.2.2.1) :
    ∀ key outputs, before.2.2.2.2.1.1.2.1 key = some outputs →
      after.2.2.2.2.1.1.2.1 key = some outputs := by
  induction run with
  | zero => exact fun _ _ found => found
  | step n before middle after one tail ih =>
    have delta := current_wff_source_microstep_program_delta original payloads before middle available one
    obtain ⟨ma,mi,_⟩ := current_wff_source_microstep_available original payloads before middle available hi one
    intro key outputs found
    apply ih ma mi key outputs
    rcases delta with same | ⟨input,_,program,_⟩
    · simpa only [same.2] using found
    · rw [program]
      exact (current_wff_registered_step_cache_frame _ _ _).2 key outputs found

-- A selected output of ANY actual gate remains that same selected cache value
-- after an entire actual suffix. This supplies ONE final constant/key lookup.
theorem current_wff_source_selected_output_final_cache {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (input : CurrentWffScalarLogicalEventInput Payload) (index : Nat)
    (before gateState middle after : CurrentWffSourceState N Payload) (wire : String)
    (gate : currentWffSourceApplyGate input index before = some (wire,gateState))
    (program : middle.2.2.2.2.1 = gateState.2.2.2.2.1)
    (n : Nat) (suffix : CurrentWffSourceRun original payloads n middle after)
    (available : CurrentWffSourceAvailable original middle)
    (hi : CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
      currentWffScalarLogicalRegisteredDeps middle.2.2.2.2.1) :
    ∃ outputs, after.2.2.2.2.1.1.2.1 (currentWffScalarLogicalRegisteredEvent input).1 = some outputs ∧
      outputs[index]? = some wire := by
  obtain ⟨outputs,cached,selected⟩ := current_wff_source_apply_gate_cached_output input index before gateState wire gate
  have mcached : middle.2.2.2.2.1.1.2.1 (currentWffScalarLogicalRegisteredEvent input).1 = some outputs := by
    simpa only [program] using cached
  exact ⟨outputs,current_wff_source_run_cache_frame original payloads n middle after suffix available hi _ _ mcached,selected⟩

-- ONE dictionary observation for all constant phases in a final state. The
-- zero/default branch is not used when the phase/suffix theorem applies.
def currentWffSourceFinalConstants {N : Nat} {Payload : Type}
    (state : CurrentWffSourceState N Payload) (value : Bool) : String :=
  (((state.2.2.2.2.1.1.2.1
    (currentWffScalarLogicalRegisteredEvent (Payload:=Payload) (.inl (.constant value))).1).getD [])[0]?).getD ""

theorem current_wff_source_constant_phase_final_lookup {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (before middle after : CurrentWffSourceState N Payload) (value : Bool)
    (held : before.2.1 = some (.constant value))
    (step : currentWffSourceMicroStep original payloads before = some middle)
    (n : Nat) (suffix : CurrentWffSourceRun original payloads n middle after)
    (available : CurrentWffSourceAvailable original middle)
    (hi : CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
      currentWffScalarLogicalRegisteredDeps middle.2.2.2.2.1) :
    ∃ wire, middle.2.1 = some (.variable wire) ∧ currentWffSourceFinalConstants after value = wire := by
  cases hg : currentWffSourceApplyGate (.inl (.constant value)) 0 before with
  | none => simp [currentWffSourceMicroStep,held,hg] at step
  | some pair =>
    rcases pair with ⟨wire,gateState⟩
    simp only [currentWffSourceMicroStep,held,hg,bind,Option.bind_some,pure] at step
    have eq := Option.some.inj step
    subst middle
    obtain ⟨outputs,cached,selected⟩ := current_wff_source_selected_output_final_cache
      original payloads (.inl (.constant value)) 0 before gateState
        (gateState.1,some (.variable wire),gateState.2.2.1,gateState.2.2.2.1,gateState.2.2.2.2.1,gateState.2.2.2.2.2)
        after wire hg rfl n suffix available hi
    refine ⟨wire,rfl,?_⟩
    simp only [currentWffSourceFinalConstants,cached,Option.getD_some,selected]

end CryptoQUBO
