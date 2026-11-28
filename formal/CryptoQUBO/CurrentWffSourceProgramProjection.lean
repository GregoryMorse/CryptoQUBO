module
public import CryptoQUBO.CurrentWffSourceAvailability
public import CryptoQUBO.CurrentWffProgramEmission
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_wff_registered_run_append_state {Key : Type} [DecidableEq Key]
    (recipe : CurrentWffCacheRecipe Key) (state : CurrentWffRegisteredCacheState Key)
    (first second : List (CurrentWffRegisteredCacheEvent Key)) :
    (currentWffRegisteredCacheRun recipe state (first++second)).2 =
      (currentWffRegisteredCacheRun recipe (currentWffRegisteredCacheRun recipe state first).2 second).2 := by
  induction first generalizing state with
  | nil => rfl
  | cons event first ih =>
    exact ih (currentWffRegisteredCacheStep recipe event state).2

theorem current_wff_registered_ready_append {Key : Type} [DecidableEq Key]
    (recipe : CurrentWffCacheRecipe Key) (state : CurrentWffRegisteredCacheState Key)
    (first second : List (CurrentWffRegisteredCacheEvent Key)) :
    CurrentWffRegisteredCacheReady recipe state (first++second) ↔
      CurrentWffRegisteredCacheReady recipe state first ∧
      CurrentWffRegisteredCacheReady recipe (currentWffRegisteredCacheRun recipe state first).2 second := by
  induction first generalizing state with
  | nil => simp [CurrentWffRegisteredCacheReady,currentWffRegisteredCacheRun]
  | cons event first ih =>
    simp only [List.cons_append,CurrentWffRegisteredCacheReady,currentWffRegisteredCacheRun,ih,and_assoc]

theorem current_wff_source_apply_gate_projection {N : Nat} {Payload : Type} [DecidableEq Payload]
    (state : CurrentWffSourceState N Payload) (input : CurrentWffScalarLogicalEventInput Payload)
    (index : Nat) (wire : String) (next : CurrentWffSourceState N Payload)
    (step : currentWffSourceApplyGate input index state = some (wire,next)) :
    next.2.2.2.2.1 = (currentWffRegisteredCacheStep (currentWffScalarLogicalRecipe Payload)
      (currentWffScalarLogicalRegisteredEvent input) state.2.2.2.2.1).2 ∧
      next.2.2.2.2.2 = state.2.2.2.2.2++[input] := by
  cases hg : currentWffSourceGate input index state.2.2.2.2.1 with
  | none => simp [currentWffSourceApplyGate,hg] at step
  | some pair =>
    rcases pair with ⟨selected,program⟩
    simp only [currentWffSourceApplyGate,hg,bind,Option.bind_some,pure,Option.some.injEq] at step
    obtain ⟨rfl,rfl⟩ := step
    unfold currentWffSourceGate at hg
    cases hw : (currentWffRegisteredCacheStep (currentWffScalarLogicalRecipe Payload)
        (currentWffScalarLogicalRegisteredEvent input) state.2.2.2.2.1).1[index]? with
    | none => simp [hw] at hg
    | some found =>
      simp only [hw,Option.map_some,Option.some.injEq,Prod.mk.injEq] at hg
      exact ⟨hg.2.symm,rfl⟩

def CurrentWffSourceProgramDelta {N : Nat} {Payload : Type} [DecidableEq Payload]
    (before after : CurrentWffSourceState N Payload) : Prop :=
  (after.2.2.2.2.2 = before.2.2.2.2.2 ∧ after.2.2.2.2.1 = before.2.2.2.2.1) ∨
    ∃ input : CurrentWffScalarLogicalEventInput Payload,
      after.2.2.2.2.2 = before.2.2.2.2.2++[input] ∧
      after.2.2.2.2.1 = (currentWffRegisteredCacheStep (currentWffScalarLogicalRecipe Payload)
        (currentWffScalarLogicalRegisteredEvent input) before.2.2.2.2.1).2 ∧
      (currentWffScalarLogicalRecipe Payload).1 (currentWffScalarLogicalRegisteredEvent input).1 ⊆
        before.2.2.2.2.1.1.2.2.2

-- Actual event extraction and its Ready proof. Availability, proved reachable
-- separately, is the ONLY operational hypothesis; no supplied event/provider.
theorem current_wff_source_microstep_program_delta {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (state next : CurrentWffSourceState N Payload)
    (available : CurrentWffSourceAvailable original state)
    (step : currentWffSourceMicroStep original payloads state = some next) :
    CurrentWffSourceProgramDelta state next := by
  cases hh : state.2.1 with
  | none =>
    cases ht : state.1 with
    | nil => simp [currentWffSourceMicroStep,hh,ht] at step
    | cons task rest =>
      simp only [currentWffSourceMicroStep,hh,ht] at step
      have step := Option.some.inj step
      subst next
      exact .inl ⟨rfl,rfl⟩
  | some token =>
    cases token with
    | constant value =>
      cases hg : currentWffSourceApplyGate (.inl (.constant value)) 0 state with
      | none => simp [currentWffSourceMicroStep,hh,hg] at step
      | some pair =>
        rcases pair with ⟨wire,gateState⟩
        simp only [currentWffSourceMicroStep,hh,hg,bind,Option.bind_some,pure] at step
        have step := Option.some.inj step
        subst next
        obtain ⟨hp,he⟩ := current_wff_source_apply_gate_projection state _ 0 wire gateState hg
        refine .inr ⟨.inl (.constant value),he,hp,?_⟩
        simp [currentWffScalarLogicalRecipe,currentWffScalarLogicalRegisteredEvent,
          currentWffScalarRegisteredEvent,currentWffScalarInputs]
    | «variable» input =>
      simp only [currentWffSourceMicroStep,hh] at step
      split at step
      · rename_i owner rest hs
        cases hg : currentWffSourceApplyGate (.inl (.negative input)) 0 state with
        | none => simp [hg] at step
        | some pair =>
          rcases pair with ⟨wire,gateState⟩
          simp only [hg,bind,Option.bind_some,pure] at step
          have step := Option.some.inj step
          subst next
          obtain ⟨hp,he⟩ := current_wff_source_apply_gate_projection state _ 0 wire gateState hg
          refine .inr ⟨.inl (.negative input),he,hp,?_⟩
          simpa [currentWffScalarLogicalRecipe,currentWffScalarLogicalRegisteredEvent,
            currentWffScalarRegisteredEvent,currentWffScalarInputs] using available.2.2.2.1 input hh
      · have step := Option.some.inj step
        subst next
        exact .inl ⟨rfl,rfl⟩
    | rightParen owner =>
      simp only [currentWffSourceMicroStep,hh] at step
      split at step
      · rename_i right code left rest hs
        cases hg : currentWffSourceApplyGate (.inl (.binary code left right)) 0 state with
        | none => simp [hg] at step
        | some pair =>
          rcases pair with ⟨wire,gateState⟩
          simp only [hg,bind,Option.bind_some,pure] at step
          have step := Option.some.inj step
          subst next
          obtain ⟨hp,he⟩ := current_wff_source_apply_gate_projection state _ 0 wire gateState hg
          refine .inr ⟨.inl (.binary code left right),he,hp,?_⟩
          apply (current_wff_source_input_scope (.inl (.binary code left right))).trans
          intro w hw
          simp only [currentWffSourceInputNames,currentWffScalarInputs,Finset.mem_insert,Finset.mem_singleton] at hw
          apply available.2.2.1 w
          rcases hw with rfl | rfl <;> simp [hs]
      · simp at step
    | marker owner =>
      cases hl : currentWffReadHeap original state.2.2.2.1 owner <;>
        try (solve | simp [currentWffSourceMicroStep,hh,hl] at step)
      rename_i code index payload children
      cases hk : currentWffSourceLogicalKind code with
      | none => simp [currentWffSourceMicroStep,hh,hl,hk] at step
      | some kind =>
        cases hp : currentWffStackPop children.length state.2.2.1 with
        | none => simp [currentWffSourceMicroStep,hh,hl,hk,hp] at step
        | some pair =>
          rcases pair with ⟨inputs,remaining⟩
          simp only [currentWffSourceMicroStep,hh,hl,hk,hp,bind,Option.bind_some] at step
          split at step
          · rename_i _ rest
            cases hg : currentWffSourceApplyGate (.inr (kind,payloads payload,inputs)) index state with
            | none => simp [hg] at step
            | some pair =>
              rcases pair with ⟨wire,gateState⟩
              simp only [hg,Option.bind_some,pure] at step
              have step := Option.some.inj step
              subst next
              obtain ⟨hprogram,he⟩ := current_wff_source_apply_gate_projection state _ index wire gateState hg
              refine .inr ⟨.inr (kind,payloads payload,inputs),he,hprogram,?_⟩
              apply (current_wff_source_input_scope (.inr (kind,payloads payload,inputs))).trans
              intro w hw
              exact available.2.2.1 w
                (current_wff_stack_pop_name_origin _ _ _ _ hp w (List.mem_toFinset.mp hw))
          · simp at step
    | negative owner =>
      simp only [currentWffSourceMicroStep,hh] at step
      have step := Option.some.inj step
      subst next
      exact .inl ⟨rfl,rfl⟩
    | leftParen =>
      simp only [currentWffSourceMicroStep,hh] at step
      have step := Option.some.inj step
      subst next
      exact .inl ⟨rfl,rfl⟩
    | binary code =>
      simp only [currentWffSourceMicroStep,hh] at step
      have step := Option.some.inj step
      subst next
      exact .inl ⟨rfl,rfl⟩

def CurrentWffSourceProgramHistory {N : Nat} {Payload : Type} [DecidableEq Payload]
    (reserved : Finset String) (state : CurrentWffSourceState N Payload) : Prop :=
  state.2.2.2.2.1 = (currentWffRegisteredCacheRun (currentWffScalarLogicalRecipe Payload)
    (currentWffRegisteredCacheInitial reserved) (state.2.2.2.2.2.map currentWffScalarLogicalRegisteredEvent)).2 ∧
  CurrentWffRegisteredCacheReady (currentWffScalarLogicalRecipe Payload)
    (currentWffRegisteredCacheInitial reserved) (state.2.2.2.2.2.map currentWffScalarLogicalRegisteredEvent)

theorem current_wff_source_initial_program_history {N : Nat} {Payload : Type} [DecidableEq Payload]
    (node : Fin N) (reserved : Finset String) :
    CurrentWffSourceProgramHistory reserved (currentWffSourceInitial Payload node reserved) := by
  exact ⟨rfl,trivial⟩

theorem current_wff_source_delta_program_history {N : Nat} {Payload : Type} [DecidableEq Payload]
    (reserved : Finset String) (before after : CurrentWffSourceState N Payload)
    (history : CurrentWffSourceProgramHistory reserved before)
    (delta : CurrentWffSourceProgramDelta before after) :
    CurrentWffSourceProgramHistory reserved after := by
  rcases delta with ⟨he,hp⟩ | ⟨input,he,hp,ready⟩
  · constructor
    · rw [hp,he]; exact history.1
    · rw [he]; exact history.2
  · have program : (currentWffRegisteredCacheRun (currentWffScalarLogicalRecipe Payload)
        (currentWffRegisteredCacheInitial reserved) (after.2.2.2.2.2.map currentWffScalarLogicalRegisteredEvent)).2 =
        (currentWffRegisteredCacheStep (currentWffScalarLogicalRecipe Payload)
          (currentWffScalarLogicalRegisteredEvent input) before.2.2.2.2.1).2 := by
      rw [he,List.map_append,List.map_singleton,current_wff_registered_run_append_state,← history.1]
      rfl
    refine ⟨hp.trans program.symm,?_⟩
    rw [he,List.map_append,List.map_singleton]
    apply (current_wff_registered_ready_append _ _ _ _).mpr
    refine ⟨history.2,?_⟩
    rw [← history.1]
    exact ⟨ready,trivial⟩

theorem current_wff_source_run_program_history {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (reserved : Finset String) (n : Nat) (before after : CurrentWffSourceState N Payload)
    (run : CurrentWffSourceRun original payloads n before after)
    (available : CurrentWffSourceAvailable original before)
    (hi : CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
      currentWffScalarLogicalRegisteredDeps before.2.2.2.2.1)
    (history : CurrentWffSourceProgramHistory reserved before) :
    CurrentWffSourceProgramHistory reserved after := by
  induction run with
  | zero => exact history
  | step n before middle after one tail ih =>
    have delta := current_wff_source_microstep_program_delta original payloads before middle available one
    have mh := current_wff_source_delta_program_history reserved before middle history delta
    obtain ⟨ma,mi,_⟩ := current_wff_source_microstep_available original payloads before middle available hi one
    exact ih ma mi mh

-- Ready and replay equality are conclusions of actual execution from the empty
-- compiler state. The caller supplies only the original variable reservation.
theorem current_wff_source_initial_run_program {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (node : Fin N) (reserved : Finset String)
    (covered : ∀ id wire, original id = .variable wire → wire ∈ reserved)
    (n : Nat) (after : CurrentWffSourceState N Payload)
    (run : CurrentWffSourceRun original payloads n (currentWffSourceInitial Payload node reserved) after) :
    CurrentWffSourceProgramHistory reserved after := by
  exact current_wff_source_run_program_history original payloads reserved n _ after run
    (current_wff_source_initial_available original node reserved covered)
    (current_wff_registered_cache_initial _ _ reserved)
    (current_wff_source_initial_program_history node reserved)

-- ONE assignment for the complete actual event history and its final own log /
-- cache, including parity metadata. Root assertion and original expression
-- semantics remain separate obligations, not hidden premises or conclusions.
theorem current_wff_source_initial_run_numeric_witness {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (node : Fin N) (reserved : Finset String)
    (covered : ∀ id wire, original id = .variable wire → wire ∈ reserved)
    (n : Nat) (after : CurrentWffSourceState N Payload)
    (run : CurrentWffSourceRun original payloads n (currentWffSourceInitial Payload node reserved) after)
    (assignment : String → Bool) :
    ∃ extended : String → Bool, ∃ numeric : Nat → Bool,
      (∀ wire ∈ reserved, extended wire = assignment wire) ∧
      numeric = currentWffNumericAssignment after.2.2.2.2.1.2.1 extended ∧
      CurrentWffProgramNumericModel after.2.2.2.2.1 numeric ∧
      CurrentWffBlockCacheSatisfied (currentWffScalarLogicalRecipe Payload) extended after.2.2.2.2.1.1 ∧
      ∀ key outputs, after.2.2.2.2.1.1.2.1 key = some outputs →
        outputs.map extended = (currentWffScalarLogicalRecipe Payload).2.2 extended key := by
  have history := current_wff_source_initial_run_program original payloads node reserved covered n after run
  simpa only [← history.1] using
    (current_wff_scalar_logical_program_numeric_witness reserved after.2.2.2.2.2 history.2 assignment).2.2

end CryptoQUBO
