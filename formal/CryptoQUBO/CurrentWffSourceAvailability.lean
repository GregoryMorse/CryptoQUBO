module
public import CryptoQUBO.CurrentWffSourceMachine
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Availability is operational name provenance, not truth. Pending emit tokens
-- are included: otherwise an arbitrary stored VAR could bypass the heap check.
def CurrentWffSourceAvailable {N : Nat} {Payload : Type}
    (original : Fin N → CurrentWffHeapShape N) (state : CurrentWffSourceState N Payload) : Prop :=
  (∀ node wire, original node = .variable wire → wire ∈ state.2.2.2.2.1.1.2.2.2) ∧
  (∀ node wire, state.2.2.2.1 node = some wire → wire ∈ state.2.2.2.2.1.1.2.2.2) ∧
  (∀ wire, .variable wire ∈ state.2.2.1 → wire ∈ state.2.2.2.2.1.1.2.2.2) ∧
  (∀ wire, state.2.1 = some (.variable wire) → wire ∈ state.2.2.2.2.1.1.2.2.2) ∧
  (∀ wire, .emit (.variable wire) ∈ state.1 → wire ∈ state.2.2.2.2.1.1.2.2.2)

theorem current_wff_source_initial_available {N : Nat} {Payload : Type}
    (original : Fin N → CurrentWffHeapShape N) (node : Fin N) (reserved : Finset String)
    (covered : ∀ n wire, original n = .variable wire → wire ∈ reserved) :
    CurrentWffSourceAvailable original (currentWffSourceInitial Payload node reserved) := by
  refine ⟨?_,?_,?_,?_,?_⟩
  · exact covered
  · simp [currentWffSourceInitial]
  · simp [currentWffSourceInitial]
  · simp [currentWffSourceInitial]
  · simp [currentWffSourceInitial]

theorem current_wff_source_available_grow {N : Nat} {Payload : Type}
    (original : Fin N → CurrentWffHeapShape N) (state : CurrentWffSourceState N Payload)
    (available : CurrentWffSourceAvailable original state)
    (program : CurrentWffRegisteredCacheState (Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload)))
    (events : List (CurrentWffScalarLogicalEventInput Payload))
    (frame : state.2.2.2.2.1.1.2.2.2 ⊆ program.1.2.2.2) :
    CurrentWffSourceAvailable original ((state).1,(state).2.1,(state).2.2.1,(state).2.2.2.1,program,events) := by
  exact ⟨fun n w h => frame (available.1 n w h),
    fun n w h => frame (available.2.1 n w h),
    fun w h => frame (available.2.2.1 w h),
    fun w h => frame (available.2.2.2.1 w h),
    fun w h => frame (available.2.2.2.2 w h)⟩

theorem current_wff_source_read_variable_available {N : Nat} {Payload : Type}
    (original : Fin N → CurrentWffHeapShape N) (state : CurrentWffSourceState N Payload)
    (available : CurrentWffSourceAvailable original state) (node : Fin N) (wire : String)
    (read : currentWffReadHeap original state.2.2.2.1 node = .variable wire) :
    wire ∈ state.2.2.2.2.1.1.2.2.2 := by
  cases hc : state.2.2.2.1 node with
  | none => exact available.1 node wire (by simpa [currentWffReadHeap,hc] using read)
  | some name =>
    have he : name = wire := by simpa [currentWffReadHeap,hc] using read
    subst name
    exact available.2.1 node wire hc

theorem current_wff_source_fetch_available {N : Nat} {Payload : Type}
    (original : Fin N → CurrentWffHeapShape N) (state : CurrentWffSourceState N Payload)
    (available : CurrentWffSourceAvailable original state) (task : CurrentWffTokenTask N)
    (rest : List (CurrentWffTokenTask N)) (tasks : state.1 = task::rest) :
    let plan := currentWffTokenPlan (currentWffReadHeap original state.2.2.2.1) task
    CurrentWffSourceAvailable original (plan.2++rest,some plan.1,(state).2.2.1,(state).2.2.2.1,(state).2.2.2.2.1,(state).2.2.2.2.2) := by
  let plan := currentWffTokenPlan (currentWffReadHeap original state.2.2.2.1) task
  have yielded : ∀ wire, plan.1 = .variable wire → wire ∈ state.2.2.2.2.1.1.2.2.2 := by
    intro wire hw
    cases task with
    | emit token =>
      have he : token = .variable wire := hw
      subst token
      exact available.2.2.2.2 wire (by simp [tasks])
    | expression node =>
      cases hs : currentWffReadHeap original state.2.2.2.1 node <;>
        simp [plan,currentWffTokenPlan,hs] at hw
      exact current_wff_source_read_variable_available original state available node wire (by simpa [hw] using hs)
  have noNew : ∀ wire, .emit (.variable wire) ∉ plan.2 := by
    intro wire
    cases task with
    | emit token => simp [plan,currentWffTokenPlan]
    | expression node =>
      cases hs : currentWffReadHeap original state.2.2.2.1 node <;>
        simp [plan,currentWffTokenPlan,hs]
  refine ⟨available.1,available.2.1,available.2.2.1,?_,?_⟩
  · intro wire hw
    apply yielded wire
    exact Option.some.inj hw
  · intro wire hw
    rcases List.mem_append.mp hw with hn | hr
    · exact False.elim (noNew wire hn)
    · exact available.2.2.2.2 wire (by simp [tasks,hr])

-- EVERY successful selected index, not just the index0 existence theorem.
-- Invalid indices remain failures. The proof uses actual returned membership.
theorem current_wff_source_apply_gate_available {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (state : CurrentWffSourceState N Payload)
    (available : CurrentWffSourceAvailable original state)
    (hi : CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
      currentWffScalarLogicalRegisteredDeps state.2.2.2.2.1)
    (input : CurrentWffScalarLogicalEventInput Payload) (index : Nat)
    (covered : currentWffSourceInputNames input ⊆ state.2.2.2.2.1.1.2.2.2)
    (wire : String) (next : CurrentWffSourceState N Payload)
    (step : currentWffSourceApplyGate input index state = some (wire,next)) :
    CurrentWffSourceAvailable original next ∧
      CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
        currentWffScalarLogicalRegisteredDeps next.2.2.2.2.1 ∧
      wire ∈ next.2.2.2.2.1.1.2.2.2 ∧ state.2.2.2.2.1.1.2.2.2 ⊆ next.2.2.2.2.1.1.2.2.2 ∧
      next.1 = state.1 ∧ next.2.1 = state.2.1 ∧ next.2.2.1 = state.2.2.1 ∧
      next.2.2.2.1 = state.2.2.2.1 := by
  let recipe := currentWffScalarLogicalRecipe Payload
  let event := currentWffScalarLogicalRegisteredEvent input
  let result := currentWffRegisteredCacheStep recipe event state.2.2.2.2.1
  change (result.1[index]?.map (fun w => (w,result.2)) >>= fun pair =>
    pure (pair.1,((state).1,(state).2.1,(state).2.2.1,(state).2.2.2.1,pair.2,state.2.2.2.2.2++[input]))) = some (wire,next) at step
  cases hg : result.1[index]? with
  | none => simp [hg] at step
  | some selected =>
    simp only [hg,Option.map_some,bind,Option.bind_some,pure] at step
    have step := Prod.mk.inj (Option.some.inj step)
    rcases step with ⟨hw,hn⟩
    subst next
    have ready := (current_wff_source_input_scope input).trans covered
    have registered := current_wff_registered_cache_step_invariant recipe
      currentWffScalarLogicalRegisteredDeps (current_wff_scalar_logical_registered_deps_scope Payload)
      event state.2.2.2.2.1 hi (current_wff_scalar_logical_registered_event_faithful input) ready
    have block := current_wff_block_cache_step_invariant recipe
      (currentWffRegisteredCacheGuard state.2.2.2.2.1 event) event.1 state.2.2.2.2.1.1 hi.1 ready
    have projection := current_wff_registered_cache_step_projection recipe event state.2.2.2.2.1
    have frame : state.2.2.2.2.1.1.2.2.2 ⊆ result.2.1.2.2.2 := by
      rw [projection.2]
      exact block.2.2.2
    have hreg := registered.2.1 wire (by rw [← hw]; exact List.mem_of_getElem? hg)
    exact ⟨current_wff_source_available_grow original state available result.2 _ frame,
      registered.1,registered.1.2.2.1 wire hreg,frame,rfl,rfl,rfl,rfl⟩

theorem current_wff_source_available_clear {N : Nat} {Payload : Type}
    (original : Fin N → CurrentWffHeapShape N) (state : CurrentWffSourceState N Payload)
    (available : CurrentWffSourceAvailable original state) (owner : Fin N) (output : String)
    (covered : output ∈ state.2.2.2.2.1.1.2.2.2) :
    CurrentWffSourceAvailable original
      ((state).1,(state).2.1,(state).2.2.1,Function.update state.2.2.2.1 owner (some output),(state).2.2.2.2.1,(state).2.2.2.2.2) := by
  refine ⟨available.1,?_,available.2.2.1,available.2.2.2.1,available.2.2.2.2⟩
  intro node wire hw
  change Function.update state.2.2.2.1 owner (some output) node = some wire at hw
  by_cases he : node = owner
  · subst node
    have h : output = wire := by simpa using hw
    exact h ▸ covered
  · rw [Function.update_of_ne he] at hw
    exact available.2.1 node wire hw

theorem current_wff_source_available_controls {N : Nat} {Payload : Type}
    (original : Fin N → CurrentWffHeapShape N) (state : CurrentWffSourceState N Payload)
    (available : CurrentWffSourceAvailable original state)
    (stack : List (CurrentWffToken N)) (held : Option (CurrentWffToken N))
    (stackNames : ∀ wire, .variable wire ∈ stack → wire ∈ state.2.2.2.2.1.1.2.2.2)
    (heldNames : ∀ wire, held = some (.variable wire) → wire ∈ state.2.2.2.2.1.1.2.2.2) :
    CurrentWffSourceAvailable original ((state).1,held,stack,(state).2.2.2.1,(state).2.2.2.2.1,(state).2.2.2.2.2) :=
  ⟨available.1,available.2.1,stackNames,heldNames,available.2.2.2.2⟩

theorem current_wff_stack_pop_rest_name_origin {N : Nat} (arity : Nat)
    (stack : List (CurrentWffToken N)) (wires : List String) (rest : List (CurrentWffToken N))
    (pop : currentWffStackPop arity stack = some (wires,rest)) :
    ∀ wire, .variable wire ∈ rest → .variable wire ∈ stack := by
  induction arity generalizing stack wires rest with
  | zero =>
    simp only [currentWffStackPop,Option.some.injEq,Prod.mk.injEq] at pop
    obtain ⟨rfl,rfl⟩ := pop
    exact fun _ h => h
  | succ n ih =>
    cases stack with
    | nil => simp [currentWffStackPop] at pop
    | cons token stack =>
      cases token <;> try (solve | simp [currentWffStackPop] at pop)
      rename_i head
      cases hp : currentWffStackPop n stack with
      | none => simp [currentWffStackPop,hp] at pop
      | some pair =>
        rcases pair with ⟨tail,remaining⟩
        simp only [currentWffStackPop,hp,bind,Option.bind_some,pure,Option.some.injEq,Prod.mk.injEq] at pop
        obtain ⟨rfl,rfl⟩ := pop
        exact fun wire hm => List.mem_cons_of_mem _ (ih _ _ _ hp wire hm)

-- The exact post-cache edits used by constant/unary/binary/marker branches.
-- The scopes below concern membership in the OLD stack or this actual output;
-- they do not assume a successful or semantically correct whole event stream.
theorem current_wff_source_gate_install_available {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (state : CurrentWffSourceState N Payload)
    (available : CurrentWffSourceAvailable original state)
    (hi : CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
      currentWffScalarLogicalRegisteredDeps state.2.2.2.2.1)
    (input : CurrentWffScalarLogicalEventInput Payload) (index : Nat)
    (covered : currentWffSourceInputNames input ⊆ state.2.2.2.2.1.1.2.2.2)
    (wire : String) (gateState : CurrentWffSourceState N Payload)
    (step : currentWffSourceApplyGate input index state = some (wire,gateState))
    (owner : Option (Fin N)) (stack : List (CurrentWffToken N)) (held : Option (CurrentWffToken N))
    (stackScope : ∀ w, .variable w ∈ stack → .variable w ∈ state.2.2.1 ∨ w = wire)
    (heldScope : ∀ w, held = some (.variable w) → state.2.1 = some (.variable w) ∨ w = wire) :
    let next : CurrentWffSourceState N Payload :=
      ((gateState).1,held,stack,(owner.elim state.2.2.2.1 (fun node => Function.update state.2.2.2.1 node (some wire))),(gateState).2.2.2.2.1,(gateState).2.2.2.2.2)
    CurrentWffSourceAvailable original next ∧
      CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
        currentWffScalarLogicalRegisteredDeps next.2.2.2.2.1 ∧
      state.2.2.2.2.1.1.2.2.2 ⊆ next.2.2.2.2.1.1.2.2.2 := by
  obtain ⟨ba,bi,bwire,frame,bt,bh,bs,bc⟩ :=
    current_wff_source_apply_gate_available original state available hi input index covered wire gateState step
  have heap : CurrentWffSourceAvailable original
      ((gateState).1,(gateState).2.1,(gateState).2.2.1,(owner.elim state.2.2.2.1 (fun node => Function.update state.2.2.2.1 node (some wire))),(gateState).2.2.2.2.1,(gateState).2.2.2.2.2) := by
    cases owner with
    | none => simpa only [CurrentWffSourceAvailable,Option.elim,← bc] using ba
    | some node => simpa only [CurrentWffSourceAvailable,Option.elim,← bc] using current_wff_source_available_clear original gateState ba node wire bwire
  refine ⟨current_wff_source_available_controls original _ heap stack held ?_ ?_,bi,frame⟩
  · intro w hw
    rcases stackScope w hw with old | he
    · exact frame (available.2.2.1 w old)
    · exact he ▸ bwire
  · intro w hw
    rcases heldScope w hw with old | he
    · exact frame (available.2.2.2.1 w old)
    · exact he ▸ bwire

theorem current_wff_source_microstep_available {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (state next : CurrentWffSourceState N Payload)
    (available : CurrentWffSourceAvailable original state)
    (hi : CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
      currentWffScalarLogicalRegisteredDeps state.2.2.2.2.1)
    (step : currentWffSourceMicroStep original payloads state = some next) :
    CurrentWffSourceAvailable original next ∧
      CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
        currentWffScalarLogicalRegisteredDeps next.2.2.2.2.1 ∧
      state.2.2.2.2.1.1.2.2.2 ⊆ next.2.2.2.2.1.1.2.2.2 := by
  have push : ∀ token, state.2.1 = some token →
      CurrentWffSourceAvailable original ((state).1,none,token::state.2.2.1,(state).2.2.2.1,(state).2.2.2.2.1,(state).2.2.2.2.2) := by
    intro token hh
    apply current_wff_source_available_controls original state available
    · intro wire hm
      rcases List.mem_cons.mp hm with he | hm
      · exact available.2.2.2.1 wire (by simpa only [← he] using hh)
      · exact available.2.2.1 wire hm
    · simp
  cases hh : state.2.1 with
  | none =>
    cases ht : state.1 with
    | nil => simp [currentWffSourceMicroStep,hh,ht] at step
    | cons task rest =>
      simp only [currentWffSourceMicroStep,hh,ht] at step
      have step := Option.some.inj step
      subst next
      exact ⟨current_wff_source_fetch_available original state available task rest ht,hi,Finset.Subset.refl _⟩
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
        have covered : currentWffSourceInputNames (Payload:=Payload) (.inl (.constant value)) ⊆
            state.2.2.2.2.1.1.2.2.2 := by simp [currentWffSourceInputNames,currentWffScalarInputs]
        obtain ⟨ba,bi,bw,frame,_,_,_,_⟩ := current_wff_source_apply_gate_available
          original state available hi _ 0 covered wire gateState hg
        refine ⟨current_wff_source_available_controls original gateState ba gateState.2.2.1
          (some (.variable wire)) ba.2.2.1 ?_,bi,frame⟩
        intro w he
        have eq : wire = w := by simpa using he
        exact eq ▸ bw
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
          have covered : currentWffSourceInputNames (Payload:=Payload) (.inl (.negative input)) ⊆
              state.2.2.2.2.1.1.2.2.2 := by
            simpa [currentWffSourceInputNames,currentWffScalarInputs] using available.2.2.2.1 input hh
          apply current_wff_source_gate_install_available original state available hi _ 0 covered wire gateState hg
            (some owner) (.variable wire::rest) none
          · intro w hm
            rcases List.mem_cons.mp hm with he | hm
            · right; exact CurrentWffToken.variable.inj he
            · left; simp [hs,hm]
          · simp
      · have step := Option.some.inj step
        subst next
        exact ⟨push _ hh,hi,Finset.Subset.refl _⟩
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
          have covered : currentWffSourceInputNames (Payload:=Payload) (.inl (.binary code left right)) ⊆
              state.2.2.2.2.1.1.2.2.2 := by
            intro w hw
            simp only [currentWffSourceInputNames,currentWffScalarInputs,Finset.mem_insert,Finset.mem_singleton] at hw
            apply available.2.2.1 w
            rcases hw with rfl | rfl <;> simp [hs]
          apply current_wff_source_gate_install_available original state available hi _ 0 covered wire gateState hg
            (some owner) rest (some (.variable wire))
          · intro w hm; left; simp [hs,hm]
          · intro w he; right; simpa using he.symm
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
              have covered : currentWffSourceInputNames (.inr (kind,payloads payload,inputs)) ⊆
                  state.2.2.2.2.1.1.2.2.2 := by
                intro w hw
                exact available.2.2.1 w
                  (current_wff_stack_pop_name_origin _ _ _ _ hp w (List.mem_toFinset.mp hw))
              apply current_wff_source_gate_install_available original state available hi _ index covered wire gateState hg
                (some owner) rest (some (.variable wire))
              · intro w hm; left
                apply current_wff_stack_pop_rest_name_origin _ _ _ _ hp w
                exact List.mem_cons_of_mem _ hm
              · intro w he; right; simpa using he.symm
          · simp at step
    | negative owner =>
      simp only [currentWffSourceMicroStep,hh] at step
      have step := Option.some.inj step
      subst next
      exact ⟨push _ hh,hi,Finset.Subset.refl _⟩
    | leftParen =>
      simp only [currentWffSourceMicroStep,hh] at step
      have step := Option.some.inj step
      subst next
      exact ⟨push _ hh,hi,Finset.Subset.refl _⟩
    | binary code =>
      simp only [currentWffSourceMicroStep,hh] at step
      have step := Option.some.inj step
      subst next
      exact ⟨push _ hh,hi,Finset.Subset.refl _⟩

-- Finite execution of the actual partial transition FUNCTION. No constructor
-- takes Ready, an operand oracle, or a semantic/correctness provider.
inductive CurrentWffSourceRun {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload) :
    Nat → CurrentWffSourceState N Payload → CurrentWffSourceState N Payload → Prop where
  | zero : ∀ (state : CurrentWffSourceState N Payload), CurrentWffSourceRun original payloads 0 state state
  | step : ∀ (n : Nat) (before middle after : CurrentWffSourceState N Payload)
      (_one : currentWffSourceMicroStep original payloads before = some middle)
      (_tail : CurrentWffSourceRun original payloads n middle after),
      CurrentWffSourceRun original payloads (n+1) before after

theorem current_wff_source_run_available {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (n : Nat) (before after : CurrentWffSourceState N Payload)
    (run : CurrentWffSourceRun original payloads n before after)
    (available : CurrentWffSourceAvailable original before)
    (hi : CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
      currentWffScalarLogicalRegisteredDeps before.2.2.2.2.1) :
    CurrentWffSourceAvailable original after ∧
      CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
        currentWffScalarLogicalRegisteredDeps after.2.2.2.2.1 ∧
      before.2.2.2.2.1.1.2.2.2 ⊆ after.2.2.2.2.1.1.2.2.2 := by
  induction run with
  | zero => exact ⟨available,hi,Finset.Subset.refl _⟩
  | step n before middle after one tail ih =>
    obtain ⟨ma,mi,mf⟩ := current_wff_source_microstep_available original payloads before middle available hi one
    obtain ⟨aa,ai,af⟩ := ih ma mi
    exact ⟨aa,ai,mf.trans af⟩

-- The only availability premise at the real entry is reservation of original
-- variables. Current heap/token/stack/cache-derived names require no oracle.
theorem current_wff_source_initial_run_available {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (node : Fin N) (reserved : Finset String)
    (covered : ∀ id wire, original id = .variable wire → wire ∈ reserved)
    (n : Nat) (after : CurrentWffSourceState N Payload)
    (run : CurrentWffSourceRun original payloads n (currentWffSourceInitial Payload node reserved) after) :
    CurrentWffSourceAvailable original after ∧
      CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
        currentWffScalarLogicalRegisteredDeps after.2.2.2.2.1 ∧
      reserved ⊆ after.2.2.2.2.1.1.2.2.2 := by
  exact current_wff_source_run_available original payloads n _ after run
    (current_wff_source_initial_available original node reserved covered)
    (current_wff_registered_cache_initial _ _ reserved)

end CryptoQUBO
