module
public import CryptoQUBO.CurrentWffSourceProgramProjection
public import CryptoQUBO.CurrentWffTruthTableSourceInterpreter
public import CryptoQUBO.CurrentWffPythonTupleCodec
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- One key space, used-name supply, ordered log, reverse cache and registration
-- map for arbitrary interleaving of scalar, logical and fallback marker gates.
def CurrentWffMixedKey := Sum (Sum CurrentWffScalarKey (CurrentWffLogicalKey Nat)) CurrentWffTruthTableKey
attribute [reducible] CurrentWffMixedKey

def currentWffMixedKeyDecidableEq : DecidableEq CurrentWffMixedKey :=
  inferInstanceAs (DecidableEq (Sum (Sum CurrentWffScalarKey (CurrentWffLogicalKey Nat)) CurrentWffTruthTableKey))
attribute [instance_reducible] currentWffMixedKeyDecidableEq

def CurrentWffMixedInput := Sum (CurrentWffScalarLogicalEventInput Nat) CurrentWffTruthTableKey
attribute [reducible] CurrentWffMixedInput

def currentWffMixedRecipe : CurrentWffCacheRecipe CurrentWffMixedKey :=
  ((fun key => match key with
    | .inl old => (currentWffScalarLogicalRecipe Nat).1 old
    | .inr table => currentWffTruthTableRecipe.1 table),
   (fun key => match key with
    | .inl old => (currentWffScalarLogicalRecipe Nat).2.1 old
    | .inr table => currentWffTruthTableRecipe.2.1 table),
   (fun assignment key => match key with
    | .inl old => (currentWffScalarLogicalRecipe Nat).2.2 assignment old
    | .inr table => currentWffTruthTableRecipe.2.2 assignment table))

def currentWffMixedDeps : CurrentWffMixedKey → Finset String
  | .inl old => currentWffScalarLogicalRegisteredDeps old
  | .inr table => table.2.2.toFinset

def currentWffMixedEvent : CurrentWffMixedInput → CurrentWffRegisteredCacheEvent CurrentWffMixedKey
  | .inl old => let event := currentWffScalarLogicalRegisteredEvent old; (.inl event.1,event.2)
  | .inr table => (.inr table,table.2.2)

def currentWffMixedSourceInputNames : CurrentWffMixedInput → Finset String
  | .inl old => currentWffSourceInputNames old
  | .inr table => table.2.2.toFinset

-- The source's specialized18/23 branches are explicit None until their actual
-- payload/provider branches are composed. Logical payload stays in its key;
-- fallback decodes the COMPLETE integer tuple, never an invented default.
def currentWffMixedMarkerInput (code payload : Nat) : Option (List String → CurrentWffMixedInput) :=
  match currentWffSourceLogicalKind code with
  | some kind => some (fun inputs => .inl (.inr (kind,payload,inputs)))
  | none => if CurrentWffTruthTableFallbackTag code then
      (Encodable.decode (α := List Int) payload).map (fun masks inputs => .inr (code,masks,inputs))
    else none

theorem current_wff_mixed_recipe_local : CurrentWffCacheRecipeLocal currentWffMixedRecipe := by
  constructor
  · intro assignment key
    cases key with
    | inl old => exact (current_wff_scalar_logical_recipe_local Nat).1 assignment old
    | inr table => exact current_wff_truth_table_recipe_local.1 assignment table
  · intro key assignment extended frame
    cases key with
    | inl old => exact (current_wff_scalar_logical_recipe_local Nat).2 old assignment extended frame
    | inr table => exact current_wff_truth_table_recipe_local.2 table assignment extended frame

theorem current_wff_mixed_deps_scope (key : CurrentWffMixedKey) :
    currentWffMixedDeps key ⊆ currentWffMixedRecipe.1 key := by
  cases key with
  | inl old => exact current_wff_scalar_logical_registered_deps_scope Nat old
  | inr table => exact Finset.Subset.refl _

theorem current_wff_mixed_event_faithful (input : CurrentWffMixedInput) :
    (currentWffMixedEvent input).2.toFinset = currentWffMixedDeps (currentWffMixedEvent input).1 := by
  cases input with
  | inl old => exact current_wff_scalar_logical_registered_event_faithful old
  | inr table => rfl

theorem current_wff_mixed_source_input_scope (input : CurrentWffMixedInput) :
    currentWffMixedRecipe.1 (currentWffMixedEvent input).1 ⊆ currentWffMixedSourceInputNames input := by
  cases input with
  | inl old => exact current_wff_source_input_scope old
  | inr table => exact Finset.Subset.refl _

theorem current_wff_mixed_marker_input_names (code payload : Nat)
    (makeInput : List String → CurrentWffMixedInput)
    (decoded : currentWffMixedMarkerInput code payload = some makeInput) (inputs : List String) :
    currentWffMixedSourceInputNames (makeInput inputs) = inputs.toFinset := by
  cases kind : currentWffSourceLogicalKind code with
  | some value =>
    simp only [currentWffMixedMarkerInput,kind,Option.some.injEq] at decoded
    subst makeInput
    rfl
  | none =>
    simp only [currentWffMixedMarkerInput,kind] at decoded
    split at decoded
    · obtain ⟨values,_,equal⟩ := Option.map_eq_some_iff.mp decoded
      subst makeInput
      rfl
    · simp at decoded

def CurrentWffMixedSourceState (N : Nat) :=
  List (CurrentWffTokenTask N) × Option (CurrentWffToken N) × List (CurrentWffToken N) ×
  (Fin N → Option String) × CurrentWffRegisteredCacheState CurrentWffMixedKey × List CurrentWffMixedInput

def currentWffMixedSourceInitial {N : Nat} (node : Fin N) (reserved : Finset String) : CurrentWffMixedSourceState N :=
  ⟨[.expression node],none,[],fun _ => none,currentWffRegisteredCacheInitial reserved,[]⟩

def currentWffMixedSourceGate (input : CurrentWffMixedInput) (index : Nat)
    (state : CurrentWffRegisteredCacheState CurrentWffMixedKey) :
    Option (String × CurrentWffRegisteredCacheState CurrentWffMixedKey) :=
  let result := currentWffRegisteredCacheStep currentWffMixedRecipe (currentWffMixedEvent input) state
  result.1[index]?.map (fun wire => (wire,result.2))

def currentWffMixedSourceApplyGate {N : Nat} (input : CurrentWffMixedInput) (index : Nat)
    (state : CurrentWffMixedSourceState N) : Option (String × CurrentWffMixedSourceState N) := do
  let result ← currentWffMixedSourceGate input index state.2.2.2.2.1
  pure (result.1,((state).1,(state).2.1,(state).2.2.1,(state).2.2.2.1,result.2,state.2.2.2.2.2++[input]))

def currentWffMixedSourceMicroStep {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (state : CurrentWffMixedSourceState N) : Option (CurrentWffMixedSourceState N) :=
  match state.2.1 with
  | none => match state.1 with
    | [] => none
    | task::rest =>
      let plan := currentWffTokenPlan (currentWffReadHeap original state.2.2.2.1) task
      some (plan.2++rest,some plan.1,(state).2.2.1,(state).2.2.2.1,(state).2.2.2.2.1,(state).2.2.2.2.2)
  | some (.constant value) => do
      let result ← currentWffMixedSourceApplyGate (.inl (.inl (.constant value))) 0 state
      pure ((result.2).1,some (.variable result.1),(result.2).2.2.1,(result.2).2.2.2.1,(result.2).2.2.2.2.1,(result.2).2.2.2.2.2)
  | some (.variable wire) => match state.2.2.1 with
    | .negative owner::rest => do
      let result ← currentWffMixedSourceApplyGate (.inl (.inl (.negative wire))) 0 state
      pure ((result.2).1,none,.variable result.1::rest,Function.update state.2.2.2.1 owner (some result.1),(result.2).2.2.2.2.1,(result.2).2.2.2.2.2)
    | _ => some ((state).1,none,.variable wire::state.2.2.1,(state).2.2.2.1,(state).2.2.2.2.1,(state).2.2.2.2.2)
  | some (.rightParen owner) => match state.2.2.1 with
    | .variable right::.binary code::.variable left::.leftParen::rest => do
      let result ← currentWffMixedSourceApplyGate (.inl (.inl (.binary code left right))) 0 state
      pure ((result.2).1,some (.variable result.1),rest,Function.update state.2.2.2.1 owner (some result.1),(result.2).2.2.2.2.1,(result.2).2.2.2.2.2)
    | _ => none
  | some (.marker owner) => do
      match currentWffReadHeap original state.2.2.2.1 owner with
      | .marker code index payload children =>
        let makeInput ← currentWffMixedMarkerInput code payload
        let inputs ← currentWffStackPop children.length state.2.2.1
        match inputs.2 with
        | .leftParen::rest =>
          let result ← currentWffMixedSourceApplyGate (makeInput inputs.1) index state
          pure ((result.2).1,some (.variable result.1),rest,Function.update state.2.2.2.1 owner (some result.1),(result.2).2.2.2.2.1,(result.2).2.2.2.2.2)
        | _ => none
      | _ => none
  | some token => some ((state).1,none,token::state.2.2.1,(state).2.2.2.1,(state).2.2.2.2.1,(state).2.2.2.2.2)

def CurrentWffMixedSourceAvailable {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) (state : CurrentWffMixedSourceState N) : Prop :=
  (∀ node wire, original node = .variable wire → wire ∈ state.2.2.2.2.1.1.2.2.2) ∧
  (∀ node wire, state.2.2.2.1 node = some wire → wire ∈ state.2.2.2.2.1.1.2.2.2) ∧
  (∀ wire, .variable wire ∈ state.2.2.1 → wire ∈ state.2.2.2.2.1.1.2.2.2) ∧
  (∀ wire, state.2.1 = some (.variable wire) → wire ∈ state.2.2.2.2.1.1.2.2.2) ∧
  (∀ wire, .emit (.variable wire) ∈ state.1 → wire ∈ state.2.2.2.2.1.1.2.2.2)

theorem current_wff_mixed_source_initial_available {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) (node : Fin N) (reserved : Finset String)
    (covered : ∀ n wire, original n = .variable wire → wire ∈ reserved) :
    CurrentWffMixedSourceAvailable original (currentWffMixedSourceInitial node reserved) := by
  refine ⟨?_,?_,?_,?_,?_⟩
  · exact covered
  · simp [currentWffMixedSourceInitial]
  · simp [currentWffMixedSourceInitial]
  · simp [currentWffMixedSourceInitial]
  · simp [currentWffMixedSourceInitial]

theorem current_wff_mixed_source_available_grow {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) (state : CurrentWffMixedSourceState N)
    (available : CurrentWffMixedSourceAvailable original state)
    (program : CurrentWffRegisteredCacheState CurrentWffMixedKey)
    (events : List (CurrentWffMixedInput))
    (frame : state.2.2.2.2.1.1.2.2.2 ⊆ program.1.2.2.2) :
    CurrentWffMixedSourceAvailable original ((state).1,(state).2.1,(state).2.2.1,(state).2.2.2.1,program,events) := by
  exact ⟨fun n w h => frame (available.1 n w h),
    fun n w h => frame (available.2.1 n w h),
    fun w h => frame (available.2.2.1 w h),
    fun w h => frame (available.2.2.2.1 w h),
    fun w h => frame (available.2.2.2.2 w h)⟩

theorem current_wff_mixed_source_read_variable_available {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) (state : CurrentWffMixedSourceState N)
    (available : CurrentWffMixedSourceAvailable original state) (node : Fin N) (wire : String)
    (read : currentWffReadHeap original state.2.2.2.1 node = .variable wire) :
    wire ∈ state.2.2.2.2.1.1.2.2.2 := by
  cases hc : state.2.2.2.1 node with
  | none => exact available.1 node wire (by simpa [currentWffReadHeap,hc] using read)
  | some name =>
    have he : name = wire := by simpa [currentWffReadHeap,hc] using read
    subst name
    exact available.2.1 node wire hc

theorem current_wff_mixed_source_fetch_available {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) (state : CurrentWffMixedSourceState N)
    (available : CurrentWffMixedSourceAvailable original state) (task : CurrentWffTokenTask N)
    (rest : List (CurrentWffTokenTask N)) (tasks : state.1 = task::rest) :
    let plan := currentWffTokenPlan (currentWffReadHeap original state.2.2.2.1) task
    CurrentWffMixedSourceAvailable original (plan.2++rest,some plan.1,(state).2.2.1,(state).2.2.2.1,(state).2.2.2.2.1,(state).2.2.2.2.2) := by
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
      exact current_wff_mixed_source_read_variable_available original state available node wire (by simpa [hw] using hs)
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
theorem current_wff_mixed_source_apply_gate_available {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) (state : CurrentWffMixedSourceState N)
    (available : CurrentWffMixedSourceAvailable original state)
    (hi : CurrentWffRegisteredCacheInvariant currentWffMixedRecipe
      currentWffMixedDeps state.2.2.2.2.1)
    (input : CurrentWffMixedInput) (index : Nat)
    (covered : currentWffMixedSourceInputNames input ⊆ state.2.2.2.2.1.1.2.2.2)
    (wire : String) (next : CurrentWffMixedSourceState N)
    (step : currentWffMixedSourceApplyGate input index state = some (wire,next)) :
    CurrentWffMixedSourceAvailable original next ∧
      CurrentWffRegisteredCacheInvariant currentWffMixedRecipe
        currentWffMixedDeps next.2.2.2.2.1 ∧
      wire ∈ next.2.2.2.2.1.1.2.2.2 ∧ state.2.2.2.2.1.1.2.2.2 ⊆ next.2.2.2.2.1.1.2.2.2 ∧
      next.1 = state.1 ∧ next.2.1 = state.2.1 ∧ next.2.2.1 = state.2.2.1 ∧
      next.2.2.2.1 = state.2.2.2.1 := by
  let recipe := currentWffMixedRecipe
  let event := currentWffMixedEvent input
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
    have ready := (current_wff_mixed_source_input_scope input).trans covered
    have registered := current_wff_registered_cache_step_invariant recipe
      currentWffMixedDeps current_wff_mixed_deps_scope
      event state.2.2.2.2.1 hi (current_wff_mixed_event_faithful input) ready
    have block := current_wff_block_cache_step_invariant recipe
      (currentWffRegisteredCacheGuard state.2.2.2.2.1 event) event.1 state.2.2.2.2.1.1 hi.1 ready
    have projection := current_wff_registered_cache_step_projection recipe event state.2.2.2.2.1
    have frame : state.2.2.2.2.1.1.2.2.2 ⊆ result.2.1.2.2.2 := by
      rw [projection.2]
      exact block.2.2.2
    have hreg := registered.2.1 wire (by rw [← hw]; exact List.mem_of_getElem? hg)
    exact ⟨current_wff_mixed_source_available_grow original state available result.2 _ frame,
      registered.1,registered.1.2.2.1 wire hreg,frame,rfl,rfl,rfl,rfl⟩

theorem current_wff_mixed_source_available_clear {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) (state : CurrentWffMixedSourceState N)
    (available : CurrentWffMixedSourceAvailable original state) (owner : Fin N) (output : String)
    (covered : output ∈ state.2.2.2.2.1.1.2.2.2) :
    CurrentWffMixedSourceAvailable original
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

theorem current_wff_mixed_source_available_controls {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) (state : CurrentWffMixedSourceState N)
    (available : CurrentWffMixedSourceAvailable original state)
    (stack : List (CurrentWffToken N)) (held : Option (CurrentWffToken N))
    (stackNames : ∀ wire, .variable wire ∈ stack → wire ∈ state.2.2.2.2.1.1.2.2.2)
    (heldNames : ∀ wire, held = some (.variable wire) → wire ∈ state.2.2.2.2.1.1.2.2.2) :
    CurrentWffMixedSourceAvailable original ((state).1,held,stack,(state).2.2.2.1,(state).2.2.2.2.1,(state).2.2.2.2.2) :=
  ⟨available.1,available.2.1,stackNames,heldNames,available.2.2.2.2⟩

-- The exact post-cache edits used by constant/unary/binary/marker branches.
-- The scopes below concern membership in the OLD stack or this actual output;
-- they do not assume a successful or semantically correct whole event stream.
theorem current_wff_mixed_source_gate_install_available {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) (state : CurrentWffMixedSourceState N)
    (available : CurrentWffMixedSourceAvailable original state)
    (hi : CurrentWffRegisteredCacheInvariant currentWffMixedRecipe
      currentWffMixedDeps state.2.2.2.2.1)
    (input : CurrentWffMixedInput) (index : Nat)
    (covered : currentWffMixedSourceInputNames input ⊆ state.2.2.2.2.1.1.2.2.2)
    (wire : String) (gateState : CurrentWffMixedSourceState N)
    (step : currentWffMixedSourceApplyGate input index state = some (wire,gateState))
    (owner : Option (Fin N)) (stack : List (CurrentWffToken N)) (held : Option (CurrentWffToken N))
    (stackScope : ∀ w, .variable w ∈ stack → .variable w ∈ state.2.2.1 ∨ w = wire)
    (heldScope : ∀ w, held = some (.variable w) → state.2.1 = some (.variable w) ∨ w = wire) :
    let next : CurrentWffMixedSourceState N :=
      ((gateState).1,held,stack,(owner.elim state.2.2.2.1 (fun node => Function.update state.2.2.2.1 node (some wire))),(gateState).2.2.2.2.1,(gateState).2.2.2.2.2)
    CurrentWffMixedSourceAvailable original next ∧
      CurrentWffRegisteredCacheInvariant currentWffMixedRecipe
        currentWffMixedDeps next.2.2.2.2.1 ∧
      state.2.2.2.2.1.1.2.2.2 ⊆ next.2.2.2.2.1.1.2.2.2 := by
  obtain ⟨ba,bi,bwire,frame,bt,bh,bs,bc⟩ :=
    current_wff_mixed_source_apply_gate_available original state available hi input index covered wire gateState step
  have heap : CurrentWffMixedSourceAvailable original
      ((gateState).1,(gateState).2.1,(gateState).2.2.1,(owner.elim state.2.2.2.1 (fun node => Function.update state.2.2.2.1 node (some wire))),(gateState).2.2.2.2.1,(gateState).2.2.2.2.2) := by
    cases owner with
    | none => simpa only [CurrentWffMixedSourceAvailable,Option.elim,← bc] using ba
    | some node => simpa only [CurrentWffMixedSourceAvailable,Option.elim,← bc] using current_wff_mixed_source_available_clear original gateState ba node wire bwire
  refine ⟨current_wff_mixed_source_available_controls original _ heap stack held ?_ ?_,bi,frame⟩
  · intro w hw
    rcases stackScope w hw with old | he
    · exact frame (available.2.2.1 w old)
    · exact he ▸ bwire
  · intro w hw
    rcases heldScope w hw with old | he
    · exact frame (available.2.2.2.1 w old)
    · exact he ▸ bwire

theorem current_wff_mixed_source_microstep_available {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (state next : CurrentWffMixedSourceState N)
    (available : CurrentWffMixedSourceAvailable original state)
    (hi : CurrentWffRegisteredCacheInvariant currentWffMixedRecipe
      currentWffMixedDeps state.2.2.2.2.1)
    (step : currentWffMixedSourceMicroStep original state = some next) :
    CurrentWffMixedSourceAvailable original next ∧
      CurrentWffRegisteredCacheInvariant currentWffMixedRecipe
        currentWffMixedDeps next.2.2.2.2.1 ∧
      state.2.2.2.2.1.1.2.2.2 ⊆ next.2.2.2.2.1.1.2.2.2 := by
  have push : ∀ token, state.2.1 = some token →
      CurrentWffMixedSourceAvailable original ((state).1,none,token::state.2.2.1,(state).2.2.2.1,(state).2.2.2.2.1,(state).2.2.2.2.2) := by
    intro token hh
    apply current_wff_mixed_source_available_controls original state available
    · intro wire hm
      rcases List.mem_cons.mp hm with he | hm
      · exact available.2.2.2.1 wire (by simpa only [← he] using hh)
      · exact available.2.2.1 wire hm
    · simp
  cases hh : state.2.1 with
  | none =>
    cases ht : state.1 with
    | nil => simp [currentWffMixedSourceMicroStep,hh,ht] at step
    | cons task rest =>
      simp only [currentWffMixedSourceMicroStep,hh,ht] at step
      have step := Option.some.inj step
      subst next
      exact ⟨current_wff_mixed_source_fetch_available original state available task rest ht,hi,Finset.Subset.refl _⟩
  | some token =>
    cases token with
    | constant value =>
      cases hg : currentWffMixedSourceApplyGate (.inl (.inl (.constant value))) 0 state with
      | none => simp [currentWffMixedSourceMicroStep,hh,hg] at step
      | some pair =>
        rcases pair with ⟨wire,gateState⟩
        simp only [currentWffMixedSourceMicroStep,hh,hg,bind,Option.bind_some,pure] at step
        have step := Option.some.inj step
        subst next
        have covered : currentWffMixedSourceInputNames (.inl (.inl (.constant value))) ⊆
            state.2.2.2.2.1.1.2.2.2 := by simp [currentWffMixedSourceInputNames,currentWffSourceInputNames,currentWffScalarInputs]
        obtain ⟨ba,bi,bw,frame,_,_,_,_⟩ := current_wff_mixed_source_apply_gate_available
          original state available hi _ 0 covered wire gateState hg
        refine ⟨current_wff_mixed_source_available_controls original gateState ba gateState.2.2.1
          (some (.variable wire)) ba.2.2.1 ?_,bi,frame⟩
        intro w he
        have eq : wire = w := by simpa using he
        exact eq ▸ bw
    | «variable» input =>
      simp only [currentWffMixedSourceMicroStep,hh] at step
      split at step
      · rename_i owner rest hs
        cases hg : currentWffMixedSourceApplyGate (.inl (.inl (.negative input))) 0 state with
        | none => simp [hg] at step
        | some pair =>
          rcases pair with ⟨wire,gateState⟩
          simp only [hg,bind,Option.bind_some,pure] at step
          have step := Option.some.inj step
          subst next
          have covered : currentWffMixedSourceInputNames (.inl (.inl (.negative input))) ⊆
              state.2.2.2.2.1.1.2.2.2 := by
            simpa [currentWffMixedSourceInputNames,currentWffSourceInputNames,currentWffScalarInputs] using available.2.2.2.1 input hh
          apply current_wff_mixed_source_gate_install_available original state available hi _ 0 covered wire gateState hg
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
      simp only [currentWffMixedSourceMicroStep,hh] at step
      split at step
      · rename_i right code left rest hs
        cases hg : currentWffMixedSourceApplyGate (.inl (.inl (.binary code left right))) 0 state with
        | none => simp [hg] at step
        | some pair =>
          rcases pair with ⟨wire,gateState⟩
          simp only [hg,bind,Option.bind_some,pure] at step
          have step := Option.some.inj step
          subst next
          have covered : currentWffMixedSourceInputNames (.inl (.inl (.binary code left right))) ⊆
              state.2.2.2.2.1.1.2.2.2 := by
            intro w hw
            simp only [currentWffMixedSourceInputNames,currentWffSourceInputNames,currentWffScalarInputs,Finset.mem_insert,Finset.mem_singleton] at hw
            apply available.2.2.1 w
            rcases hw with rfl | rfl <;> simp [hs]
          apply current_wff_mixed_source_gate_install_available original state available hi _ 0 covered wire gateState hg
            (some owner) rest (some (.variable wire))
          · intro w hm; left; simp [hs,hm]
          · intro w he; right; simpa using he.symm
      · simp at step
    | marker owner =>
      cases hl : currentWffReadHeap original state.2.2.2.1 owner <;>
        try (solve | simp [currentWffMixedSourceMicroStep,hh,hl] at step)
      rename_i code index payload children
      cases hk : currentWffMixedMarkerInput code payload with
      | none => simp [currentWffMixedSourceMicroStep,hh,hl,hk] at step
      | some makeInput =>
        cases hp : currentWffStackPop children.length state.2.2.1 with
        | none => simp [currentWffMixedSourceMicroStep,hh,hl,hk,hp] at step
        | some pair =>
          rcases pair with ⟨inputs,remaining⟩
          simp only [currentWffMixedSourceMicroStep,hh,hl,hk,hp,bind,Option.bind_some] at step
          split at step
          · rename_i _ rest
            cases hg : currentWffMixedSourceApplyGate (makeInput inputs) index state with
            | none => simp [hg] at step
            | some pair =>
              rcases pair with ⟨wire,gateState⟩
              simp only [hg,Option.bind_some,pure] at step
              have step := Option.some.inj step
              subst next
              have covered : currentWffMixedSourceInputNames (makeInput inputs) ⊆
                  state.2.2.2.2.1.1.2.2.2 := by
                intro w hw
                rw [current_wff_mixed_marker_input_names code payload makeInput hk inputs] at hw
                exact available.2.2.1 w
                  (current_wff_stack_pop_name_origin _ _ _ _ hp w (List.mem_toFinset.mp hw))
              apply current_wff_mixed_source_gate_install_available original state available hi _ index covered wire gateState hg
                (some owner) rest (some (.variable wire))
              · intro w hm; left
                apply current_wff_stack_pop_rest_name_origin _ _ _ _ hp w
                exact List.mem_cons_of_mem _ hm
              · intro w he; right; simpa using he.symm
          · simp at step
    | negative owner =>
      simp only [currentWffMixedSourceMicroStep,hh] at step
      have step := Option.some.inj step
      subst next
      exact ⟨push _ hh,hi,Finset.Subset.refl _⟩
    | leftParen =>
      simp only [currentWffMixedSourceMicroStep,hh] at step
      have step := Option.some.inj step
      subst next
      exact ⟨push _ hh,hi,Finset.Subset.refl _⟩
    | binary code =>
      simp only [currentWffMixedSourceMicroStep,hh] at step
      have step := Option.some.inj step
      subst next
      exact ⟨push _ hh,hi,Finset.Subset.refl _⟩

-- Finite execution of the actual partial transition FUNCTION. No constructor
-- takes Ready, an operand oracle, or a semantic/correctness provider.
inductive CurrentWffMixedSourceRun {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N)  :
    Nat → CurrentWffMixedSourceState N → CurrentWffMixedSourceState N → Prop where
  | zero : ∀ (state : CurrentWffMixedSourceState N), CurrentWffMixedSourceRun original 0 state state
  | step : ∀ (n : Nat) (before middle after : CurrentWffMixedSourceState N)
      (_one : currentWffMixedSourceMicroStep original before = some middle)
      (_tail : CurrentWffMixedSourceRun original n middle after),
      CurrentWffMixedSourceRun original (n+1) before after

theorem current_wff_mixed_source_run_available {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (n : Nat) (before after : CurrentWffMixedSourceState N)
    (run : CurrentWffMixedSourceRun original n before after)
    (available : CurrentWffMixedSourceAvailable original before)
    (hi : CurrentWffRegisteredCacheInvariant currentWffMixedRecipe
      currentWffMixedDeps before.2.2.2.2.1) :
    CurrentWffMixedSourceAvailable original after ∧
      CurrentWffRegisteredCacheInvariant currentWffMixedRecipe
        currentWffMixedDeps after.2.2.2.2.1 ∧
      before.2.2.2.2.1.1.2.2.2 ⊆ after.2.2.2.2.1.1.2.2.2 := by
  induction run with
  | zero => exact ⟨available,hi,Finset.Subset.refl _⟩
  | step n before middle after one tail ih =>
    obtain ⟨ma,mi,mf⟩ := current_wff_mixed_source_microstep_available original before middle available hi one
    obtain ⟨aa,ai,af⟩ := ih ma mi
    exact ⟨aa,ai,mf.trans af⟩

-- The only availability premise at the real entry is reservation of original
-- variables. Current heap/token/stack/cache-derived names require no oracle.
theorem current_wff_mixed_source_initial_run_available {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (node : Fin N) (reserved : Finset String)
    (covered : ∀ id wire, original id = .variable wire → wire ∈ reserved)
    (n : Nat) (after : CurrentWffMixedSourceState N)
    (run : CurrentWffMixedSourceRun original n (currentWffMixedSourceInitial node reserved) after) :
    CurrentWffMixedSourceAvailable original after ∧
      CurrentWffRegisteredCacheInvariant currentWffMixedRecipe
        currentWffMixedDeps after.2.2.2.2.1 ∧
      reserved ⊆ after.2.2.2.2.1.1.2.2.2 := by
  exact current_wff_mixed_source_run_available original n _ after run
    (current_wff_mixed_source_initial_available original node reserved covered)
    (current_wff_registered_cache_initial _ _ reserved)

theorem current_wff_mixed_source_apply_gate_projection {N : Nat} 
    (state : CurrentWffMixedSourceState N) (input : CurrentWffMixedInput)
    (index : Nat) (wire : String) (next : CurrentWffMixedSourceState N)
    (step : currentWffMixedSourceApplyGate input index state = some (wire,next)) :
    next.2.2.2.2.1 = (currentWffRegisteredCacheStep currentWffMixedRecipe
      (currentWffMixedEvent input) state.2.2.2.2.1).2 ∧
      next.2.2.2.2.2 = state.2.2.2.2.2++[input] := by
  cases hg : currentWffMixedSourceGate input index state.2.2.2.2.1 with
  | none => simp [currentWffMixedSourceApplyGate,hg] at step
  | some pair =>
    rcases pair with ⟨selected,program⟩
    simp only [currentWffMixedSourceApplyGate,hg,bind,Option.bind_some,pure,Option.some.injEq] at step
    obtain ⟨rfl,rfl⟩ := step
    unfold currentWffMixedSourceGate at hg
    cases hw : (currentWffRegisteredCacheStep currentWffMixedRecipe
        (currentWffMixedEvent input) state.2.2.2.2.1).1[index]? with
    | none => simp [hw] at hg
    | some found =>
      simp only [hw,Option.map_some,Option.some.injEq,Prod.mk.injEq] at hg
      exact ⟨hg.2.symm,rfl⟩

def CurrentWffMixedSourceProgramDelta {N : Nat} 
    (before after : CurrentWffMixedSourceState N) : Prop :=
  (after.2.2.2.2.2 = before.2.2.2.2.2 ∧ after.2.2.2.2.1 = before.2.2.2.2.1) ∨
    ∃ input : CurrentWffMixedInput,
      after.2.2.2.2.2 = before.2.2.2.2.2++[input] ∧
      after.2.2.2.2.1 = (currentWffRegisteredCacheStep currentWffMixedRecipe
        (currentWffMixedEvent input) before.2.2.2.2.1).2 ∧
      currentWffMixedRecipe.1 (currentWffMixedEvent input).1 ⊆
        before.2.2.2.2.1.1.2.2.2

-- Actual event extraction and its Ready proof. Availability, proved reachable
-- separately, is the ONLY operational hypothesis; no supplied event/provider.
theorem current_wff_mixed_source_microstep_program_delta {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (state next : CurrentWffMixedSourceState N)
    (available : CurrentWffMixedSourceAvailable original state)
    (step : currentWffMixedSourceMicroStep original state = some next) :
    CurrentWffMixedSourceProgramDelta state next := by
  cases hh : state.2.1 with
  | none =>
    cases ht : state.1 with
    | nil => simp [currentWffMixedSourceMicroStep,hh,ht] at step
    | cons task rest =>
      simp only [currentWffMixedSourceMicroStep,hh,ht] at step
      have step := Option.some.inj step
      subst next
      exact .inl ⟨rfl,rfl⟩
  | some token =>
    cases token with
    | constant value =>
      cases hg : currentWffMixedSourceApplyGate (.inl (.inl (.constant value))) 0 state with
      | none => simp [currentWffMixedSourceMicroStep,hh,hg] at step
      | some pair =>
        rcases pair with ⟨wire,gateState⟩
        simp only [currentWffMixedSourceMicroStep,hh,hg,bind,Option.bind_some,pure] at step
        have step := Option.some.inj step
        subst next
        obtain ⟨hp,he⟩ := current_wff_mixed_source_apply_gate_projection state _ 0 wire gateState hg
        refine .inr ⟨.inl (.inl (.constant value)),he,hp,?_⟩
        simp [currentWffMixedRecipe,currentWffScalarLogicalRecipe,currentWffMixedEvent,currentWffScalarLogicalRegisteredEvent,
          currentWffScalarRegisteredEvent,currentWffScalarInputs]
    | «variable» input =>
      simp only [currentWffMixedSourceMicroStep,hh] at step
      split at step
      · rename_i owner rest hs
        cases hg : currentWffMixedSourceApplyGate (.inl (.inl (.negative input))) 0 state with
        | none => simp [hg] at step
        | some pair =>
          rcases pair with ⟨wire,gateState⟩
          simp only [hg,bind,Option.bind_some,pure] at step
          have step := Option.some.inj step
          subst next
          obtain ⟨hp,he⟩ := current_wff_mixed_source_apply_gate_projection state _ 0 wire gateState hg
          refine .inr ⟨.inl (.inl (.negative input)),he,hp,?_⟩
          simpa [currentWffMixedRecipe,currentWffScalarLogicalRecipe,currentWffMixedEvent,currentWffScalarLogicalRegisteredEvent,
            currentWffScalarRegisteredEvent,currentWffScalarInputs] using available.2.2.2.1 input hh
      · have step := Option.some.inj step
        subst next
        exact .inl ⟨rfl,rfl⟩
    | rightParen owner =>
      simp only [currentWffMixedSourceMicroStep,hh] at step
      split at step
      · rename_i right code left rest hs
        cases hg : currentWffMixedSourceApplyGate (.inl (.inl (.binary code left right))) 0 state with
        | none => simp [hg] at step
        | some pair =>
          rcases pair with ⟨wire,gateState⟩
          simp only [hg,bind,Option.bind_some,pure] at step
          have step := Option.some.inj step
          subst next
          obtain ⟨hp,he⟩ := current_wff_mixed_source_apply_gate_projection state _ 0 wire gateState hg
          refine .inr ⟨.inl (.inl (.binary code left right)),he,hp,?_⟩
          apply (current_wff_mixed_source_input_scope (.inl (.inl (.binary code left right)))).trans
          intro w hw
          simp only [currentWffMixedSourceInputNames,currentWffSourceInputNames,currentWffScalarInputs,Finset.mem_insert,Finset.mem_singleton] at hw
          apply available.2.2.1 w
          rcases hw with rfl | rfl <;> simp [hs]
      · simp at step
    | marker owner =>
      cases hl : currentWffReadHeap original state.2.2.2.1 owner <;>
        try (solve | simp [currentWffMixedSourceMicroStep,hh,hl] at step)
      rename_i code index payload children
      cases hk : currentWffMixedMarkerInput code payload with
      | none => simp [currentWffMixedSourceMicroStep,hh,hl,hk] at step
      | some makeInput =>
        cases hp : currentWffStackPop children.length state.2.2.1 with
        | none => simp [currentWffMixedSourceMicroStep,hh,hl,hk,hp] at step
        | some pair =>
          rcases pair with ⟨inputs,remaining⟩
          simp only [currentWffMixedSourceMicroStep,hh,hl,hk,hp,bind,Option.bind_some] at step
          split at step
          · rename_i _ rest
            cases hg : currentWffMixedSourceApplyGate (makeInput inputs) index state with
            | none => simp [hg] at step
            | some pair =>
              rcases pair with ⟨wire,gateState⟩
              simp only [hg,Option.bind_some,pure] at step
              have step := Option.some.inj step
              subst next
              obtain ⟨hprogram,he⟩ := current_wff_mixed_source_apply_gate_projection state _ index wire gateState hg
              refine .inr ⟨makeInput inputs,he,hprogram,?_⟩
              apply (current_wff_mixed_source_input_scope (makeInput inputs)).trans
              intro w hw
              rw [current_wff_mixed_marker_input_names code payload makeInput hk inputs] at hw
              exact available.2.2.1 w
                (current_wff_stack_pop_name_origin _ _ _ _ hp w (List.mem_toFinset.mp hw))
          · simp at step
    | negative owner =>
      simp only [currentWffMixedSourceMicroStep,hh] at step
      have step := Option.some.inj step
      subst next
      exact .inl ⟨rfl,rfl⟩
    | leftParen =>
      simp only [currentWffMixedSourceMicroStep,hh] at step
      have step := Option.some.inj step
      subst next
      exact .inl ⟨rfl,rfl⟩
    | binary code =>
      simp only [currentWffMixedSourceMicroStep,hh] at step
      have step := Option.some.inj step
      subst next
      exact .inl ⟨rfl,rfl⟩

def CurrentWffMixedSourceProgramHistory {N : Nat} 
    (reserved : Finset String) (state : CurrentWffMixedSourceState N) : Prop :=
  state.2.2.2.2.1 = (currentWffRegisteredCacheRun currentWffMixedRecipe
    (currentWffRegisteredCacheInitial reserved) (state.2.2.2.2.2.map currentWffMixedEvent)).2 ∧
  CurrentWffRegisteredCacheReady currentWffMixedRecipe
    (currentWffRegisteredCacheInitial reserved) (state.2.2.2.2.2.map currentWffMixedEvent)

theorem current_wff_mixed_source_initial_program_history {N : Nat} 
    (node : Fin N) (reserved : Finset String) :
    CurrentWffMixedSourceProgramHistory reserved (currentWffMixedSourceInitial node reserved) := by
  exact ⟨rfl,trivial⟩

theorem current_wff_mixed_source_delta_program_history {N : Nat} 
    (reserved : Finset String) (before after : CurrentWffMixedSourceState N)
    (history : CurrentWffMixedSourceProgramHistory reserved before)
    (delta : CurrentWffMixedSourceProgramDelta before after) :
    CurrentWffMixedSourceProgramHistory reserved after := by
  rcases delta with ⟨he,hp⟩ | ⟨input,he,hp,ready⟩
  · constructor
    · rw [hp,he]; exact history.1
    · rw [he]; exact history.2
  · have program : (currentWffRegisteredCacheRun currentWffMixedRecipe
        (currentWffRegisteredCacheInitial reserved) (after.2.2.2.2.2.map currentWffMixedEvent)).2 =
        (currentWffRegisteredCacheStep currentWffMixedRecipe
          (currentWffMixedEvent input) before.2.2.2.2.1).2 := by
      rw [he,List.map_append,List.map_singleton,current_wff_registered_run_append_state,← history.1]
      rfl
    refine ⟨hp.trans program.symm,?_⟩
    rw [he,List.map_append,List.map_singleton]
    apply (current_wff_registered_ready_append _ _ _ _).mpr
    refine ⟨history.2,?_⟩
    rw [← history.1]
    exact ⟨ready,trivial⟩

theorem current_wff_mixed_source_run_program_history {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (reserved : Finset String) (n : Nat) (before after : CurrentWffMixedSourceState N)
    (run : CurrentWffMixedSourceRun original n before after)
    (available : CurrentWffMixedSourceAvailable original before)
    (hi : CurrentWffRegisteredCacheInvariant currentWffMixedRecipe
      currentWffMixedDeps before.2.2.2.2.1)
    (history : CurrentWffMixedSourceProgramHistory reserved before) :
    CurrentWffMixedSourceProgramHistory reserved after := by
  induction run with
  | zero => exact history
  | step n before middle after one tail ih =>
    have delta := current_wff_mixed_source_microstep_program_delta original before middle available one
    have mh := current_wff_mixed_source_delta_program_history reserved before middle history delta
    obtain ⟨ma,mi,_⟩ := current_wff_mixed_source_microstep_available original before middle available hi one
    exact ih ma mi mh

-- Ready and replay equality are conclusions of actual execution from the empty
-- compiler state. The caller supplies only the original variable reservation.
theorem current_wff_mixed_source_initial_run_program {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (node : Fin N) (reserved : Finset String)
    (covered : ∀ id wire, original id = .variable wire → wire ∈ reserved)
    (n : Nat) (after : CurrentWffMixedSourceState N)
    (run : CurrentWffMixedSourceRun original n (currentWffMixedSourceInitial node reserved) after) :
    CurrentWffMixedSourceProgramHistory reserved after := by
  exact current_wff_mixed_source_run_program_history original reserved n _ after run
    (current_wff_mixed_source_initial_available original node reserved covered)
    (current_wff_registered_cache_initial _ _ reserved)
    (current_wff_mixed_source_initial_program_history node reserved)


-- Literal source interpretation on the SAME mixed key/cache; scalar and
-- logical equations use their accepted source truth functions, fallback uses
-- the literal reversed shifted sum and signed integer AND/nonzero branch.
def currentWffMixedSourceValues (assignment : String → Bool) : CurrentWffMixedKey → List Bool
  | .inl old => (currentWffScalarLogicalRecipe Nat).2.2 assignment old
  | .inr table => currentWffTruthTableSourceValues table assignment

theorem current_wff_mixed_marker_fallback_decode (code : Nat) (masks : List Int)
    (tag : CurrentWffTruthTableFallbackTag code) :
    currentWffMixedMarkerInput code (currentWffPythonTupleLabel masks) =
      some (fun inputs => .inr (code,masks,inputs)) := by
  have kind : currentWffSourceLogicalKind code = none := by
    unfold currentWffSourceLogicalKind
    split <;> simp_all [CurrentWffTruthTableFallbackTag]
  simp [currentWffMixedMarkerInput,kind,tag,currentWffPythonTupleLabel]

-- Entire actual mixed MICROSTEP, not a successful-close provider. Includes
-- every output position, literal owner write, retained parser tasks/stack and
-- full cache/registration/used-name frame, including empty input/output tuples.
theorem current_wff_mixed_source_fallback_microstep_full_block {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (state : CurrentWffMixedSourceState N)
    (owner : Fin N) (code index : Nat) (masks : List Int) (children : List (Fin N))
    (wires : List String) (rest : List (CurrentWffToken N))
    (held : state.2.1 = some (.marker owner))
    (read : currentWffReadHeap original state.2.2.2.1 owner =
      .marker code index (currentWffPythonTupleLabel masks) children)
    (stack : state.2.2.1 = wires.reverse.map .variable++(.leftParen::rest))
    (arity : wires.length = children.length) (tag : CurrentWffTruthTableFallbackTag code)
    (invariant : CurrentWffRegisteredCacheInvariant currentWffMixedRecipe currentWffMixedDeps state.2.2.2.2.1)
    (available : wires.toFinset ⊆ state.2.2.2.2.1.1.2.2.2) :
    let input : CurrentWffMixedInput := .inr (code,masks,wires)
    let result := currentWffRegisteredCacheStep currentWffMixedRecipe (currentWffMixedEvent input) state.2.2.2.2.1
    currentWffMixedSourceMicroStep original state = result.1[index]?.map (fun wire =>
      (state.1,some (.variable wire),rest,Function.update state.2.2.2.1 owner (some wire),
        result.2,state.2.2.2.2.2++[input])) ∧
      result.1.length = masks.length ∧
      CurrentWffRegisteredCacheInvariant currentWffMixedRecipe currentWffMixedDeps result.2 ∧
      (∀ wire ∈ result.1, wire ∈ result.2.2.1) ∧
      (∀ wire ∈ state.2.2.2.2.1.2.1, wire ∈ result.2.2.1) ∧
      state.2.2.2.2.1.1.2.2.2 ⊆ result.2.1.2.2.2 ∧
      (currentWffMixedSourceMicroStep original state = none ↔ masks.length ≤ index) := by
  let input : CurrentWffMixedInput := .inr (code,masks,wires)
  let event := currentWffMixedEvent input
  let result := currentWffRegisteredCacheStep currentWffMixedRecipe event state.2.2.2.2.1
  have registered := current_wff_registered_cache_step_invariant currentWffMixedRecipe
    currentWffMixedDeps current_wff_mixed_deps_scope event state.2.2.2.2.1 invariant
    (current_wff_mixed_event_faithful input) available
  have block := current_wff_block_cache_step_invariant currentWffMixedRecipe
    (currentWffRegisteredCacheGuard state.2.2.2.2.1 event) event.1 state.2.2.2.2.1.1 invariant.1 available
  have projection := current_wff_registered_cache_step_projection currentWffMixedRecipe event state.2.2.2.2.1
  have width : result.1.length = masks.length := by
    rw [projection.1]
    exact block.2.2.1
  have used : state.2.2.2.2.1.1.2.2.2 ⊆ result.2.1.2.2.2 := by
    rw [projection.2]
    exact block.2.2.2
  have pop : currentWffStackPop children.length
      (wires.reverse.map CurrentWffToken.variable++(.leftParen::rest)) = some (wires,.leftParen::rest) := by
    rw [← arity]
    exact current_wff_stack_pop_values wires (.leftParen::rest)
  have execution : currentWffMixedSourceMicroStep original state = result.1[index]?.map (fun wire =>
      (state.1,some (.variable wire),rest,Function.update state.2.2.2.1 owner (some wire),
        result.2,state.2.2.2.2.2++[input])) := by
    simp only [currentWffMixedSourceMicroStep,held,read,
      current_wff_mixed_marker_fallback_decode code masks tag,stack,pop,bind,Option.bind_some,
      currentWffMixedSourceApplyGate,currentWffMixedSourceGate]
    cases result.1[index]? <;> rfl
  refine ⟨execution,width,registered.1,registered.2.1,registered.2.2,used,?_⟩
  rw [execution]
  exact Option.map_eq_none_iff.trans (by rw [List.getElem?_eq_none_iff,width])

-- ALL actual mixed parser runs from the empty initial state derive Ready,
-- complete cache replay and ONE shared source valuation. No supplied Ready,
-- cache truth/history or semantic/successful event provider is a hypothesis.
-- This is the execution invariant; total recursive parser completion and
-- emission/backend correctness are still separate parent obligations.
theorem current_wff_mixed_source_initial_run_joint_witness {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (node : Fin N) (reserved : Finset String)
    (covered : ∀ id wire, original id = .variable wire → wire ∈ reserved)
    (n : Nat) (after : CurrentWffMixedSourceState N)
    (run : CurrentWffMixedSourceRun original n (currentWffMixedSourceInitial node reserved) after)
    (assignment : String → Bool) :
    let events := after.2.2.2.2.2.map currentWffMixedEvent
    let replay := currentWffRegisteredCacheRun currentWffMixedRecipe (currentWffRegisteredCacheInitial reserved) events
    CurrentWffMixedSourceAvailable original after ∧
      CurrentWffRegisteredCacheInvariant currentWffMixedRecipe currentWffMixedDeps after.2.2.2.2.1 ∧
      CurrentWffMixedSourceProgramHistory reserved after ∧
      (∀ outputs ∈ replay.1, ∀ wire ∈ outputs, wire ∈ after.2.2.2.2.1.2.1) ∧
      ∃ extended : String → Bool,
        (∀ wire ∈ reserved, extended wire = assignment wire) ∧
        (∀ outputs key, (outputs,key) ∈ after.2.2.2.2.1.1.1 →
          outputs.map extended = currentWffMixedSourceValues extended key) ∧
        List.Forall₂ (fun outputs request => outputs.map extended = currentWffMixedSourceValues extended request.2)
          replay.1 (currentWffRegisteredCacheRequests currentWffMixedRecipe (currentWffRegisteredCacheInitial reserved) events) ∧
        (∀ key outputs, after.2.2.2.2.1.1.2.1 key = some outputs →
          outputs.map extended = currentWffMixedSourceValues extended key) ∧
        ∀ key outputs, after.2.2.2.2.1.1.2.1 key = some outputs → ∀ selected : Nat,
          (outputs[selected]?).map extended = (currentWffMixedSourceValues extended key)[selected]? := by
  have history := current_wff_mixed_source_initial_run_program original node reserved covered n after run
  obtain ⟨available,invariant,_⟩ := current_wff_mixed_source_initial_run_available original node reserved covered n after run
  let events := after.2.2.2.2.2.map currentWffMixedEvent
  let replay := currentWffRegisteredCacheRun currentWffMixedRecipe (currentWffRegisteredCacheInitial reserved) events
  have faithful : ∀ event ∈ events, event.2.toFinset = currentWffMixedDeps event.1 := by
    intro event member
    obtain ⟨input,_,rfl⟩ := List.mem_map.mp member
    exact current_wff_mixed_event_faithful input
  have replayInvariant := current_wff_registered_cache_run_invariant currentWffMixedRecipe currentWffMixedDeps
    current_wff_mixed_deps_scope (currentWffRegisteredCacheInitial reserved) events
    (current_wff_registered_cache_initial _ _ reserved) faithful history.2
  obtain ⟨extended,frame,satisfied,requests,cached⟩ := current_wff_registered_cache_empty_joint_witness
    currentWffMixedRecipe current_wff_mixed_recipe_local reserved events history.2 assignment
  have semantics (value : String → Bool) (key : CurrentWffMixedKey) :
      currentWffMixedRecipe.2.2 value key = currentWffMixedSourceValues value key := by
    cases key with
    | inl old => rfl
    | inr table =>
      change table.2.1.map (fun mask => mask.testBit (cnfNaryMetadataIndex table.2.2 value)) =
        table.2.1.map (fun mask : Int => decide
          (Int.land mask (1 <<< (currentWffTruthTableSourceIndex table.2.2 value : Int)) ≠ 0))
      apply List.map_congr_left
      intro mask _
      rw [current_wff_truth_table_source_shift_index]
      exact current_wff_truth_table_source_mask_branch mask (currentWffTruthTableSourceIndex table.2.2 value)
  have same : replay.2 = after.2.2.2.2.1 := history.1.symm
  dsimp only at replayInvariant
  rw [same] at satisfied cached replayInvariant
  refine ⟨available,invariant,history,replayInvariant.2.2,extended,frame,?_,?_,?_,?_⟩
  · intro outputs key member
    exact (satisfied outputs key member).trans (semantics extended key)
  · exact List.Forall₂.imp (fun _ request equal => equal.trans (semantics extended request.2)) requests
  · intro key outputs hit
    exact (cached key outputs hit).trans (semantics extended key)
  · intro key outputs hit selected
    simpa only [List.getElem?_map] using congrArg (fun values => values[selected]?)
      ((cached key outputs hit).trans (semantics extended key))

end CryptoQUBO
