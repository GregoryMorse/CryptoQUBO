module
public import CryptoQUBO.CurrentWffObjectTokenTrace
public import CryptoQUBO.CurrentWffRegisteredCache
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Source tags are projected from bool_exp: 19..22, not the 0..15 binary
-- opcode codec. Unsupported QUBO/affine/heuristic cases remain explicit gaps.
def currentWffSourceLogicalKind : Nat → Option CurrentWffLogicalKind
  | 19 => some .conjunction
  | 20 => some .disjunction
  | 21 => some .parity
  | 22 => some .negatedParity
  | _ => none

def currentWffSourceInputNames {Payload : Type} :
    CurrentWffScalarLogicalEventInput Payload → Finset String
  | .inl scalar => currentWffScalarInputs scalar
  | .inr logical => logical.2.2.toFinset

theorem current_wff_marker_ordered_inputs_subset (inputs : List String) (parity : Bool) :
    (currentWffMarkerOrderedInputs inputs parity).toFinset ⊆ inputs.toFinset := by
  intro wire hw
  have hm : wire ∈ (currentWffMarkerDictionary inputs).1 := by
    cases parity with
    | false => simpa [currentWffMarkerOrderedInputs] using hw
    | true =>
      have h : wire ∈ (currentWffMarkerDictionary inputs).1.filter
          (fun x => (currentWffMarkerDictionary inputs).2 x % 2 == 1) := by
        simpa [currentWffMarkerOrderedInputs] using hw
      exact (List.mem_filter.mp h).1
  rw [← (current_wff_marker_dictionary_complete inputs).2.1]
  exact List.mem_toFinset.mpr hm

-- Operational Ready follows from actual operands, including forgotten parity
-- representatives. No gate truth or returned-witness premise is used.
theorem current_wff_source_input_scope {Payload : Type}
    (input : CurrentWffScalarLogicalEventInput Payload) :
    (currentWffScalarLogicalRecipe Payload).1
      (currentWffScalarLogicalRegisteredEvent input).1 ⊆ currentWffSourceInputNames input := by
  cases input with
  | inl scalar => exact Finset.Subset.refl _
  | inr logical =>
    rcases logical with ⟨kind,payload,inputs⟩
    cases kind <;> first
      | simpa [currentWffScalarLogicalRecipe,currentWffScalarLogicalRegisteredEvent,
          currentWffLogicalRegisteredEvent,currentWffLogicalLookup,currentWffLogicalKeyInputs,
          currentWffSourceInputNames] using current_wff_marker_ordered_inputs_subset inputs false
      | simpa [currentWffScalarLogicalRecipe,currentWffScalarLogicalRegisteredEvent,
          currentWffLogicalRegisteredEvent,currentWffLogicalLookup,currentWffLogicalKeyInputs,
          currentWffSourceInputNames] using current_wff_marker_ordered_inputs_subset inputs true

-- Exact cache-selected output, not an arbitrary name provider. Option preserves
-- an invalid selected index as failure; it never substitutes a default wire.
def currentWffSourceGate {Payload : Type} [DecidableEq Payload]
    (input : CurrentWffScalarLogicalEventInput Payload) (index : Nat)
    (state : CurrentWffRegisteredCacheState (Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload))) :
    Option (String × CurrentWffRegisteredCacheState (Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload))) :=
  let result := currentWffRegisteredCacheStep (currentWffScalarLogicalRecipe Payload)
    (currentWffScalarLogicalRegisteredEvent input) state
  result.1[index]?.map (fun wire => (wire,result.2))

theorem current_wff_source_gate_registered {Payload : Type} [DecidableEq Payload]
    (input : CurrentWffScalarLogicalEventInput Payload)
    (state : CurrentWffRegisteredCacheState (Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload)))
    (hi : CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
      currentWffScalarLogicalRegisteredDeps state)
    (available : currentWffSourceInputNames input ⊆ state.1.2.2.2) :
    let result := currentWffRegisteredCacheStep (currentWffScalarLogicalRecipe Payload)
      (currentWffScalarLogicalRegisteredEvent input) state
    ∃ wire, currentWffSourceGate input 0 state = some (wire,result.2) ∧
      CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
        currentWffScalarLogicalRegisteredDeps result.2 ∧
      wire ∈ result.2.2.1 ∧ state.1.2.2.2 ⊆ result.2.1.2.2.2 := by
  let recipe := currentWffScalarLogicalRecipe Payload
  let event := currentWffScalarLogicalRegisteredEvent input
  have ready : recipe.1 event.1 ⊆ state.1.2.2.2 := (current_wff_source_input_scope input).trans available
  have registered := current_wff_registered_cache_step_invariant recipe
    currentWffScalarLogicalRegisteredDeps (current_wff_scalar_logical_registered_deps_scope Payload)
    event state hi (current_wff_scalar_logical_registered_event_faithful input) ready
  have block := current_wff_block_cache_step_invariant recipe
    (currentWffRegisteredCacheGuard state event) event.1 state.1 hi.1 ready
  have projection := current_wff_registered_cache_step_projection recipe event state
  have width : (currentWffRegisteredCacheStep recipe event state).1.length = 1 := by
    rw [projection.1]
    exact block.2.2.1
  obtain ⟨wire,hw⟩ := List.length_eq_one_iff.mp width
  refine ⟨wire,?_,registered.1,registered.2.1 wire (by simp [hw]),?_⟩
  · simp [currentWffSourceGate,recipe,event,hw]
  · rw [projection.2]
    exact block.2.2.2

def CurrentWffSourceState (N : Nat) (Payload : Type) :=
  List (CurrentWffTokenTask N) × Option (CurrentWffToken N) × List (CurrentWffToken N) ×
  (Fin N → Option String) ×
  CurrentWffRegisteredCacheState (Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload)) ×
  List (CurrentWffScalarLogicalEventInput Payload)

def currentWffSourceInitial {N : Nat} (Payload : Type) (node : Fin N) (reserved : Finset String) :
    CurrentWffSourceState N Payload :=
  ⟨[.expression node],none,[],fun _ => none,currentWffRegisteredCacheInitial reserved,[]⟩

def currentWffSourceApplyGate {N : Nat} {Payload : Type} [DecidableEq Payload]
    (input : CurrentWffScalarLogicalEventInput Payload) (index : Nat)
    (state : CurrentWffSourceState N Payload) : Option (String × CurrentWffSourceState N Payload) := do
  let result ← currentWffSourceGate input index state.2.2.2.2.1
  pure (result.1,((state).1,(state).2.1,(state).2.2.1,(state).2.2.2.1,result.2,state.2.2.2.2.2++[input]))

-- One explicit phase of ONE coupled state. Heap reads occur only at fetch or
-- live marker inspection. A binary/marker result is held, then consumed on the
-- following iteration; a negative branch consumes its held variable at once.
-- `none` means no transition; termination is checked separately from failure.
def currentWffSourceMicroStep {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (state : CurrentWffSourceState N Payload) : Option (CurrentWffSourceState N Payload) :=
  match state.2.1 with
  | none => match state.1 with
    | [] => none
    | task::rest =>
      let plan := currentWffTokenPlan (currentWffReadHeap original state.2.2.2.1) task
      some (plan.2++rest,some plan.1,(state).2.2.1,(state).2.2.2.1,(state).2.2.2.2.1,(state).2.2.2.2.2)
  | some (.constant value) => do
      let result ← currentWffSourceApplyGate (.inl (.constant value)) 0 state
      pure ((result.2).1,some (.variable result.1),(result.2).2.2.1,(result.2).2.2.2.1,(result.2).2.2.2.2.1,(result.2).2.2.2.2.2)
  | some (.variable wire) => match state.2.2.1 with
    | .negative owner::rest => do
      let result ← currentWffSourceApplyGate (.inl (.negative wire)) 0 state
      pure ((result.2).1,none,.variable result.1::rest,Function.update state.2.2.2.1 owner (some result.1),(result.2).2.2.2.2.1,(result.2).2.2.2.2.2)
    | _ => some ((state).1,none,.variable wire::state.2.2.1,(state).2.2.2.1,(state).2.2.2.2.1,(state).2.2.2.2.2)
  | some (.rightParen owner) => match state.2.2.1 with
    | .variable right::.binary code::.variable left::.leftParen::rest => do
      let result ← currentWffSourceApplyGate (.inl (.binary code left right)) 0 state
      pure ((result.2).1,some (.variable result.1),rest,Function.update state.2.2.2.1 owner (some result.1),(result.2).2.2.2.2.1,(result.2).2.2.2.2.2)
    | _ => none
  | some (.marker owner) => do
      match currentWffReadHeap original state.2.2.2.1 owner with
      | .marker code index payload children =>
        let kind ← currentWffSourceLogicalKind code
        let inputs ← currentWffStackPop children.length state.2.2.1
        match inputs.2 with
        | .leftParen::rest =>
          let result ← currentWffSourceApplyGate (.inr (kind,payloads payload,inputs.1)) index state
          pure ((result.2).1,some (.variable result.1),rest,Function.update state.2.2.2.1 owner (some result.1),(result.2).2.2.2.2.1,(result.2).2.2.2.2.2)
        | _ => none
      | _ => none
  | some token => some ((state).1,none,token::state.2.2.1,(state).2.2.2.1,(state).2.2.2.2.1,(state).2.2.2.2.2)

def CurrentWffSourceTerminal {N : Nat} {Payload : Type} (state : CurrentWffSourceState N Payload) : Prop :=
  state.1 = [] ∧ state.2.1 = none ∧ ∃ wire, state.2.2.1 = [.variable wire]

theorem current_wff_source_apply_gate_registered {N : Nat} {Payload : Type} [DecidableEq Payload]
    (input : CurrentWffScalarLogicalEventInput Payload) (state : CurrentWffSourceState N Payload)
    (hi : CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
      currentWffScalarLogicalRegisteredDeps state.2.2.2.2.1)
    (available : currentWffSourceInputNames input ⊆ state.2.2.2.2.1.1.2.2.2) :
    ∃ (wire : String) (next : CurrentWffSourceState N Payload), currentWffSourceApplyGate input 0 state = some (wire,next) ∧
      CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
        currentWffScalarLogicalRegisteredDeps next.2.2.2.2.1 ∧
      wire ∈ next.2.2.2.2.1.2.1 ∧ state.2.2.2.2.1.1.2.2.2 ⊆ next.2.2.2.2.1.1.2.2.2 ∧
      next.2.2.2.2.2 = state.2.2.2.2.2++[input] := by
  obtain ⟨wire,hgate,hin,hregistered,hframe⟩ := current_wff_source_gate_registered input state.2.2.2.2.1 hi available
  let result := currentWffRegisteredCacheStep (currentWffScalarLogicalRecipe Payload)
    (currentWffScalarLogicalRegisteredEvent input) state.2.2.2.2.1
  let next : CurrentWffSourceState N Payload :=
    ((state).1,(state).2.1,(state).2.2.1,(state).2.2.2.1,result.2,state.2.2.2.2.2++[input])
  refine ⟨wire,next,?_,hin,hregistered,hframe,rfl⟩
  simp only [currentWffSourceApplyGate,hgate,bind,Option.bind_some,pure]
  rfl

-- Input availability is derived from the actual counted pop, not a supplied
-- well-formed event oracle. Every returned name occurs as a VAR in the stack.
theorem current_wff_stack_pop_name_origin {N : Nat} (arity : Nat)
    (stack : List (CurrentWffToken N)) (wires : List String) (rest : List (CurrentWffToken N))
    (pop : currentWffStackPop arity stack = some (wires,rest)) :
    ∀ wire ∈ wires, .variable wire ∈ stack := by
  induction arity generalizing stack wires rest with
  | zero =>
    simp only [currentWffStackPop,Option.some.injEq,Prod.mk.injEq] at pop
    obtain ⟨rfl,rfl⟩ := pop
    simp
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
        intro wire hm
        rcases List.mem_append.mp hm with hm | hm
        · exact List.mem_cons_of_mem _ (ih _ _ _ hp wire hm)
        · have he := List.mem_singleton.mp hm
          subst wire
          exact List.mem_cons_self

theorem current_wff_source_binary_close {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (state : CurrentWffSourceState N Payload) (owner : Fin N) (code : Fin 16)
    (left right : String) (rest : List (CurrentWffToken N))
    (held : state.2.1 = some (.rightParen owner))
    (stack : state.2.2.1 = .variable right::.binary code::.variable left::.leftParen::rest)
    (hi : CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
      currentWffScalarLogicalRegisteredDeps state.2.2.2.2.1)
    (covered : ∀ wire, .variable wire ∈ state.2.2.1 → wire ∈ state.2.2.2.2.1.1.2.2.2) :
    ∃ (wire : String) (next : CurrentWffSourceState N Payload), currentWffSourceMicroStep original payloads state =
      some ((next).1,some (.variable wire),rest,Function.update state.2.2.2.1 owner (some wire),(next).2.2.2.2.1,(next).2.2.2.2.2) ∧
      CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
        currentWffScalarLogicalRegisteredDeps next.2.2.2.2.1 ∧
      wire ∈ next.2.2.2.2.1.2.1 ∧
      next.2.2.2.2.2 = state.2.2.2.2.2++[.inl (.binary code left right)] := by
  have available : currentWffSourceInputNames (Payload:=Payload) (.inl (.binary code left right)) ⊆
      state.2.2.2.2.1.1.2.2.2 := by
    intro wire hw
    simp only [currentWffSourceInputNames,currentWffScalarInputs,Finset.mem_insert,Finset.mem_singleton] at hw
    apply covered wire
    rcases hw with rfl | rfl <;> simp [stack]
  obtain ⟨wire,next,hgate,hin,hr,_,he⟩ := current_wff_source_apply_gate_registered
    (.inl (.binary code left right)) state hi available
  refine ⟨wire,next,?_,hin,hr,he⟩
  simp [currentWffSourceMicroStep,held,stack,hgate]
  rfl

theorem current_wff_source_negative_close {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (state : CurrentWffSourceState N Payload) (owner : Fin N) (input : String)
    (rest : List (CurrentWffToken N)) (held : state.2.1 = some (.variable input))
    (stack : state.2.2.1 = .negative owner::rest)
    (hi : CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
      currentWffScalarLogicalRegisteredDeps state.2.2.2.2.1)
    (covered : input ∈ state.2.2.2.2.1.1.2.2.2) :
    ∃ (wire : String) (next : CurrentWffSourceState N Payload), currentWffSourceMicroStep original payloads state =
      some ((next).1,none,.variable wire::rest,Function.update state.2.2.2.1 owner (some wire),(next).2.2.2.2.1,(next).2.2.2.2.2) ∧
      CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
        currentWffScalarLogicalRegisteredDeps next.2.2.2.2.1 ∧
      wire ∈ next.2.2.2.2.1.2.1 ∧ next.2.2.2.2.2 = state.2.2.2.2.2++[.inl (.negative input)] := by
  have available : currentWffSourceInputNames (Payload:=Payload) (.inl (.negative input)) ⊆
      state.2.2.2.2.1.1.2.2.2 := by simpa [currentWffSourceInputNames,currentWffScalarInputs] using covered
  obtain ⟨wire,next,hgate,hin,hr,_,he⟩ := current_wff_source_apply_gate_registered
    (.inl (.negative input)) state hi available
  refine ⟨wire,next,?_,hin,hr,he⟩
  simp [currentWffSourceMicroStep,held,stack,hgate]
  rfl

theorem current_wff_source_logical_close {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (state : CurrentWffSourceState N Payload) (owner : Fin N) (code payload : Nat)
    (children : List (Fin N)) (kind : CurrentWffLogicalKind) (inputs : List String)
    (rest : List (CurrentWffToken N)) (held : state.2.1 = some (.marker owner))
    (live : currentWffReadHeap original state.2.2.2.1 owner = .marker code 0 payload children)
    (tag : currentWffSourceLogicalKind code = some kind)
    (pop : currentWffStackPop children.length state.2.2.1 = some (inputs,.leftParen::rest))
    (hi : CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
      currentWffScalarLogicalRegisteredDeps state.2.2.2.2.1)
    (covered : ∀ wire, .variable wire ∈ state.2.2.1 → wire ∈ state.2.2.2.2.1.1.2.2.2) :
    ∃ (wire : String) (next : CurrentWffSourceState N Payload), currentWffSourceMicroStep original payloads state =
      some ((next).1,some (.variable wire),rest,Function.update state.2.2.2.1 owner (some wire),(next).2.2.2.2.1,(next).2.2.2.2.2) ∧
      CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
        currentWffScalarLogicalRegisteredDeps next.2.2.2.2.1 ∧
      wire ∈ next.2.2.2.2.1.2.1 ∧
      next.2.2.2.2.2 = state.2.2.2.2.2++[.inr (kind,payloads payload,inputs)] := by
  have available : currentWffSourceInputNames (.inr (kind,payloads payload,inputs)) ⊆
      state.2.2.2.2.1.1.2.2.2 := by
    intro wire hw
    apply covered wire
    exact current_wff_stack_pop_name_origin _ _ _ _ pop wire (List.mem_toFinset.mp hw)
  obtain ⟨wire,next,hgate,hin,hr,_,he⟩ := current_wff_source_apply_gate_registered
    (.inr (kind,payloads payload,inputs)) state hi available
  refine ⟨wire,next,?_,hin,hr,he⟩
  simp [currentWffSourceMicroStep,held,live,tag,pop,hgate]
  rfl

theorem current_wff_source_constant_hold {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (state : CurrentWffSourceState N Payload) (value : Bool)
    (held : state.2.1 = some (.constant value))
    (hi : CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
      currentWffScalarLogicalRegisteredDeps state.2.2.2.2.1) :
    ∃ (wire : String) (next : CurrentWffSourceState N Payload),
      currentWffSourceMicroStep original payloads state =
        some ((next).1,some (.variable wire),(next).2.2.1,(next).2.2.2.1,(next).2.2.2.2.1,(next).2.2.2.2.2) ∧
      CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
        currentWffScalarLogicalRegisteredDeps next.2.2.2.2.1 ∧
      wire ∈ next.2.2.2.2.1.2.1 ∧ next.2.2.2.2.2 = state.2.2.2.2.2++[.inl (.constant value)] := by
  have available : currentWffSourceInputNames (Payload:=Payload) (.inl (.constant value)) ⊆
      state.2.2.2.2.1.1.2.2.2 := by simp [currentWffSourceInputNames,currentWffScalarInputs]
  obtain ⟨wire,next,hgate,hin,hr,_,he⟩ := current_wff_source_apply_gate_registered
    (.inl (.constant value)) state hi available
  exact ⟨wire,next,by simp [currentWffSourceMicroStep,held,hgate]; rfl,hin,hr,he⟩

-- Only a generator-resumption phase may change its pending tasks. This exact
-- current-heap read can be composed with the ownership token trace.
theorem current_wff_source_fetch {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (state : CurrentWffSourceState N Payload) (task : CurrentWffTokenTask N)
    (rest : List (CurrentWffTokenTask N))
    (held : state.2.1 = none) (tasks : state.1 = task::rest) :
    let plan := currentWffTokenPlan (currentWffReadHeap original state.2.2.2.1) task
    currentWffSourceMicroStep original payloads state =
      some (plan.2++rest,some plan.1,(state).2.2.1,(state).2.2.2.1,(state).2.2.2.2.1,(state).2.2.2.2.2) := by
  simp [currentWffSourceMicroStep,held,tasks]
  rfl

end CryptoQUBO
