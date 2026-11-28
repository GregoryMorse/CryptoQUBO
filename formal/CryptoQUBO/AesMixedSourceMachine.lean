module
public import CryptoQUBO.AesMixedCompilerCache
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Data-only injective representation of complete affine compiler payloads in
the existing finite heap's Nat payload field. Not a Python object/id codec. -/
def AesAffineCompilerPayload := List Nat × List Nat × List (Nat × Option Nat)
attribute [reducible] AesAffineCompilerPayload

def aesAffineCompilerPayloadCode (spec : AesAffineCompilerPayload) : Nat := Encodable.encode spec

/-- Extend the existing marker decoder with the actual affine tag. Both width
checks and all old tag/tuple failures remain; code18 is still unsupported. -/
def aesMixedMarkerInput (code payload : Nat) : Option (List String → AesMixedCompilerInput) :=
  if code = 23 then do
    let spec ← Encodable.decode (α := AesAffineCompilerPayload) payload
    if spec.1.length ≠ spec.2.1.length ∨ spec.1.length ≠ spec.2.2.length then none
    else some (fun inputs => .inr (spec.1,spec.2.1,spec.2.2,inputs))
  else (currentWffMixedMarkerInput code payload).map (fun makeInput inputs => .inl (makeInput inputs))

def aesMixedSourceInputNames : AesMixedCompilerInput → Finset String
  | .inl old => currentWffMixedSourceInputNames old
  | .inr affine => affine.2.2.2.toFinset

theorem aes_mixed_source_input_scope (input : AesMixedCompilerInput) :
    aesMixedCompilerRecipe.1 (aesMixedCompilerEvent input).1 ⊆ aesMixedSourceInputNames input := by
  cases input with
  | inl old => exact current_wff_mixed_source_input_scope old
  | inr affine => exact Finset.Subset.refl _

theorem aes_mixed_marker_input_names (code payload : Nat)
    (makeInput : List String → AesMixedCompilerInput)
    (decoded : aesMixedMarkerInput code payload = some makeInput) (inputs : List String) :
    aesMixedSourceInputNames (makeInput inputs) = inputs.toFinset := by
  unfold aesMixedMarkerInput at decoded
  split at decoded
  · cases hs : Encodable.decode (α := AesAffineCompilerPayload) payload with
    | none => simp only [hs,bind,Option.bind_none,reduceCtorEq] at decoded
    | some spec =>
      simp only [hs,bind,Option.bind_some] at decoded
      split at decoded
      · simp at decoded
      · have h := Option.some.inj decoded
        subst makeInput
        rfl
  · obtain ⟨old,hd,he⟩ := Option.map_eq_some_iff.mp decoded
    subst makeInput
    exact current_wff_mixed_marker_input_names code payload old hd inputs

theorem aes_mixed_affine_marker_decode (masks constants : List Nat) (basis : List (Nat × Option Nat))
    (same : masks.length = constants.length) (width : basis.length = masks.length) :
    aesMixedMarkerInput 23 (aesAffineCompilerPayloadCode (masks,constants,basis)) =
      some (fun inputs => .inr (masks,constants,basis,inputs)) := by
  simp [aesMixedMarkerInput,aesAffineCompilerPayloadCode,same,width]

theorem aes_mixed_affine_marker_bad_width (masks constants : List Nat) (basis : List (Nat × Option Nat))
    (bad : masks.length ≠ constants.length ∨ masks.length ≠ basis.length) :
    aesMixedMarkerInput 23 (aesAffineCompilerPayloadCode (masks,constants,basis)) = none := by
  simp [aesMixedMarkerInput,aesAffineCompilerPayloadCode,bad]

def AesMixedSourceState (N : Nat) :=
  List (CurrentWffTokenTask N) × Option (CurrentWffToken N) × List (CurrentWffToken N) ×
  (Fin N → Option String) × CurrentWffRegisteredCacheState AesMixedCompilerKey × List AesMixedCompilerInput

def aesMixedSourceInitial {N : Nat} (node : Fin N) (reserved : Finset String) : AesMixedSourceState N :=
  ⟨[.expression node],none,[],fun _ => none,currentWffRegisteredCacheInitial reserved,[]⟩

def aesMixedSourceGate [DecidableEq AesMixedCompilerKey] (input : AesMixedCompilerInput) (index : Nat)
    (state : CurrentWffRegisteredCacheState AesMixedCompilerKey) :
    Option (String × CurrentWffRegisteredCacheState AesMixedCompilerKey) :=
  let result := currentWffRegisteredCacheStep aesMixedCompilerRecipe (aesMixedCompilerEvent input) state
  result.1[index]?.map (fun wire => (wire,result.2))

def aesMixedSourceApplyGate [DecidableEq AesMixedCompilerKey] {N : Nat} (input : AesMixedCompilerInput) (index : Nat)
    (state : AesMixedSourceState N) : Option (String × AesMixedSourceState N) := do
  let result ← aesMixedSourceGate input index state.2.2.2.2.1
  pure (result.1,((state).1,(state).2.1,(state).2.2.1,(state).2.2.2.1,result.2,state.2.2.2.2.2++[input]))

def aesMixedSourceMicroStep [DecidableEq AesMixedCompilerKey] {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (state : AesMixedSourceState N) : Option (AesMixedSourceState N) :=
  match state.2.1 with
  | none => match state.1 with
    | [] => none
    | task::rest =>
      let plan := currentWffTokenPlan (currentWffReadHeap original state.2.2.2.1) task
      some (plan.2++rest,some plan.1,(state).2.2.1,(state).2.2.2.1,(state).2.2.2.2.1,(state).2.2.2.2.2)
  | some (.constant value) => do
      let result ← aesMixedSourceApplyGate (.inl (.inl (.inl (.constant value)))) 0 state
      pure ((result.2).1,some (.variable result.1),(result.2).2.2.1,(result.2).2.2.2.1,(result.2).2.2.2.2.1,(result.2).2.2.2.2.2)
  | some (.variable wire) => match state.2.2.1 with
    | .negative owner::rest => do
      let result ← aesMixedSourceApplyGate (.inl (.inl (.inl (.negative wire)))) 0 state
      pure ((result.2).1,none,.variable result.1::rest,Function.update state.2.2.2.1 owner (some result.1),(result.2).2.2.2.2.1,(result.2).2.2.2.2.2)
    | _ => some ((state).1,none,.variable wire::state.2.2.1,(state).2.2.2.1,(state).2.2.2.2.1,(state).2.2.2.2.2)
  | some (.rightParen owner) => match state.2.2.1 with
    | .variable right::.binary code::.variable left::.leftParen::rest => do
      let result ← aesMixedSourceApplyGate (.inl (.inl (.inl (.binary code left right)))) 0 state
      pure ((result.2).1,some (.variable result.1),rest,Function.update state.2.2.2.1 owner (some result.1),(result.2).2.2.2.2.1,(result.2).2.2.2.2.2)
    | _ => none
  | some (.marker owner) => do
      match currentWffReadHeap original state.2.2.2.1 owner with
      | .marker code index payload children =>
        let makeInput ← aesMixedMarkerInput code payload
        let inputs ← currentWffStackPop children.length state.2.2.1
        match inputs.2 with
        | .leftParen::rest =>
          let result ← aesMixedSourceApplyGate (makeInput inputs.1) index state
          pure ((result.2).1,some (.variable result.1),rest,Function.update state.2.2.2.1 owner (some result.1),(result.2).2.2.2.2.1,(result.2).2.2.2.2.2)
        | _ => none
      | _ => none
  | some token => some ((state).1,none,token::state.2.2.1,(state).2.2.2.1,(state).2.2.2.2.1,(state).2.2.2.2.2)

def AesMixedSourceAvailable {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) (state : AesMixedSourceState N) : Prop :=
  (∀ node wire, original node = .variable wire → wire ∈ state.2.2.2.2.1.1.2.2.2) ∧
  (∀ node wire, state.2.2.2.1 node = some wire → wire ∈ state.2.2.2.2.1.1.2.2.2) ∧
  (∀ wire, .variable wire ∈ state.2.2.1 → wire ∈ state.2.2.2.2.1.1.2.2.2) ∧
  (∀ wire, state.2.1 = some (.variable wire) → wire ∈ state.2.2.2.2.1.1.2.2.2) ∧
  (∀ wire, .emit (.variable wire) ∈ state.1 → wire ∈ state.2.2.2.2.1.1.2.2.2)

theorem aes_mixed_source_initial_available [DecidableEq AesMixedCompilerKey] {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) (node : Fin N) (reserved : Finset String)
    (covered : ∀ n wire, original n = .variable wire → wire ∈ reserved) :
    AesMixedSourceAvailable original (aesMixedSourceInitial node reserved) := by
  refine ⟨?_,?_,?_,?_,?_⟩
  · exact covered
  · simp [aesMixedSourceInitial]
  · simp [aesMixedSourceInitial]
  · simp [aesMixedSourceInitial]
  · simp [aesMixedSourceInitial]

theorem aes_mixed_source_available_grow [DecidableEq AesMixedCompilerKey] {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) (state : AesMixedSourceState N)
    (available : AesMixedSourceAvailable original state)
    (program : CurrentWffRegisteredCacheState AesMixedCompilerKey)
    (events : List (AesMixedCompilerInput))
    (frame : state.2.2.2.2.1.1.2.2.2 ⊆ program.1.2.2.2) :
    AesMixedSourceAvailable original ((state).1,(state).2.1,(state).2.2.1,(state).2.2.2.1,program,events) := by
  exact ⟨fun n w h => frame (available.1 n w h),
    fun n w h => frame (available.2.1 n w h),
    fun w h => frame (available.2.2.1 w h),
    fun w h => frame (available.2.2.2.1 w h),
    fun w h => frame (available.2.2.2.2 w h)⟩

theorem aes_mixed_source_read_variable_available [DecidableEq AesMixedCompilerKey] {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) (state : AesMixedSourceState N)
    (available : AesMixedSourceAvailable original state) (node : Fin N) (wire : String)
    (read : currentWffReadHeap original state.2.2.2.1 node = .variable wire) :
    wire ∈ state.2.2.2.2.1.1.2.2.2 := by
  cases hc : state.2.2.2.1 node with
  | none => exact available.1 node wire (by simpa [currentWffReadHeap,hc] using read)
  | some name =>
    have he : name = wire := by simpa [currentWffReadHeap,hc] using read
    subst name
    exact available.2.1 node wire hc

theorem aes_mixed_source_fetch_available [DecidableEq AesMixedCompilerKey] {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) (state : AesMixedSourceState N)
    (available : AesMixedSourceAvailable original state) (task : CurrentWffTokenTask N)
    (rest : List (CurrentWffTokenTask N)) (tasks : state.1 = task::rest) :
    let plan := currentWffTokenPlan (currentWffReadHeap original state.2.2.2.1) task
    AesMixedSourceAvailable original (plan.2++rest,some plan.1,(state).2.2.1,(state).2.2.2.1,(state).2.2.2.2.1,(state).2.2.2.2.2) := by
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
      exact aes_mixed_source_read_variable_available original state available node wire (by simpa [hw] using hs)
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
theorem aes_mixed_source_apply_gate_available [DecidableEq AesMixedCompilerKey] {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) (state : AesMixedSourceState N)
    (available : AesMixedSourceAvailable original state)
    (hi : CurrentWffRegisteredCacheInvariant aesMixedCompilerRecipe
      aesMixedCompilerDeps state.2.2.2.2.1)
    (input : AesMixedCompilerInput) (index : Nat)
    (covered : aesMixedSourceInputNames input ⊆ state.2.2.2.2.1.1.2.2.2)
    (wire : String) (next : AesMixedSourceState N)
    (step : aesMixedSourceApplyGate input index state = some (wire,next)) :
    AesMixedSourceAvailable original next ∧
      CurrentWffRegisteredCacheInvariant aesMixedCompilerRecipe
        aesMixedCompilerDeps next.2.2.2.2.1 ∧
      wire ∈ next.2.2.2.2.1.1.2.2.2 ∧ state.2.2.2.2.1.1.2.2.2 ⊆ next.2.2.2.2.1.1.2.2.2 ∧
      next.1 = state.1 ∧ next.2.1 = state.2.1 ∧ next.2.2.1 = state.2.2.1 ∧
      next.2.2.2.1 = state.2.2.2.1 := by
  let recipe := aesMixedCompilerRecipe
  let event := aesMixedCompilerEvent input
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
    have ready := (aes_mixed_source_input_scope input).trans covered
    have registered := current_wff_registered_cache_step_invariant recipe
      aesMixedCompilerDeps aes_mixed_compiler_deps_scope
      event state.2.2.2.2.1 hi (aes_mixed_compiler_event_faithful input) ready
    have block := current_wff_block_cache_step_invariant recipe
      (currentWffRegisteredCacheGuard state.2.2.2.2.1 event) event.1 state.2.2.2.2.1.1 hi.1 ready
    have projection := current_wff_registered_cache_step_projection recipe event state.2.2.2.2.1
    have frame : state.2.2.2.2.1.1.2.2.2 ⊆ result.2.1.2.2.2 := by
      rw [projection.2]
      exact block.2.2.2
    have hreg := registered.2.1 wire (by rw [← hw]; exact List.mem_of_getElem? hg)
    exact ⟨aes_mixed_source_available_grow original state available result.2 _ frame,
      registered.1,registered.1.2.2.1 wire hreg,frame,rfl,rfl,rfl,rfl⟩

theorem aes_mixed_source_available_clear [DecidableEq AesMixedCompilerKey] {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) (state : AesMixedSourceState N)
    (available : AesMixedSourceAvailable original state) (owner : Fin N) (output : String)
    (covered : output ∈ state.2.2.2.2.1.1.2.2.2) :
    AesMixedSourceAvailable original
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

theorem aes_mixed_source_available_controls [DecidableEq AesMixedCompilerKey] {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) (state : AesMixedSourceState N)
    (available : AesMixedSourceAvailable original state)
    (stack : List (CurrentWffToken N)) (held : Option (CurrentWffToken N))
    (stackNames : ∀ wire, .variable wire ∈ stack → wire ∈ state.2.2.2.2.1.1.2.2.2)
    (heldNames : ∀ wire, held = some (.variable wire) → wire ∈ state.2.2.2.2.1.1.2.2.2) :
    AesMixedSourceAvailable original ((state).1,held,stack,(state).2.2.2.1,(state).2.2.2.2.1,(state).2.2.2.2.2) :=
  ⟨available.1,available.2.1,stackNames,heldNames,available.2.2.2.2⟩

-- The exact post-cache edits used by constant/unary/binary/marker branches.
-- The scopes below concern membership in the OLD stack or this actual output;
-- they do not assume a successful or semantically correct whole event stream.
theorem aes_mixed_source_gate_install_available [DecidableEq AesMixedCompilerKey] {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) (state : AesMixedSourceState N)
    (available : AesMixedSourceAvailable original state)
    (hi : CurrentWffRegisteredCacheInvariant aesMixedCompilerRecipe
      aesMixedCompilerDeps state.2.2.2.2.1)
    (input : AesMixedCompilerInput) (index : Nat)
    (covered : aesMixedSourceInputNames input ⊆ state.2.2.2.2.1.1.2.2.2)
    (wire : String) (gateState : AesMixedSourceState N)
    (step : aesMixedSourceApplyGate input index state = some (wire,gateState))
    (owner : Option (Fin N)) (stack : List (CurrentWffToken N)) (held : Option (CurrentWffToken N))
    (stackScope : ∀ w, .variable w ∈ stack → .variable w ∈ state.2.2.1 ∨ w = wire)
    (heldScope : ∀ w, held = some (.variable w) → state.2.1 = some (.variable w) ∨ w = wire) :
    let next : AesMixedSourceState N :=
      ((gateState).1,held,stack,(owner.elim state.2.2.2.1 (fun node => Function.update state.2.2.2.1 node (some wire))),(gateState).2.2.2.2.1,(gateState).2.2.2.2.2)
    AesMixedSourceAvailable original next ∧
      CurrentWffRegisteredCacheInvariant aesMixedCompilerRecipe
        aesMixedCompilerDeps next.2.2.2.2.1 ∧
      state.2.2.2.2.1.1.2.2.2 ⊆ next.2.2.2.2.1.1.2.2.2 := by
  obtain ⟨ba,bi,bwire,frame,bt,bh,bs,bc⟩ :=
    aes_mixed_source_apply_gate_available original state available hi input index covered wire gateState step
  have heap : AesMixedSourceAvailable original
      ((gateState).1,(gateState).2.1,(gateState).2.2.1,(owner.elim state.2.2.2.1 (fun node => Function.update state.2.2.2.1 node (some wire))),(gateState).2.2.2.2.1,(gateState).2.2.2.2.2) := by
    cases owner with
    | none => simpa only [AesMixedSourceAvailable,Option.elim,← bc] using ba
    | some node => simpa only [AesMixedSourceAvailable,Option.elim,← bc] using aes_mixed_source_available_clear original gateState ba node wire bwire
  refine ⟨aes_mixed_source_available_controls original _ heap stack held ?_ ?_,bi,frame⟩
  · intro w hw
    rcases stackScope w hw with old | he
    · exact frame (available.2.2.1 w old)
    · exact he ▸ bwire
  · intro w hw
    rcases heldScope w hw with old | he
    · exact frame (available.2.2.2.1 w old)
    · exact he ▸ bwire

theorem aes_mixed_source_microstep_available [DecidableEq AesMixedCompilerKey] {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (state next : AesMixedSourceState N)
    (available : AesMixedSourceAvailable original state)
    (hi : CurrentWffRegisteredCacheInvariant aesMixedCompilerRecipe
      aesMixedCompilerDeps state.2.2.2.2.1)
    (step : aesMixedSourceMicroStep original state = some next) :
    AesMixedSourceAvailable original next ∧
      CurrentWffRegisteredCacheInvariant aesMixedCompilerRecipe
        aesMixedCompilerDeps next.2.2.2.2.1 ∧
      state.2.2.2.2.1.1.2.2.2 ⊆ next.2.2.2.2.1.1.2.2.2 := by
  have push : ∀ token, state.2.1 = some token →
      AesMixedSourceAvailable original ((state).1,none,token::state.2.2.1,(state).2.2.2.1,(state).2.2.2.2.1,(state).2.2.2.2.2) := by
    intro token hh
    apply aes_mixed_source_available_controls original state available
    · intro wire hm
      rcases List.mem_cons.mp hm with he | hm
      · exact available.2.2.2.1 wire (by simpa only [← he] using hh)
      · exact available.2.2.1 wire hm
    · simp
  cases hh : state.2.1 with
  | none =>
    cases ht : state.1 with
    | nil => simp [aesMixedSourceMicroStep,hh,ht] at step
    | cons task rest =>
      simp only [aesMixedSourceMicroStep,hh,ht] at step
      have step := Option.some.inj step
      subst next
      exact ⟨aes_mixed_source_fetch_available original state available task rest ht,hi,Finset.Subset.refl _⟩
  | some token =>
    cases token with
    | constant value =>
      cases hg : aesMixedSourceApplyGate (.inl (.inl (.inl (.constant value)))) 0 state with
      | none => simp [aesMixedSourceMicroStep,hh,hg] at step
      | some pair =>
        rcases pair with ⟨wire,gateState⟩
        simp only [aesMixedSourceMicroStep,hh,hg,bind,Option.bind_some,pure] at step
        have step := Option.some.inj step
        subst next
        have covered : aesMixedSourceInputNames (.inl (.inl (.inl (.constant value)))) ⊆
            state.2.2.2.2.1.1.2.2.2 := by simp [aesMixedSourceInputNames,currentWffMixedSourceInputNames,currentWffSourceInputNames,currentWffScalarInputs]
        obtain ⟨ba,bi,bw,frame,_,_,_,_⟩ := aes_mixed_source_apply_gate_available
          original state available hi _ 0 covered wire gateState hg
        refine ⟨aes_mixed_source_available_controls original gateState ba gateState.2.2.1
          (some (.variable wire)) ba.2.2.1 ?_,bi,frame⟩
        intro w he
        have eq : wire = w := by simpa using he
        exact eq ▸ bw
    | «variable» input =>
      simp only [aesMixedSourceMicroStep,hh] at step
      split at step
      · rename_i owner rest hs
        cases hg : aesMixedSourceApplyGate (.inl (.inl (.inl (.negative input)))) 0 state with
        | none => simp [hg] at step
        | some pair =>
          rcases pair with ⟨wire,gateState⟩
          simp only [hg,bind,Option.bind_some,pure] at step
          have step := Option.some.inj step
          subst next
          have covered : aesMixedSourceInputNames (.inl (.inl (.inl (.negative input)))) ⊆
              state.2.2.2.2.1.1.2.2.2 := by
            simpa [aesMixedSourceInputNames,currentWffMixedSourceInputNames,currentWffSourceInputNames,currentWffScalarInputs] using available.2.2.2.1 input hh
          apply aes_mixed_source_gate_install_available original state available hi _ 0 covered wire gateState hg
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
      simp only [aesMixedSourceMicroStep,hh] at step
      split at step
      · rename_i right code left rest hs
        cases hg : aesMixedSourceApplyGate (.inl (.inl (.inl (.binary code left right)))) 0 state with
        | none => simp [hg] at step
        | some pair =>
          rcases pair with ⟨wire,gateState⟩
          simp only [hg,bind,Option.bind_some,pure] at step
          have step := Option.some.inj step
          subst next
          have covered : aesMixedSourceInputNames (.inl (.inl (.inl (.binary code left right)))) ⊆
              state.2.2.2.2.1.1.2.2.2 := by
            intro w hw
            simp only [aesMixedSourceInputNames,currentWffMixedSourceInputNames,currentWffSourceInputNames,currentWffScalarInputs,Finset.mem_insert,Finset.mem_singleton] at hw
            apply available.2.2.1 w
            rcases hw with rfl | rfl <;> simp [hs]
          apply aes_mixed_source_gate_install_available original state available hi _ 0 covered wire gateState hg
            (some owner) rest (some (.variable wire))
          · intro w hm; left; simp [hs,hm]
          · intro w he; right; simpa using he.symm
      · simp at step
    | marker owner =>
      cases hl : currentWffReadHeap original state.2.2.2.1 owner <;>
        try (solve | simp [aesMixedSourceMicroStep,hh,hl] at step)
      rename_i code index payload children
      cases hk : aesMixedMarkerInput code payload with
      | none => simp [aesMixedSourceMicroStep,hh,hl,hk] at step
      | some makeInput =>
        cases hp : currentWffStackPop children.length state.2.2.1 with
        | none => simp [aesMixedSourceMicroStep,hh,hl,hk,hp] at step
        | some pair =>
          rcases pair with ⟨inputs,remaining⟩
          simp only [aesMixedSourceMicroStep,hh,hl,hk,hp,bind,Option.bind_some] at step
          split at step
          · rename_i _ rest
            cases hg : aesMixedSourceApplyGate (makeInput inputs) index state with
            | none => simp [hg] at step
            | some pair =>
              rcases pair with ⟨wire,gateState⟩
              simp only [hg,Option.bind_some,pure] at step
              have step := Option.some.inj step
              subst next
              have covered : aesMixedSourceInputNames (makeInput inputs) ⊆
                  state.2.2.2.2.1.1.2.2.2 := by
                intro w hw
                rw [aes_mixed_marker_input_names code payload makeInput hk inputs] at hw
                exact available.2.2.1 w
                  (current_wff_stack_pop_name_origin _ _ _ _ hp w (List.mem_toFinset.mp hw))
              apply aes_mixed_source_gate_install_available original state available hi _ index covered wire gateState hg
                (some owner) rest (some (.variable wire))
              · intro w hm; left
                apply current_wff_stack_pop_rest_name_origin _ _ _ _ hp w
                exact List.mem_cons_of_mem _ hm
              · intro w he; right; simpa using he.symm
          · simp at step
    | negative owner =>
      simp only [aesMixedSourceMicroStep,hh] at step
      have step := Option.some.inj step
      subst next
      exact ⟨push _ hh,hi,Finset.Subset.refl _⟩
    | leftParen =>
      simp only [aesMixedSourceMicroStep,hh] at step
      have step := Option.some.inj step
      subst next
      exact ⟨push _ hh,hi,Finset.Subset.refl _⟩
    | binary code =>
      simp only [aesMixedSourceMicroStep,hh] at step
      have step := Option.some.inj step
      subst next
      exact ⟨push _ hh,hi,Finset.Subset.refl _⟩

-- Finite execution of the actual partial transition FUNCTION. No constructor
-- takes Ready, an operand oracle, or a semantic/correctness provider.
inductive AesMixedSourceRun [DecidableEq AesMixedCompilerKey] {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N)  :
    Nat → AesMixedSourceState N → AesMixedSourceState N → Prop where
  | zero : ∀ (state : AesMixedSourceState N), AesMixedSourceRun original 0 state state
  | step : ∀ (n : Nat) (before middle after : AesMixedSourceState N)
      (_one : aesMixedSourceMicroStep original before = some middle)
      (_tail : AesMixedSourceRun original n middle after),
      AesMixedSourceRun original (n+1) before after

theorem aes_mixed_source_run_available [DecidableEq AesMixedCompilerKey] {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (n : Nat) (before after : AesMixedSourceState N)
    (run : AesMixedSourceRun original n before after)
    (available : AesMixedSourceAvailable original before)
    (hi : CurrentWffRegisteredCacheInvariant aesMixedCompilerRecipe
      aesMixedCompilerDeps before.2.2.2.2.1) :
    AesMixedSourceAvailable original after ∧
      CurrentWffRegisteredCacheInvariant aesMixedCompilerRecipe
        aesMixedCompilerDeps after.2.2.2.2.1 ∧
      before.2.2.2.2.1.1.2.2.2 ⊆ after.2.2.2.2.1.1.2.2.2 := by
  induction run with
  | zero => exact ⟨available,hi,Finset.Subset.refl _⟩
  | step n before middle after one tail ih =>
    obtain ⟨ma,mi,mf⟩ := aes_mixed_source_microstep_available original before middle available hi one
    obtain ⟨aa,ai,af⟩ := ih ma mi
    exact ⟨aa,ai,mf.trans af⟩

-- The only availability premise at the real entry is reservation of original
-- variables. Current heap/token/stack/cache-derived names require no oracle.
theorem aes_mixed_source_initial_run_available [DecidableEq AesMixedCompilerKey] {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (node : Fin N) (reserved : Finset String)
    (covered : ∀ id wire, original id = .variable wire → wire ∈ reserved)
    (n : Nat) (after : AesMixedSourceState N)
    (run : AesMixedSourceRun original n (aesMixedSourceInitial node reserved) after) :
    AesMixedSourceAvailable original after ∧
      CurrentWffRegisteredCacheInvariant aesMixedCompilerRecipe
        aesMixedCompilerDeps after.2.2.2.2.1 ∧
      reserved ⊆ after.2.2.2.2.1.1.2.2.2 := by
  exact aes_mixed_source_run_available original n _ after run
    (aes_mixed_source_initial_available original node reserved covered)
    (current_wff_registered_cache_initial _ _ reserved)

theorem aes_mixed_source_apply_gate_projection [DecidableEq AesMixedCompilerKey] {N : Nat} 
    (state : AesMixedSourceState N) (input : AesMixedCompilerInput)
    (index : Nat) (wire : String) (next : AesMixedSourceState N)
    (step : aesMixedSourceApplyGate input index state = some (wire,next)) :
    next.2.2.2.2.1 = (currentWffRegisteredCacheStep aesMixedCompilerRecipe
      (aesMixedCompilerEvent input) state.2.2.2.2.1).2 ∧
      next.2.2.2.2.2 = state.2.2.2.2.2++[input] := by
  cases hg : aesMixedSourceGate input index state.2.2.2.2.1 with
  | none => simp [aesMixedSourceApplyGate,hg] at step
  | some pair =>
    rcases pair with ⟨selected,program⟩
    simp only [aesMixedSourceApplyGate,hg,bind,Option.bind_some,pure,Option.some.injEq] at step
    obtain ⟨rfl,rfl⟩ := step
    unfold aesMixedSourceGate at hg
    cases hw : (currentWffRegisteredCacheStep aesMixedCompilerRecipe
        (aesMixedCompilerEvent input) state.2.2.2.2.1).1[index]? with
    | none => simp [hw] at hg
    | some found =>
      simp only [hw,Option.map_some,Option.some.injEq,Prod.mk.injEq] at hg
      exact ⟨hg.2.symm,rfl⟩

def AesMixedSourceProgramDelta [DecidableEq AesMixedCompilerKey] {N : Nat} 
    (before after : AesMixedSourceState N) : Prop :=
  (after.2.2.2.2.2 = before.2.2.2.2.2 ∧ after.2.2.2.2.1 = before.2.2.2.2.1) ∨
    ∃ input : AesMixedCompilerInput,
      after.2.2.2.2.2 = before.2.2.2.2.2++[input] ∧
      after.2.2.2.2.1 = (currentWffRegisteredCacheStep aesMixedCompilerRecipe
        (aesMixedCompilerEvent input) before.2.2.2.2.1).2 ∧
      aesMixedCompilerRecipe.1 (aesMixedCompilerEvent input).1 ⊆
        before.2.2.2.2.1.1.2.2.2

-- Actual event extraction and its Ready proof. Availability, proved reachable
-- separately, is the ONLY operational hypothesis; no supplied event/provider.
theorem aes_mixed_source_microstep_program_delta [DecidableEq AesMixedCompilerKey] {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (state next : AesMixedSourceState N)
    (available : AesMixedSourceAvailable original state)
    (step : aesMixedSourceMicroStep original state = some next) :
    AesMixedSourceProgramDelta state next := by
  cases hh : state.2.1 with
  | none =>
    cases ht : state.1 with
    | nil => simp [aesMixedSourceMicroStep,hh,ht] at step
    | cons task rest =>
      simp only [aesMixedSourceMicroStep,hh,ht] at step
      have step := Option.some.inj step
      subst next
      exact .inl ⟨rfl,rfl⟩
  | some token =>
    cases token with
    | constant value =>
      cases hg : aesMixedSourceApplyGate (.inl (.inl (.inl (.constant value)))) 0 state with
      | none => simp [aesMixedSourceMicroStep,hh,hg] at step
      | some pair =>
        rcases pair with ⟨wire,gateState⟩
        simp only [aesMixedSourceMicroStep,hh,hg,bind,Option.bind_some,pure] at step
        have step := Option.some.inj step
        subst next
        obtain ⟨hp,he⟩ := aes_mixed_source_apply_gate_projection state _ 0 wire gateState hg
        refine .inr ⟨.inl (.inl (.inl (.constant value))),he,hp,?_⟩
        simp [aesMixedCompilerRecipe,currentWffMixedRecipe,currentWffScalarLogicalRecipe,aesMixedCompilerEvent,currentWffMixedEvent,currentWffScalarLogicalRegisteredEvent,
          currentWffScalarRegisteredEvent,currentWffScalarInputs]
    | «variable» input =>
      simp only [aesMixedSourceMicroStep,hh] at step
      split at step
      · rename_i owner rest hs
        cases hg : aesMixedSourceApplyGate (.inl (.inl (.inl (.negative input)))) 0 state with
        | none => simp [hg] at step
        | some pair =>
          rcases pair with ⟨wire,gateState⟩
          simp only [hg,bind,Option.bind_some,pure] at step
          have step := Option.some.inj step
          subst next
          obtain ⟨hp,he⟩ := aes_mixed_source_apply_gate_projection state _ 0 wire gateState hg
          refine .inr ⟨.inl (.inl (.inl (.negative input))),he,hp,?_⟩
          simpa [aesMixedCompilerRecipe,currentWffMixedRecipe,currentWffScalarLogicalRecipe,aesMixedCompilerEvent,currentWffMixedEvent,currentWffScalarLogicalRegisteredEvent,
            currentWffScalarRegisteredEvent,currentWffScalarInputs] using available.2.2.2.1 input hh
      · have step := Option.some.inj step
        subst next
        exact .inl ⟨rfl,rfl⟩
    | rightParen owner =>
      simp only [aesMixedSourceMicroStep,hh] at step
      split at step
      · rename_i right code left rest hs
        cases hg : aesMixedSourceApplyGate (.inl (.inl (.inl (.binary code left right)))) 0 state with
        | none => simp [hg] at step
        | some pair =>
          rcases pair with ⟨wire,gateState⟩
          simp only [hg,bind,Option.bind_some,pure] at step
          have step := Option.some.inj step
          subst next
          obtain ⟨hp,he⟩ := aes_mixed_source_apply_gate_projection state _ 0 wire gateState hg
          refine .inr ⟨.inl (.inl (.inl (.binary code left right))),he,hp,?_⟩
          apply (aes_mixed_source_input_scope (.inl (.inl (.inl (.binary code left right))))).trans
          intro w hw
          simp only [aesMixedSourceInputNames,currentWffMixedSourceInputNames,currentWffSourceInputNames,currentWffScalarInputs,Finset.mem_insert,Finset.mem_singleton] at hw
          apply available.2.2.1 w
          rcases hw with rfl | rfl <;> simp [hs]
      · simp at step
    | marker owner =>
      cases hl : currentWffReadHeap original state.2.2.2.1 owner <;>
        try (solve | simp [aesMixedSourceMicroStep,hh,hl] at step)
      rename_i code index payload children
      cases hk : aesMixedMarkerInput code payload with
      | none => simp [aesMixedSourceMicroStep,hh,hl,hk] at step
      | some makeInput =>
        cases hp : currentWffStackPop children.length state.2.2.1 with
        | none => simp [aesMixedSourceMicroStep,hh,hl,hk,hp] at step
        | some pair =>
          rcases pair with ⟨inputs,remaining⟩
          simp only [aesMixedSourceMicroStep,hh,hl,hk,hp,bind,Option.bind_some] at step
          split at step
          · rename_i _ rest
            cases hg : aesMixedSourceApplyGate (makeInput inputs) index state with
            | none => simp [hg] at step
            | some pair =>
              rcases pair with ⟨wire,gateState⟩
              simp only [hg,Option.bind_some,pure] at step
              have step := Option.some.inj step
              subst next
              obtain ⟨hprogram,he⟩ := aes_mixed_source_apply_gate_projection state _ index wire gateState hg
              refine .inr ⟨makeInput inputs,he,hprogram,?_⟩
              apply (aes_mixed_source_input_scope (makeInput inputs)).trans
              intro w hw
              rw [aes_mixed_marker_input_names code payload makeInput hk inputs] at hw
              exact available.2.2.1 w
                (current_wff_stack_pop_name_origin _ _ _ _ hp w (List.mem_toFinset.mp hw))
          · simp at step
    | negative owner =>
      simp only [aesMixedSourceMicroStep,hh] at step
      have step := Option.some.inj step
      subst next
      exact .inl ⟨rfl,rfl⟩
    | leftParen =>
      simp only [aesMixedSourceMicroStep,hh] at step
      have step := Option.some.inj step
      subst next
      exact .inl ⟨rfl,rfl⟩
    | binary code =>
      simp only [aesMixedSourceMicroStep,hh] at step
      have step := Option.some.inj step
      subst next
      exact .inl ⟨rfl,rfl⟩

def AesMixedSourceProgramHistory [DecidableEq AesMixedCompilerKey] {N : Nat} 
    (reserved : Finset String) (state : AesMixedSourceState N) : Prop :=
  state.2.2.2.2.1 = (currentWffRegisteredCacheRun aesMixedCompilerRecipe
    (currentWffRegisteredCacheInitial reserved) (state.2.2.2.2.2.map aesMixedCompilerEvent)).2 ∧
  CurrentWffRegisteredCacheReady aesMixedCompilerRecipe
    (currentWffRegisteredCacheInitial reserved) (state.2.2.2.2.2.map aesMixedCompilerEvent)

theorem aes_mixed_source_initial_program_history [DecidableEq AesMixedCompilerKey] {N : Nat} 
    (node : Fin N) (reserved : Finset String) :
    AesMixedSourceProgramHistory reserved (aesMixedSourceInitial node reserved) := by
  exact ⟨rfl,trivial⟩

theorem aes_mixed_source_delta_program_history [DecidableEq AesMixedCompilerKey] {N : Nat} 
    (reserved : Finset String) (before after : AesMixedSourceState N)
    (history : AesMixedSourceProgramHistory reserved before)
    (delta : AesMixedSourceProgramDelta before after) :
    AesMixedSourceProgramHistory reserved after := by
  rcases delta with ⟨he,hp⟩ | ⟨input,he,hp,ready⟩
  · constructor
    · rw [hp,he]; exact history.1
    · rw [he]; exact history.2
  · have program : (currentWffRegisteredCacheRun aesMixedCompilerRecipe
        (currentWffRegisteredCacheInitial reserved) (after.2.2.2.2.2.map aesMixedCompilerEvent)).2 =
        (currentWffRegisteredCacheStep aesMixedCompilerRecipe
          (aesMixedCompilerEvent input) before.2.2.2.2.1).2 := by
      rw [he,List.map_append,List.map_singleton,current_wff_registered_run_append_state,← history.1]
      rfl
    refine ⟨hp.trans program.symm,?_⟩
    rw [he,List.map_append,List.map_singleton]
    apply (current_wff_registered_ready_append _ _ _ _).mpr
    refine ⟨history.2,?_⟩
    rw [← history.1]
    exact ⟨ready,trivial⟩

theorem aes_mixed_source_run_program_history [DecidableEq AesMixedCompilerKey] {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (reserved : Finset String) (n : Nat) (before after : AesMixedSourceState N)
    (run : AesMixedSourceRun original n before after)
    (available : AesMixedSourceAvailable original before)
    (hi : CurrentWffRegisteredCacheInvariant aesMixedCompilerRecipe
      aesMixedCompilerDeps before.2.2.2.2.1)
    (history : AesMixedSourceProgramHistory reserved before) :
    AesMixedSourceProgramHistory reserved after := by
  induction run with
  | zero => exact history
  | step n before middle after one tail ih =>
    have delta := aes_mixed_source_microstep_program_delta original before middle available one
    have mh := aes_mixed_source_delta_program_history reserved before middle history delta
    obtain ⟨ma,mi,_⟩ := aes_mixed_source_microstep_available original before middle available hi one
    exact ih ma mi mh

-- Ready and replay equality are conclusions of actual execution from the empty
-- compiler state. The caller supplies only the original variable reservation.
theorem aes_mixed_source_initial_run_program [DecidableEq AesMixedCompilerKey] {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (node : Fin N) (reserved : Finset String)
    (covered : ∀ id wire, original id = .variable wire → wire ∈ reserved)
    (n : Nat) (after : AesMixedSourceState N)
    (run : AesMixedSourceRun original n (aesMixedSourceInitial node reserved) after) :
    AesMixedSourceProgramHistory reserved after := by
  exact aes_mixed_source_run_program_history original reserved n _ after run
    (aes_mixed_source_initial_available original node reserved covered)
    (current_wff_registered_cache_initial _ _ reserved)
    (aes_mixed_source_initial_program_history node reserved)


-- Literal source interpretation on the SAME mixed key/cache; scalar and
-- logical equations use their accepted source truth functions, fallback uses
-- the literal reversed shifted sum and signed integer AND/nonzero branch.
def aesMixedSourceValues (assignment : String → Bool) : AesMixedCompilerKey → List Bool
  | .inl old => currentWffMixedSourceValues assignment old
  | .inr affine => aesAffineCompilerCacheRecipe.2.2 assignment affine

theorem aes_mixed_source_initial_run_joint_witness [DecidableEq AesMixedCompilerKey] {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (node : Fin N) (reserved : Finset String)
    (covered : ∀ id wire, original id = .variable wire → wire ∈ reserved)
    (n : Nat) (after : AesMixedSourceState N)
    (run : AesMixedSourceRun original n (aesMixedSourceInitial node reserved) after)
    (assignment : String → Bool) :
    let events := after.2.2.2.2.2.map aesMixedCompilerEvent
    let replay := currentWffRegisteredCacheRun aesMixedCompilerRecipe (currentWffRegisteredCacheInitial reserved) events
    AesMixedSourceAvailable original after ∧
      CurrentWffRegisteredCacheInvariant aesMixedCompilerRecipe aesMixedCompilerDeps after.2.2.2.2.1 ∧
      AesMixedSourceProgramHistory reserved after ∧
      (∀ outputs ∈ replay.1, ∀ wire ∈ outputs, wire ∈ after.2.2.2.2.1.2.1) ∧
      ∃ extended : String → Bool,
        (∀ wire ∈ reserved, extended wire = assignment wire) ∧
        (∀ outputs key, (outputs,key) ∈ after.2.2.2.2.1.1.1 →
          outputs.map extended = aesMixedSourceValues extended key) ∧
        List.Forall₂ (fun outputs request => outputs.map extended = aesMixedSourceValues extended request.2)
          replay.1 (currentWffRegisteredCacheRequests aesMixedCompilerRecipe (currentWffRegisteredCacheInitial reserved) events) ∧
        (∀ key outputs, after.2.2.2.2.1.1.2.1 key = some outputs →
          outputs.map extended = aesMixedSourceValues extended key) ∧
        ∀ key outputs, after.2.2.2.2.1.1.2.1 key = some outputs → ∀ selected : Nat,
          (outputs[selected]?).map extended = (aesMixedSourceValues extended key)[selected]? := by
  have history := aes_mixed_source_initial_run_program original node reserved covered n after run
  obtain ⟨available,invariant,_⟩ := aes_mixed_source_initial_run_available original node reserved covered n after run
  let events := after.2.2.2.2.2.map aesMixedCompilerEvent
  let replay := currentWffRegisteredCacheRun aesMixedCompilerRecipe (currentWffRegisteredCacheInitial reserved) events
  have faithful : ∀ event ∈ events, event.2.toFinset = aesMixedCompilerDeps event.1 := by
    intro event member
    obtain ⟨input,_,rfl⟩ := List.mem_map.mp member
    exact aes_mixed_compiler_event_faithful input
  have replayInvariant := current_wff_registered_cache_run_invariant aesMixedCompilerRecipe aesMixedCompilerDeps
    aes_mixed_compiler_deps_scope (currentWffRegisteredCacheInitial reserved) events
    (current_wff_registered_cache_initial _ _ reserved) faithful history.2
  obtain ⟨extended,frame,satisfied,requests,cached⟩ := current_wff_registered_cache_empty_joint_witness
    aesMixedCompilerRecipe aes_mixed_compiler_recipe_local reserved events history.2 assignment
  have semantics (value : String → Bool) (key : AesMixedCompilerKey) :
      aesMixedCompilerRecipe.2.2 value key = aesMixedSourceValues value key := by
    cases key with
    | inr affine => rfl
    | inl old =>
      cases old with
      | inl scalarLogical => rfl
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

theorem aes_affine_compiler_payload_code_injective : Function.Injective aesAffineCompilerPayloadCode := by
  exact Encodable.encode_injective

/-- The actual packed Python-value marker and the finite payload adapter agree
on the complete ordered key. This is data correspondence,not host identity. -/
theorem aes_mixed_actual_packet_decoder
    (masks constants : List Nat) (basis : List (Nat × Option Nat))
    (atoms : List (AesAffineFrozenKey × AesAffinePythonValue))
    (inputsIdentity : Nat) (outputIdentity : Nat → Nat) (wires : List String)
    (same : masks.length = constants.length) (width : basis.length = masks.length)
    (arity : wires.length = atoms.length) (index : Nat) (bound : index < masks.length) :
    (((aesAffinePythonPackedOutputs masks constants basis atoms inputsIdentity outputIdentity)[index]?).bind
      (fun marker => aesAffineCompilerMarkerView marker wires) =
      some (Int.ofNat index,aesAffineCompilerLookupKey (masks,constants,basis,wires))) ∧
    aesMixedMarkerInput 23 (aesAffineCompilerPayloadCode (masks,constants,basis)) =
      some (fun inputs => .inr (masks,constants,basis,inputs)) := by
  exact ⟨aes_affine_packed_compiler_marker_view masks constants basis atoms inputsIdentity
    outputIdentity wires same width arity index bound,
    aes_mixed_affine_marker_decode masks constants basis same width⟩

theorem aes_mixed_source_affine_microstep_full_block [DecidableEq AesMixedCompilerKey] {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (state : AesMixedSourceState N)
    (owner : Fin N) (index : Nat) (masks constants : List Nat)
    (basis : List (Nat × Option Nat)) (children : List (Fin N))
    (wires : List String) (rest : List (CurrentWffToken N))
    (held : state.2.1 = some (.marker owner))
    (read : currentWffReadHeap original state.2.2.2.1 owner =
      .marker 23 index (aesAffineCompilerPayloadCode (masks,constants,basis)) children)
    (stack : state.2.2.1 = wires.reverse.map .variable++(.leftParen::rest))
    (arity : wires.length = children.length)
    (same : masks.length = constants.length) (basisWidth : basis.length = masks.length)
    (invariant : CurrentWffRegisteredCacheInvariant aesMixedCompilerRecipe aesMixedCompilerDeps state.2.2.2.2.1)
    (sourceAvailable : AesMixedSourceAvailable original state) :
    let input : AesMixedCompilerInput := .inr (masks,constants,basis,wires)
    let result := currentWffRegisteredCacheStep aesMixedCompilerRecipe (aesMixedCompilerEvent input) state.2.2.2.2.1
    aesMixedSourceMicroStep original state = result.1[index]?.map (fun wire =>
      (state.1,some (.variable wire),rest,Function.update state.2.2.2.1 owner (some wire),
        result.2,state.2.2.2.2.2++[input])) ∧
      result.1.length = masks.length ∧
      CurrentWffRegisteredCacheInvariant aesMixedCompilerRecipe aesMixedCompilerDeps result.2 ∧
      (∀ wire ∈ result.1, wire ∈ result.2.2.1) ∧
      (∀ wire ∈ state.2.2.2.2.1.2.1, wire ∈ result.2.2.1) ∧
      state.2.2.2.2.1.1.2.2.2 ⊆ result.2.1.2.2.2 ∧
      (aesMixedSourceMicroStep original state = none ↔ masks.length ≤ index) := by
  have available : wires.toFinset ⊆ state.2.2.2.2.1.1.2.2.2 := by
    intro wire member
    apply sourceAvailable.2.2.1 wire
    rw [stack]
    simp only [List.mem_append,List.mem_map,List.mem_reverse]
    exact Or.inl ⟨wire,List.mem_toFinset.mp member,rfl⟩
  let input : AesMixedCompilerInput := .inr (masks,constants,basis,wires)
  let event := aesMixedCompilerEvent input
  let result := currentWffRegisteredCacheStep aesMixedCompilerRecipe event state.2.2.2.2.1
  have registered := current_wff_registered_cache_step_invariant aesMixedCompilerRecipe
    aesMixedCompilerDeps aes_mixed_compiler_deps_scope event state.2.2.2.2.1 invariant
    (aes_mixed_compiler_event_faithful input) available
  have block := current_wff_block_cache_step_invariant aesMixedCompilerRecipe
    (currentWffRegisteredCacheGuard state.2.2.2.2.1 event) event.1 state.2.2.2.2.1.1 invariant.1 available
  have projection := current_wff_registered_cache_step_projection aesMixedCompilerRecipe event state.2.2.2.2.1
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
  have execution : aesMixedSourceMicroStep original state = result.1[index]?.map (fun wire =>
      (state.1,some (.variable wire),rest,Function.update state.2.2.2.1 owner (some wire),
        result.2,state.2.2.2.2.2++[input])) := by
    simp only [aesMixedSourceMicroStep,held,read,
      aes_mixed_affine_marker_decode masks constants basis same basisWidth,stack,pop,bind,Option.bind_some,
      aesMixedSourceApplyGate,aesMixedSourceGate]
    cases result.1[index]? <;> rfl
  refine ⟨execution,width,registered.1,registered.2.1,registered.2.2,used,?_⟩
  rw [execution]
  exact Option.map_eq_none_iff.trans (by rw [List.getElem?_eq_none_iff,width])

end CryptoQUBO
