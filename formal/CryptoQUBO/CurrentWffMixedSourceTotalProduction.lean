module
public import CryptoQUBO.CurrentWffMixedSourceMachine
public import CryptoQUBO.CurrentWffSourceOriginalSemantics
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Proper operational domain of this mixed parser, not a truth/name provider.
-- Includes EVERY in-range selected fallback output, all signed masks/aliases,
-- arity0 and all logical19..22/index0 markers. The specialized18/23 branches
-- remain explicitly unimplemented, not claimed failures of the Python source.
def CurrentWffMixedSourceSupportedHeap {N : Nat} (original : Fin N → CurrentWffHeapShape N) : Prop :=
  ∀ node code index payload children, original node = .marker code index payload children →
    ∃ makeInput : List String → CurrentWffMixedInput,
      currentWffMixedMarkerInput code payload = some makeInput ∧
      ∀ wires : List String, wires.length = children.length →
        index < currentWffMixedRecipe.2.1 (currentWffMixedEvent (makeInput wires)).1

def CurrentWffMixedSourceTerminal {N : Nat} (state : CurrentWffMixedSourceState N) : Prop :=
  state.1 = [] ∧ state.2.1 = none ∧ ∃ wire, state.2.2.1 = [.variable wire]

theorem current_wff_mixed_source_apply_gate_registered {N : Nat}
    (input : CurrentWffMixedInput) (index : Nat) (state : CurrentWffMixedSourceState N)
    (hi : CurrentWffRegisteredCacheInvariant currentWffMixedRecipe currentWffMixedDeps state.2.2.2.2.1)
    (available : currentWffMixedSourceInputNames input ⊆ state.2.2.2.2.1.1.2.2.2)
    (inRange : index < currentWffMixedRecipe.2.1 (currentWffMixedEvent input).1) :
    ∃ (wire : String) (next : CurrentWffMixedSourceState N),
      currentWffMixedSourceApplyGate input index state = some (wire,next) ∧
      CurrentWffRegisteredCacheInvariant currentWffMixedRecipe currentWffMixedDeps next.2.2.2.2.1 ∧
      wire ∈ next.2.2.2.2.1.2.1 ∧
      state.2.2.2.2.1.1.2.2.2 ⊆ next.2.2.2.2.1.1.2.2.2 ∧
      next.2.2.2.2.2 = state.2.2.2.2.2++[input] := by
  let event := currentWffMixedEvent input
  let result := currentWffRegisteredCacheStep currentWffMixedRecipe event state.2.2.2.2.1
  have ready := (current_wff_mixed_source_input_scope input).trans available
  have registered := current_wff_registered_cache_step_invariant currentWffMixedRecipe currentWffMixedDeps
    current_wff_mixed_deps_scope event state.2.2.2.2.1 hi (current_wff_mixed_event_faithful input) ready
  have block := current_wff_block_cache_step_invariant currentWffMixedRecipe
    (currentWffRegisteredCacheGuard state.2.2.2.2.1 event) event.1 state.2.2.2.2.1.1 hi.1 ready
  have projection := current_wff_registered_cache_step_projection currentWffMixedRecipe event state.2.2.2.2.1
  have width : result.1.length = currentWffMixedRecipe.2.1 event.1 := by
    rw [projection.1]; exact block.2.2.1
  have valid : index < result.1.length := by rw [width]; exact inRange
  let wire := result.1[index]
  let next : CurrentWffMixedSourceState N :=
    (state.1,state.2.1,state.2.2.1,state.2.2.2.1,result.2,state.2.2.2.2.2++[input])
  have selected : result.1[index]? = some wire := List.getElem?_eq_getElem valid
  refine ⟨wire,next,?_,registered.1,registered.2.1 wire (List.mem_of_getElem? selected),?_,rfl⟩
  · change (result.1[index]?.map (fun w => (w,result.2)) >>= fun pair =>
      pure (pair.1,(state.1,state.2.1,state.2.2.1,state.2.2.2.1,pair.2,state.2.2.2.2.2++[input]))) = some (wire,next)
    simp only [selected,Option.map_some,bind,Option.bind_some,pure]
    rfl
  · rw [projection.2]; exact block.2.2.2

theorem current_wff_mixed_source_apply_gate_controls {N : Nat} 
    (input : CurrentWffMixedInput) (index : Nat)
    (before after : CurrentWffMixedSourceState N) (wire : String)
    (step : currentWffMixedSourceApplyGate input index before = some (wire,after)) :
    after.1 = before.1 ∧ after.2.1 = before.2.1 ∧
      after.2.2.1 = before.2.2.1 ∧ after.2.2.2.1 = before.2.2.2.1 := by
  cases hg : currentWffMixedSourceGate input index before.2.2.2.2.1 with
  | none => simp [currentWffMixedSourceApplyGate,hg] at step
  | some pair =>
    rcases pair with ⟨selected,program⟩
    simp only [currentWffMixedSourceApplyGate,hg,bind,Option.bind_some,pure] at step
    have eq := Prod.mk.inj (Option.some.inj step)
    rcases eq with ⟨_,eq⟩
    subst after
    exact ⟨rfl,rfl,rfl,rfl⟩

theorem current_wff_mixed_source_apply_gate_cached_output {N : Nat} 
    (input : CurrentWffMixedInput) (index : Nat)
    (before after : CurrentWffMixedSourceState N) (wire : String)
    (step : currentWffMixedSourceApplyGate input index before = some (wire,after)) :
    ∃ outputs, after.2.2.2.2.1.1.2.1 (currentWffMixedEvent input).1 = some outputs ∧
      outputs[index]? = some wire := by
  have projection := current_wff_mixed_source_apply_gate_projection before input index wire after step
  let result := currentWffRegisteredCacheStep currentWffMixedRecipe
    (currentWffMixedEvent input) before.2.2.2.2.1
  have selected : result.1[index]? = some wire := by
    cases hg : currentWffMixedSourceGate input index before.2.2.2.2.1 with
    | none => simp [currentWffMixedSourceApplyGate,hg] at step
    | some pair =>
      rcases pair with ⟨chosen,program⟩
      simp only [currentWffMixedSourceApplyGate,hg,bind,Option.bind_some,pure] at step
      have eq := (Prod.mk.inj (Option.some.inj step)).1
      unfold currentWffMixedSourceGate at hg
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
theorem current_wff_mixed_source_run_cache_frame {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (n : Nat) (before after : CurrentWffMixedSourceState N)
    (run : CurrentWffMixedSourceRun original n before after)
    (available : CurrentWffMixedSourceAvailable original before)
    (hi : CurrentWffRegisteredCacheInvariant currentWffMixedRecipe
      currentWffMixedDeps before.2.2.2.2.1) :
    ∀ key outputs, before.2.2.2.2.1.1.2.1 key = some outputs →
      after.2.2.2.2.1.1.2.1 key = some outputs := by
  induction run with
  | zero => exact fun _ _ found => found
  | step n before middle after one tail ih =>
    have delta := current_wff_mixed_source_microstep_program_delta original before middle available one
    obtain ⟨ma,mi,_⟩ := current_wff_mixed_source_microstep_available original before middle available hi one
    intro key outputs found
    apply ih ma mi key outputs
    rcases delta with same | ⟨input,_,program,_⟩
    · simpa only [same.2] using found
    · rw [program]
      exact (current_wff_registered_step_cache_frame _ _ _).2 key outputs found

-- A selected output of ANY actual gate remains that same selected cache value
-- after an entire actual suffix. This supplies ONE final constant/key lookup.
theorem current_wff_mixed_source_selected_output_final_cache {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (input : CurrentWffMixedInput) (index : Nat)
    (before gateState middle after : CurrentWffMixedSourceState N) (wire : String)
    (gate : currentWffMixedSourceApplyGate input index before = some (wire,gateState))
    (program : middle.2.2.2.2.1 = gateState.2.2.2.2.1)
    (n : Nat) (suffix : CurrentWffMixedSourceRun original n middle after)
    (available : CurrentWffMixedSourceAvailable original middle)
    (hi : CurrentWffRegisteredCacheInvariant currentWffMixedRecipe
      currentWffMixedDeps middle.2.2.2.2.1) :
    ∃ outputs, after.2.2.2.2.1.1.2.1 (currentWffMixedEvent input).1 = some outputs ∧
      outputs[index]? = some wire := by
  obtain ⟨outputs,cached,selected⟩ := current_wff_mixed_source_apply_gate_cached_output input index before gateState wire gate
  have mcached : middle.2.2.2.2.1.1.2.1 (currentWffMixedEvent input).1 = some outputs := by
    simpa only [program] using cached
  exact ⟨outputs,current_wff_mixed_source_run_cache_frame original n middle after suffix available hi _ _ mcached,selected⟩

-- ONE dictionary observation for all constant phases in a final state. The
-- zero/default branch is not used when the phase/suffix theorem applies.
def currentWffMixedSourceFinalConstants {N : Nat} 
    (state : CurrentWffMixedSourceState N) (value : Bool) : String :=
  (((state.2.2.2.2.1.1.2.1
    (currentWffMixedEvent (.inl (.inl (.constant value)))).1).getD [])[0]?).getD ""

theorem current_wff_mixed_source_constant_phase_final_lookup {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (before middle after : CurrentWffMixedSourceState N) (value : Bool)
    (held : before.2.1 = some (.constant value))
    (step : currentWffMixedSourceMicroStep original before = some middle)
    (n : Nat) (suffix : CurrentWffMixedSourceRun original n middle after)
    (available : CurrentWffMixedSourceAvailable original middle)
    (hi : CurrentWffRegisteredCacheInvariant currentWffMixedRecipe
      currentWffMixedDeps middle.2.2.2.2.1) :
    ∃ wire, middle.2.1 = some (.variable wire) ∧ currentWffMixedSourceFinalConstants after value = wire := by
  cases hg : currentWffMixedSourceApplyGate (.inl (.inl (.constant value))) 0 before with
  | none => simp [currentWffMixedSourceMicroStep,held,hg] at step
  | some pair =>
    rcases pair with ⟨wire,gateState⟩
    simp only [currentWffMixedSourceMicroStep,held,hg,bind,Option.bind_some,pure] at step
    have eq := Option.some.inj step
    subst middle
    obtain ⟨outputs,cached,selected⟩ := current_wff_mixed_source_selected_output_final_cache
      original (.inl (.inl (.constant value))) 0 before gateState
        (gateState.1,some (.variable wire),gateState.2.2.1,gateState.2.2.2.1,gateState.2.2.2.2.1,gateState.2.2.2.2.2)
        after wire hg rfl n suffix available hi
    refine ⟨wire,rfl,?_⟩
    simp only [currentWffMixedSourceFinalConstants,cached,Option.getD_some,selected]
theorem current_wff_mixed_source_fetch {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (state : CurrentWffMixedSourceState N) (task : CurrentWffTokenTask N)
    (rest : List (CurrentWffTokenTask N))
    (held : state.2.1 = none) (tasks : state.1 = task::rest) :
    let plan := currentWffTokenPlan (currentWffReadHeap original state.2.2.2.1) task
    currentWffMixedSourceMicroStep original state =
      some (plan.2++rest,some plan.1,(state).2.2.1,(state).2.2.2.1,(state).2.2.2.2.1,(state).2.2.2.2.2) := by
  simp [currentWffMixedSourceMicroStep,held,tasks]
  rfl

-- Cache evidence uses the actual final registered key and arbitrary selected output index.
def CurrentWffMixedSourceCacheOutput {N : Nat} 
    (final : CurrentWffMixedSourceState N)
    (input : CurrentWffMixedInput) (index : Nat) (wire : String) : Prop :=
  ∃ outputs, final.2.2.2.2.1.1.2.1 (currentWffMixedEvent input).1 = some outputs ∧
    outputs[index]? = some wire

-- Compositional source bridge: same shared-heap jobs as ObjectRun, with EVERY
-- actual operand/output justified by its final source cache key. This relation
-- is not yet claimed to follow from an arbitrary operational or ObjectRun trace.
inductive CurrentWffMixedSourceCacheRun {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (final : CurrentWffMixedSourceState N) :
    CurrentWffObjectJob N → (Fin N → Option String) → List String → (Fin N → Option String) → Prop where
  | cached : ∀ (node : Fin N) (heap : Fin N → Option String) (wire : String)
      (_hit : heap node = some wire),
      CurrentWffMixedSourceCacheRun original final (.node node) heap [wire] heap
  | variable : ∀ (node : Fin N) (heap : Fin N → Option String) (wire : String)
      (_shape : original node = .variable wire),
      CurrentWffMixedSourceCacheRun original final (.node node) heap [wire] heap
  | constant : ∀ (node : Fin N) (heap : Fin N → Option String) (value : Bool) (wire : String)
      (_shape : original node = .constant value)
      (_selected : CurrentWffMixedSourceCacheOutput final (.inl (.inl (.constant value))) 0 wire),
      CurrentWffMixedSourceCacheRun original final (.node node) heap [wire] heap
  | negative : ∀ (node child : Fin N) (before middle : Fin N → Option String) (input wire : String)
      (_shape : original node = .negative child)
      (_child : CurrentWffMixedSourceCacheRun original final (.node child) before [input] middle)
      (_selected : CurrentWffMixedSourceCacheOutput final (.inl (.inl (.negative input))) 0 wire),
      CurrentWffMixedSourceCacheRun original final (.node node) before [wire]
        (Function.update middle node (some wire))
  | binary : ∀ (node left right : Fin N) (code : Fin 16)
      (before middle after : Fin N → Option String) (a b wire : String)
      (_shape : original node = .binary code left right)
      (_left : CurrentWffMixedSourceCacheRun original final (.node left) before [a] middle)
      (_right : CurrentWffMixedSourceCacheRun original final (.node right) middle [b] after)
      (_selected : CurrentWffMixedSourceCacheOutput final (.inl (.inl (.binary code a b))) 0 wire),
      CurrentWffMixedSourceCacheRun original final (.node node) before [wire]
        (Function.update after node (some wire))
  | marker : ∀ (node : Fin N) (code index payload : Nat)
      (makeInput : List String → CurrentWffMixedInput) (children : List (Fin N))
      (before after : Fin N → Option String) (inputs : List String) (wire : String)
      (_shape : original node = .marker code index payload children)
      (_tag : currentWffMixedMarkerInput code payload = some makeInput)
      (_children : CurrentWffMixedSourceCacheRun original final (.children children) before inputs after)
      (_selected : CurrentWffMixedSourceCacheOutput final (makeInput inputs) index wire),
      CurrentWffMixedSourceCacheRun original final (.node node) before [wire]
        (Function.update after node (some wire))
  | nil : ∀ (heap : Fin N → Option String),
      CurrentWffMixedSourceCacheRun original final (.children []) heap [] heap
  | cons : ∀ (node : Fin N) (nodes : List (Fin N)) (before middle after : Fin N → Option String)
      (wire : String) (wires : List String)
      (_head : CurrentWffMixedSourceCacheRun original final (.node node) before [wire] middle)
      (_tail : CurrentWffMixedSourceCacheRun original final (.children nodes) middle wires after),
      CurrentWffMixedSourceCacheRun original final (.children (node::nodes)) before (wire::wires) after


-- Exact old lookup preservation is the existing operational cache frame. This
-- transports the complete source certificate to ONE later cache, not new names.
theorem current_wff_mixed_source_cache_run_mono {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (before final : CurrentWffMixedSourceState N)
    (frame : ∀ key outputs, before.2.2.2.2.1.1.2.1 key = some outputs →
      final.2.2.2.2.1.1.2.1 key = some outputs)
    (job : CurrentWffObjectJob N) (initial result : Fin N → Option String) (wires : List String)
    (run : CurrentWffMixedSourceCacheRun original before job initial wires result) :
    CurrentWffMixedSourceCacheRun original final job initial wires result := by
  have selected : ∀ input index wire, CurrentWffMixedSourceCacheOutput before input index wire → CurrentWffMixedSourceCacheOutput final input index wire := by
    intro input index wire found
    obtain ⟨outputs,cached,indexed⟩ := found
    exact ⟨outputs,frame _ _ cached,indexed⟩
  induction run with
  | cached node heap wire hit => exact .cached node heap wire hit
  | «variable» node heap wire shape => exact .variable node heap wire shape
  | constant node heap value wire shape output => exact .constant node heap value wire shape (selected _ _ _ output)
  | negative node child initial middle input wire shape childRun output ih =>
    exact .negative node child initial middle input wire shape ih (selected _ _ _ output)
  | binary node left right code initial middle result a b wire shape leftRun rightRun output ihl ihr =>
    exact .binary node left right code initial middle result a b wire shape ihl ihr (selected _ _ _ output)
  | marker node code index payload makeInput children initial result inputs wire shape tag childRun output ih =>
    exact .marker node code index payload makeInput children initial result inputs wire shape tag ih (selected _ _ _ output)
  | nil heap => exact .nil heap
  | cons node nodes initial middle result wire wires headRun tailRun ihh iht =>
    exact .cons node nodes initial middle result wire wires ihh iht

theorem current_wff_mixed_source_run_append {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (a b : Nat) (before middle after : CurrentWffMixedSourceState N)
    (first : CurrentWffMixedSourceRun original a before middle)
    (second : CurrentWffMixedSourceRun original b middle after) :
    CurrentWffMixedSourceRun original (a+b) before after := by
  induction first with
  | zero => simpa only [Nat.zero_add] using second
  | step n before during middle one tail ih =>
    simpa only [Nat.add_assoc,Nat.add_comm,Nat.add_left_comm] using
      CurrentWffMixedSourceRun.step (original:=original) (n+b) before during after one (ih second)

-- Result names are observed in ONE output state: original variable, final
-- constant dictionary, or the object's actual cleared slot. No arbitrary names.
def CurrentWffMixedSourceResult {N : Nat} 
    (state : CurrentWffMixedSourceState N) (node : Fin N)
    (tree : CurrentWffStackTree N) (wire : String) : Prop :=
  match tree with
  | .variable name => wire = name
  | .constant value => ∃ outputs,
      state.2.2.2.2.1.1.2.1
        (currentWffMixedEvent (.inl (.inl (.constant value)))).1 = some outputs ∧
      outputs[0]? = some wire
  | _ => state.2.2.2.1 node = some wire

-- Presence is explicit, so a default empty dictionary value cannot masquerade
-- as a produced constant. Both cache and completed-object frames are reused.
theorem current_wff_mixed_source_result_persists {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (n : Nat) (before after : CurrentWffMixedSourceState N)
    (run : CurrentWffMixedSourceRun original n before after)
    (job : CurrentWffObjectJob N) (trees : List (CurrentWffStackTree N))
    (log : List (Fin N × Option String))
    (objects : CurrentWffObjectRun original job before.2.2.2.1 trees after.2.2.2.1 log)
    (available : CurrentWffMixedSourceAvailable original before)
    (hi : CurrentWffRegisteredCacheInvariant currentWffMixedRecipe
      currentWffMixedDeps before.2.2.2.2.1)
    (node : Fin N) (tree : CurrentWffStackTree N) (wire : String)
    (result : CurrentWffMixedSourceResult before node tree wire) :
    CurrentWffMixedSourceResult after node tree wire := by
  cases tree with
  | «variable» name => exact result
  | constant value =>
    obtain ⟨outputs,cached,selected⟩ := result
    exact ⟨outputs,current_wff_mixed_source_run_cache_frame original n before after run
      available hi _ _ cached,selected⟩
  | negative owner child =>
    exact current_wff_object_run_preserves_completed original job _ _ trees log objects node wire result
  | binary owner code left right =>
    exact current_wff_object_run_preserves_completed original job _ _ trees log objects node wire result
  | marker owner children =>
    exact current_wff_object_run_preserves_completed original job _ _ trees log objects node wire result

theorem current_wff_mixed_source_result_constant_lookup {N : Nat} 
    (state : CurrentWffMixedSourceState N) (node : Fin N) (value : Bool) (wire : String)
    (result : CurrentWffMixedSourceResult state node (.constant value) wire) :
    currentWffMixedSourceFinalConstants state value = wire := by
  obtain ⟨outputs,cached,selected⟩ := result
  simp only [currentWffMixedSourceFinalConstants,cached,Option.getD_some,selected]

-- Produce stops before feeding a final nonnegative VAR. A negative expression
-- instead consumes its child's held VAR into its own final stack slot. This
-- continuation-sensitive boundary records both actual source cases exactly.
def CurrentWffMixedSourceProduced {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (node : Fin N) (rest : List (CurrentWffTokenTask N))
    (before after : CurrentWffMixedSourceState N) (tree : CurrentWffStackTree N)
    (wire : String) (log : List (Fin N × Option String)) : Prop :=
  (∃ n, CurrentWffMixedSourceRun original n before after) ∧
  CurrentWffObjectRun original (.node node) before.2.2.2.1 [tree] after.2.2.2.1 log ∧
  after.1 = rest ∧
  after.2.1 = (if currentWffStackTreeNegative tree then none else some (.variable wire)) ∧
  after.2.2.1 = (if currentWffStackTreeNegative tree then .variable wire::before.2.2.1 else before.2.2.1) ∧
  CurrentWffMixedSourceResult after node tree wire ∧
  CurrentWffMixedSourceCacheRun original after (.node node) before.2.2.2.1 [wire] after.2.2.2.1

-- Finishing a produced subtree in a plain context makes no cache or heap edit.
-- No name/truth provider is supplied: the wire was returned by the actual run.
theorem current_wff_mixed_source_produced_finish {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (node : Fin N) (rest : List (CurrentWffTokenTask N))
    (before after : CurrentWffMixedSourceState N) (tree : CurrentWffStackTree N)
    (wire : String) (log : List (Fin N × Option String))
    (produced : CurrentWffMixedSourceProduced original node rest before after tree wire log)
    (plain : currentWffStackTopNot before.2.2.1 = false) :
    ∃ final n, CurrentWffMixedSourceRun original n before final ∧
      CurrentWffObjectRun original (.node node) before.2.2.2.1 [tree] final.2.2.2.1 log ∧
      final.1 = rest ∧ final.2.1 = none ∧ final.2.2.1 = .variable wire::before.2.2.1 ∧
      CurrentWffMixedSourceResult final node tree wire ∧
      CurrentWffMixedSourceCacheRun original final (.node node) before.2.2.2.1 [wire] final.2.2.2.1 := by
  obtain ⟨⟨n,run⟩,objects,tasks,held,stack,_result,certificate⟩ := produced
  cases hn : currentWffStackTreeNegative tree with
  | true =>
    simp [hn] at held stack
    exact ⟨after,n,run,objects,tasks,held,stack,_result,certificate⟩
  | false =>
    simp [hn] at held stack
    let final : CurrentWffMixedSourceState N :=
      (after.1,none,.variable wire::after.2.2.1,after.2.2.2.1,after.2.2.2.2.1,after.2.2.2.2.2)
    have step : currentWffMixedSourceMicroStep original after = some final := by
      have top : currentWffStackTopNot after.2.2.1 = false := by simpa only [stack] using plain
      cases hs : after.2.2.1 with
      | nil => simp [currentWffMixedSourceMicroStep,held,hs,final]
      | cons token tail =>
        cases token <;> simp [currentWffStackTopNot,hs] at top <;>
          simp [currentWffMixedSourceMicroStep,held,hs,final]
    exact ⟨final,n+1,current_wff_mixed_source_run_append original n 1 before after final run
      (.step 0 after final final step (.zero final)),objects,tasks,rfl,by simp only [final,stack],
      by simpa only [CurrentWffMixedSourceResult,final] using _result,
      current_wff_mixed_source_cache_run_mono original after final (fun _ _ hit => hit) _ _ _ _ certificate⟩

-- A current compiled cut or an original variable produces exactly its actual
-- read wire. Neither case clears the object or resumes a pending continuation.
theorem current_wff_mixed_source_produce_variable {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (node : Fin N) (rest : List (CurrentWffTokenTask N))
    (before : CurrentWffMixedSourceState N) (wire : String)
    (held : before.2.1 = none) (tasks : before.1 = .expression node::rest)
    (read : currentWffReadHeap original before.2.2.2.1 node = .variable wire) :
    ∃ after, CurrentWffMixedSourceProduced original node rest before after (.variable wire) wire [] := by
  let after : CurrentWffMixedSourceState N :=
    (rest,some (.variable wire),before.2.2.1,before.2.2.2.1,before.2.2.2.2.1,before.2.2.2.2.2)
  have step : currentWffMixedSourceMicroStep original before = some after := by
    rw [current_wff_mixed_source_fetch original before (.expression node) rest held tasks]
    simp only [currentWffTokenPlan,read,List.nil_append]
    rfl
  have objects : CurrentWffObjectRun original (.node node) before.2.2.2.1
      [.variable wire] before.2.2.2.1 [] := by
    cases hit : before.2.2.2.1 node with
    | none => exact .variable node _ wire hit (by simpa [currentWffReadHeap,hit] using read)
    | some name =>
      have eq : name = wire := by simpa [currentWffReadHeap,hit] using read
      subst name
      exact .cached node _ wire hit
  refine ⟨after,⟨1,.step 0 before after after step (.zero after)⟩,objects,rfl,rfl,rfl,rfl,?_⟩
  cases hit : before.2.2.2.1 node with
  | none => exact .variable node _ wire (by simpa [currentWffReadHeap,hit] using read)
  | some name =>
    have eq : name = wire := by simpa [currentWffReadHeap,hit] using read
    subst name
    exact .cached node _ wire hit

theorem current_wff_mixed_source_produce_constant {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (node : Fin N) (rest : List (CurrentWffTokenTask N))
    (before : CurrentWffMixedSourceState N) (value : Bool)
    (held : before.2.1 = none) (tasks : before.1 = .expression node::rest)
    (read : currentWffReadHeap original before.2.2.2.1 node = .constant value)
    (available : CurrentWffMixedSourceAvailable original before)
    (hi : CurrentWffRegisteredCacheInvariant currentWffMixedRecipe
      currentWffMixedDeps before.2.2.2.2.1) :
    ∃ after wire, CurrentWffMixedSourceProduced original node rest before after (.constant value) wire [] := by
  let fetched : CurrentWffMixedSourceState N :=
    (rest,some (.constant value),before.2.2.1,before.2.2.2.1,before.2.2.2.2.1,before.2.2.2.2.2)
  have fetch : currentWffMixedSourceMicroStep original before = some fetched := by
    rw [current_wff_mixed_source_fetch original before (.expression node) rest held tasks]
    simp only [currentWffTokenPlan,read,List.nil_append]
    rfl
  obtain ⟨fa,fi,_⟩ := current_wff_mixed_source_microstep_available original before fetched available hi fetch
  have covered : currentWffMixedSourceInputNames (.inl (.inl (.constant value))) ⊆
      fetched.2.2.2.2.1.1.2.2.2 := by simp [currentWffMixedSourceInputNames,currentWffSourceInputNames,currentWffScalarInputs]
  obtain ⟨wire,gateState,gate,_,_,_,_⟩ := current_wff_mixed_source_apply_gate_registered
    (.inl (.inl (.constant value))) 0 fetched fi covered (by change 0 < 1; decide)
  let after : CurrentWffMixedSourceState N :=
    (gateState.1,some (.variable wire),gateState.2.2.1,gateState.2.2.2.1,gateState.2.2.2.2.1,gateState.2.2.2.2.2)
  have close : currentWffMixedSourceMicroStep original fetched = some after := by
    simp [currentWffMixedSourceMicroStep,fetched,gate,after]
  have frame := current_wff_mixed_source_apply_gate_controls _ 0 fetched gateState wire gate
  have miss : before.2.2.2.1 node = none := by
    cases hit : before.2.2.2.1 node with
    | none => rfl
    | some name => simp [currentWffReadHeap,hit] at read
  have shape : original node = .constant value := by simpa [currentWffReadHeap,miss] using read
  refine ⟨after,wire,⟨2,.step 1 before fetched after fetch (.step 0 fetched after after close (.zero after))⟩,?_,?_,rfl,?_,?_⟩
  · simpa only [after,frame.2.2.2] using
      (CurrentWffObjectRun.constant (original:=original) node before.2.2.2.1 value miss shape)
  · exact frame.1
  · exact frame.2.2.1
  · obtain ⟨outputs,cached,selected⟩ := current_wff_mixed_source_apply_gate_cached_output
      (.inl (.inl (.constant value))) 0 fetched gateState wire gate
    refine ⟨⟨outputs,cached,selected⟩,?_⟩
    have cert : CurrentWffMixedSourceCacheRun original after (.node node)
        before.2.2.2.1 [wire] before.2.2.2.1 :=
      .constant node before.2.2.2.1 value wire shape ⟨outputs,cached,selected⟩
    simpa only [after,frame.2.2.2] using cert

def currentWffMixedSourceNegativeChild {N : Nat} 
    (before : CurrentWffMixedSourceState N) (node child : Fin N)
    (rest : List (CurrentWffTokenTask N)) : CurrentWffMixedSourceState N :=
  (.expression child::rest,none,.negative node::before.2.2.1,before.2.2.2.1,before.2.2.2.2.1,before.2.2.2.2.2)

theorem current_wff_mixed_source_negative_prefix {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (node child : Fin N) (rest : List (CurrentWffTokenTask N))
    (before : CurrentWffMixedSourceState N)
    (held : before.2.1 = none) (tasks : before.1 = .expression node::rest)
    (read : currentWffReadHeap original before.2.2.2.1 node = .negative child) :
    CurrentWffMixedSourceRun original 2 before (currentWffMixedSourceNegativeChild before node child rest) := by
  let fetched : CurrentWffMixedSourceState N :=
    (.expression child::rest,some (.negative node),before.2.2.1,before.2.2.2.1,before.2.2.2.2.1,before.2.2.2.2.2)
  have fetch : currentWffMixedSourceMicroStep original before = some fetched := by
    rw [current_wff_mixed_source_fetch original before (.expression node) rest held tasks]
    simp only [currentWffTokenPlan,read,List.cons_append,List.nil_append]
    rfl
  have push : currentWffMixedSourceMicroStep original fetched =
      some (currentWffMixedSourceNegativeChild before node child rest) := rfl
  exact .step 1 before fetched _ fetch (.step 0 fetched _ _ push (.zero _))

-- This is the induction step for a negative object. Its recursive premise is
-- an ACTUAL child production, not an assumed correct output/name provider.
-- Rank ownership proves the closing heap slot is still none, rather than
-- adding that observation as a premise of source execution.
theorem current_wff_mixed_source_produce_negative_of_child {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (original node) → rank child < rank node)
    (safe : CurrentWffHeapNoDoubleNot original)
    (node child : Fin N) (rest : List (CurrentWffTokenTask N))
    (before during : CurrentWffMixedSourceState N) (tree : CurrentWffStackTree N)
    (input : String) (log : List (Fin N × Option String))
    (held : before.2.1 = none) (tasks : before.1 = .expression node::rest)
    (read : currentWffReadHeap original before.2.2.2.1 node = .negative child)
    (available : CurrentWffMixedSourceAvailable original before)
    (hi : CurrentWffRegisteredCacheInvariant currentWffMixedRecipe
      currentWffMixedDeps before.2.2.2.2.1)
    (produced : CurrentWffMixedSourceProduced original child rest
      (currentWffMixedSourceNegativeChild before node child rest) during tree input log) :
    during.2.2.2.1 node = none ∧
    ∃ after wire, CurrentWffMixedSourceProduced original node rest before after
      (.negative node tree) wire (log++[(node,none)]) := by
  have miss : before.2.2.2.1 node = none := by
    cases hit : before.2.2.2.1 node with
    | none => rfl
    | some wire => simp [currentWffReadHeap,hit] at read
  have shape : original node = .negative child := by simpa [currentWffReadHeap,miss] using read
  have enterRun := current_wff_mixed_source_negative_prefix original node child rest before held tasks read
  obtain ⟨⟨n,run⟩,objects,dt,dh,ds,_result,childCertificate⟩ := produced
  have flat : currentWffStackTreeNegative tree = false := by
    cases ht : currentWffStackTreeNegative tree with
    | false => rfl
    | true =>
      obtain ⟨grandchild,hg⟩ := current_wff_object_negative_origin original child _ _ tree log objects ht
      exact False.elim (safe node child shape grandchild hg)
  simp only [flat,Bool.false_eq_true,ite_false] at dh ds
  have frame := current_wff_object_run_rank_frame original rank acyclic _ _ _ _ _ objects node
    (by intro x hx
        simp only [currentWffObjectJobRoots,List.mem_singleton] at hx
        subst x
        exact acyclic node child (by simp [shape,currentWffHeapChildren]))
  have closing : during.2.2.2.1 node = none := frame.trans miss
  have start := current_wff_mixed_source_run_append original 2 n before _ during enterRun run
  obtain ⟨da,di,_⟩ := current_wff_mixed_source_run_available original (2+n) before during start available hi
  have covered : currentWffMixedSourceInputNames (.inl (.inl (.negative input))) ⊆
      during.2.2.2.2.1.1.2.2.2 := by
    simpa [currentWffMixedSourceInputNames,currentWffSourceInputNames,currentWffScalarInputs] using da.2.2.2.1 input dh
  obtain ⟨wire,gateState,gate,_,_,_,_⟩ := current_wff_mixed_source_apply_gate_registered
    (.inl (.inl (.negative input))) 0 during di covered (by change 0 < 1; decide)
  let after : CurrentWffMixedSourceState N :=
    (gateState.1,none,.variable wire::before.2.2.1,Function.update during.2.2.2.1 node (some wire),
      gateState.2.2.2.2.1,gateState.2.2.2.2.2)
  have close : currentWffMixedSourceMicroStep original during = some after := by
    simp [currentWffMixedSourceMicroStep,dh,ds,currentWffMixedSourceNegativeChild,gate,after]
  have controls := current_wff_mixed_source_apply_gate_controls _ 0 during gateState wire gate
  refine ⟨closing,after,wire,⟨2+n+1,current_wff_mixed_source_run_append original (2+n) 1
    before during after start (.step 0 during after after close (.zero after))⟩,?_,?_,rfl,rfl,?_⟩
  · simpa only [after,currentWffMixedSourceNegativeChild,closing] using
      (CurrentWffObjectRun.negative node child before.2.2.2.1 during.2.2.2.1 tree log wire miss shape objects)
  · exact controls.1.trans dt
  · refine ⟨by simp [CurrentWffMixedSourceResult,after],?_⟩
    have suffixRun : CurrentWffMixedSourceRun original 1 during after :=
      .step 0 during after after close (.zero after)
    have lifted := current_wff_mixed_source_cache_run_mono original during after
      (current_wff_mixed_source_run_cache_frame original 1 during after suffixRun da di)
      _ _ _ _ childCertificate
    obtain ⟨outputs,cached,selected⟩ := current_wff_mixed_source_apply_gate_cached_output
      (.inl (.inl (.negative input))) 0 during gateState wire gate
    exact .negative node child before.2.2.2.1 during.2.2.2.1 input wire shape lifted ⟨outputs,cached,selected⟩

-- Completed is the recursive child boundary used inside delimiters/opcodes.
def CurrentWffMixedSourceCompleted {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (node : Fin N) (rest : List (CurrentWffTokenTask N))
    (before after : CurrentWffMixedSourceState N) (tree : CurrentWffStackTree N)
    (wire : String) (log : List (Fin N × Option String)) : Prop :=
  (∃ n, CurrentWffMixedSourceRun original n before after) ∧
  CurrentWffObjectRun original (.node node) before.2.2.2.1 [tree] after.2.2.2.1 log ∧
  after.1 = rest ∧ after.2.1 = none ∧ after.2.2.1 = .variable wire::before.2.2.1 ∧
  CurrentWffMixedSourceResult after node tree wire ∧
  CurrentWffMixedSourceCacheRun original after (.node node) before.2.2.2.1 [wire] after.2.2.2.1

theorem current_wff_mixed_source_produced_complete {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (node : Fin N) (rest : List (CurrentWffTokenTask N))
    (before after : CurrentWffMixedSourceState N) (tree : CurrentWffStackTree N)
    (wire : String) (log : List (Fin N × Option String))
    (produced : CurrentWffMixedSourceProduced original node rest before after tree wire log)
    (plain : currentWffStackTopNot before.2.2.1 = false) :
    ∃ final, CurrentWffMixedSourceCompleted original node rest before final tree wire log := by
  obtain ⟨final,n,run,objects,tasks,held,stack,result,certificate⟩ :=
    current_wff_mixed_source_produced_finish original node rest before after tree wire log produced plain
  exact ⟨final,⟨n,run⟩,objects,tasks,held,stack,result,certificate⟩

def currentWffMixedSourceBinaryLeft {N : Nat} 
    (before : CurrentWffMixedSourceState N) (node : Fin N) (code : Fin 16)
    (left right : Fin N) (rest : List (CurrentWffTokenTask N)) : CurrentWffMixedSourceState N :=
  (.expression left::.emit (.binary code)::.expression right::.emit (.rightParen node)::rest,
    none,.leftParen::before.2.2.1,before.2.2.2.1,before.2.2.2.2.1,before.2.2.2.2.2)

def currentWffMixedSourceBinaryRight {N : Nat} 
    (leftDone : CurrentWffMixedSourceState N) (node : Fin N) (code : Fin 16)
    (right : Fin N) (rest : List (CurrentWffTokenTask N)) : CurrentWffMixedSourceState N :=
  (.expression right::.emit (.rightParen node)::rest,none,.binary code::leftDone.2.2.1,
    leftDone.2.2.2.1,leftDone.2.2.2.2.1,leftDone.2.2.2.2.2)

theorem current_wff_mixed_source_binary_left_prefix {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (node : Fin N) (code : Fin 16) (left right : Fin N) (rest : List (CurrentWffTokenTask N))
    (before : CurrentWffMixedSourceState N)
    (held : before.2.1 = none) (tasks : before.1 = .expression node::rest)
    (read : currentWffReadHeap original before.2.2.2.1 node = .binary code left right) :
    CurrentWffMixedSourceRun original 2 before
      (currentWffMixedSourceBinaryLeft before node code left right rest) := by
  let fetched : CurrentWffMixedSourceState N :=
    (.expression left::.emit (.binary code)::.expression right::.emit (.rightParen node)::rest,
      some .leftParen,before.2.2.1,before.2.2.2.1,before.2.2.2.2.1,before.2.2.2.2.2)
  have fetch : currentWffMixedSourceMicroStep original before = some fetched := by
    rw [current_wff_mixed_source_fetch original before (.expression node) rest held tasks]
    simp only [currentWffTokenPlan,read,List.cons_append,List.nil_append]
    rfl
  have push : currentWffMixedSourceMicroStep original fetched =
      some (currentWffMixedSourceBinaryLeft before node code left right rest) := rfl
  exact .step 1 before fetched _ fetch (.step 0 fetched _ _ push (.zero _))

theorem current_wff_mixed_source_binary_right_prefix {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (node : Fin N) (code : Fin 16) (right : Fin N) (rest : List (CurrentWffTokenTask N))
    (leftDone : CurrentWffMixedSourceState N)
    (held : leftDone.2.1 = none)
    (tasks : leftDone.1 = .emit (.binary code)::.expression right::.emit (.rightParen node)::rest) :
    CurrentWffMixedSourceRun original 2 leftDone
      (currentWffMixedSourceBinaryRight leftDone node code right rest) := by
  let fetched : CurrentWffMixedSourceState N :=
    (.expression right::.emit (.rightParen node)::rest,some (.binary code),leftDone.2.2.1,
      leftDone.2.2.2.1,leftDone.2.2.2.2.1,leftDone.2.2.2.2.2)
  have fetch : currentWffMixedSourceMicroStep original leftDone = some fetched := by
    rw [current_wff_mixed_source_fetch original leftDone (.emit (.binary code)) _ held tasks]
    simp only [currentWffTokenPlan,List.nil_append]
    rfl
  have push : currentWffMixedSourceMicroStep original fetched =
      some (currentWffMixedSourceBinaryRight leftDone node code right rest) := rfl
  exact .step 1 leftDone fetched _ fetch (.step 0 fetched _ _ push (.zero _))

-- Both recursive contracts contain their ACTUAL executions and ObjectRuns.
-- Their witnesses will be supplied by rank induction, not semantic providers.
theorem current_wff_mixed_source_produce_binary_of_children {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (original node) → rank child < rank node)
    (node : Fin N) (code : Fin 16) (left right : Fin N) (rest : List (CurrentWffTokenTask N))
    (before leftDone rightDone : CurrentWffMixedSourceState N)
    (a b : CurrentWffStackTree N) (lw rw : String) (la lb : List (Fin N × Option String))
    (held : before.2.1 = none) (tasks : before.1 = .expression node::rest)
    (read : currentWffReadHeap original before.2.2.2.1 node = .binary code left right)
    (available : CurrentWffMixedSourceAvailable original before)
    (hi : CurrentWffRegisteredCacheInvariant currentWffMixedRecipe
      currentWffMixedDeps before.2.2.2.2.1)
    (leftRun : CurrentWffMixedSourceCompleted original left
      (.emit (.binary code)::.expression right::.emit (.rightParen node)::rest)
      (currentWffMixedSourceBinaryLeft before node code left right rest) leftDone a lw la)
    (rightRun : CurrentWffMixedSourceCompleted original right (.emit (.rightParen node)::rest)
      (currentWffMixedSourceBinaryRight leftDone node code right rest) rightDone b rw lb) :
    rightDone.2.2.2.1 node = none ∧
    ∃ after wire, CurrentWffMixedSourceProduced original node rest before after
      (.binary node code a b) wire (la++lb++[(node,none)]) := by
  have miss : before.2.2.2.1 node = none := by
    cases hit : before.2.2.2.1 node with
    | none => rfl
    | some wire => simp [currentWffReadHeap,hit] at read
  have shape : original node = .binary code left right := by simpa [currentWffReadHeap,miss] using read
  obtain ⟨⟨ln,lrun⟩,lo,lt,lh,ls,_lr,leftCertificate⟩ := leftRun
  obtain ⟨⟨rn,rrun⟩,ro,rt,rh,rs,_rr,rightCertificate⟩ := rightRun
  have lframe := current_wff_object_run_rank_frame original rank acyclic _ _ _ _ _ lo node
    (by intro x hx
        simp only [currentWffObjectJobRoots,List.mem_singleton] at hx
        subst x
        exact acyclic node left (by simp [shape,currentWffHeapChildren]))
  have rframe := current_wff_object_run_rank_frame original rank acyclic _ _ _ _ _ ro node
    (by intro x hx
        simp only [currentWffObjectJobRoots,List.mem_singleton] at hx
        subst x
        exact acyclic node right (by simp [shape,currentWffHeapChildren]))
  have closing : rightDone.2.2.2.1 node = none := rframe.trans (lframe.trans miss)
  have lp := current_wff_mixed_source_binary_left_prefix original node code left right rest before held tasks read
  have rp := current_wff_mixed_source_binary_right_prefix original node code right rest leftDone lh lt
  have first := current_wff_mixed_source_run_append original 2 ln before _ leftDone lp lrun
  have second := current_wff_mixed_source_run_append original (2+ln) 2 before leftDone _ first rp
  have third := current_wff_mixed_source_run_append original (2+ln+2) rn before _ rightDone second rrun
  have operandStack : rightDone.2.2.1 =
      .variable rw::.binary code::.variable lw::.leftParen::before.2.2.1 := by
    simpa only [currentWffMixedSourceBinaryRight,ls,currentWffMixedSourceBinaryLeft] using rs
  let closingState : CurrentWffMixedSourceState N :=
    (rest,some (.rightParen node),rightDone.2.2.1,rightDone.2.2.2.1,rightDone.2.2.2.2.1,rightDone.2.2.2.2.2)
  have fetch : currentWffMixedSourceMicroStep original rightDone = some closingState := by
    rw [current_wff_mixed_source_fetch original rightDone (.emit (.rightParen node)) rest rh rt]
    simp only [currentWffTokenPlan,List.nil_append]
    rfl
  have toClose := current_wff_mixed_source_run_append original (2+ln+2+rn) 1 before rightDone closingState third
    (.step 0 rightDone closingState closingState fetch (.zero closingState))
  obtain ⟨ca,ci,_⟩ := current_wff_mixed_source_run_available original (2+ln+2+rn+1) before closingState
    toClose available hi
  have covered : currentWffMixedSourceInputNames (.inl (.inl (.binary code lw rw))) ⊆
      closingState.2.2.2.2.1.1.2.2.2 := by
    intro wire hw
    simp only [currentWffMixedSourceInputNames,currentWffSourceInputNames,currentWffScalarInputs,Finset.mem_insert,Finset.mem_singleton] at hw
    apply ca.2.2.1 wire
    rcases hw with rfl | rfl <;> simp [closingState,operandStack]
  obtain ⟨wire,gateState,gate,_,_,_,_⟩ := current_wff_mixed_source_apply_gate_registered
    (.inl (.inl (.binary code lw rw))) 0 closingState ci covered (by change 0 < 1; decide)
  let after : CurrentWffMixedSourceState N :=
    (gateState.1,some (.variable wire),before.2.2.1,Function.update rightDone.2.2.2.1 node (some wire),
      gateState.2.2.2.2.1,gateState.2.2.2.2.2)
  have close : currentWffMixedSourceMicroStep original closingState = some after := by
    have hh : closingState.2.1 = some (.rightParen node) := rfl
    have hs : closingState.2.2.1 = .variable rw::.binary code::.variable lw::.leftParen::before.2.2.1 := operandStack
    simp only [currentWffMixedSourceMicroStep,hh,hs]
    rw [gate]
    rfl
  have controls := current_wff_mixed_source_apply_gate_controls _ 0 closingState gateState wire gate
  refine ⟨closing,after,wire,⟨2+ln+2+rn+1+1,current_wff_mixed_source_run_append original (2+ln+2+rn+1) 1
    before closingState after toClose (.step 0 closingState after after close (.zero after))⟩,?_,?_,rfl,rfl,?_⟩
  · simpa only [after,currentWffMixedSourceBinaryLeft,currentWffMixedSourceBinaryRight,closing] using
      (CurrentWffObjectRun.binary node left right code before.2.2.2.1 leftDone.2.2.2.1 rightDone.2.2.2.1
        a b la lb wire miss shape lo ro)
  · exact controls.1
  · refine ⟨by simp [CurrentWffMixedSourceResult,after],?_⟩
    have rightTail : CurrentWffMixedSourceRun original 2 rightDone after :=
      .step 1 rightDone closingState after fetch (.step 0 closingState after after close (.zero after))
    have leftDuring := current_wff_mixed_source_run_append original 2 rn leftDone _ rightDone rp rrun
    have leftTail := current_wff_mixed_source_run_append original (2+rn) 2 leftDone rightDone after leftDuring rightTail
    obtain ⟨lav,lin,_⟩ := current_wff_mixed_source_run_available original (2+ln) before leftDone first available hi
    obtain ⟨rav,rin,_⟩ := current_wff_mixed_source_run_available original (2+ln+2+rn) before rightDone third available hi
    have lc := current_wff_mixed_source_cache_run_mono original leftDone after
      (current_wff_mixed_source_run_cache_frame original (2+rn+2) leftDone after leftTail lav lin)
      _ _ _ _ leftCertificate
    have rc := current_wff_mixed_source_cache_run_mono original rightDone after
      (current_wff_mixed_source_run_cache_frame original 2 rightDone after rightTail rav rin)
      _ _ _ _ rightCertificate
    obtain ⟨outputs,cached,selected⟩ := current_wff_mixed_source_apply_gate_cached_output
      (.inl (.inl (.binary code lw rw))) 0 closingState gateState wire gate
    exact .binary node left right code before.2.2.2.1 leftDone.2.2.2.1 rightDone.2.2.2.1 lw rw wire
      shape lc rc ⟨outputs,cached,selected⟩

def currentWffMixedSourceMarkerChildren {N : Nat} 
    (before : CurrentWffMixedSourceState N) (node : Fin N) (children : List (Fin N))
    (rest : List (CurrentWffTokenTask N)) : CurrentWffMixedSourceState N :=
  (children.map CurrentWffTokenTask.expression ++ .emit (.marker node)::rest,
    none,.leftParen::before.2.2.1,before.2.2.2.1,before.2.2.2.2.1,before.2.2.2.2.2)

theorem current_wff_mixed_source_marker_children_prefix {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (node : Fin N) (code index payload : Nat) (children : List (Fin N))
    (rest : List (CurrentWffTokenTask N)) (before : CurrentWffMixedSourceState N)
    (held : before.2.1 = none) (tasks : before.1 = .expression node::rest)
    (read : currentWffReadHeap original before.2.2.2.1 node = .marker code index payload children) :
    CurrentWffMixedSourceRun original 2 before
      (currentWffMixedSourceMarkerChildren before node children rest) := by
  let fetched : CurrentWffMixedSourceState N :=
    (children.map CurrentWffTokenTask.expression ++ .emit (.marker node)::rest,
      some .leftParen,before.2.2.1,before.2.2.2.1,before.2.2.2.2.1,before.2.2.2.2.2)
  have fetch : currentWffMixedSourceMicroStep original before = some fetched := by
    rw [current_wff_mixed_source_fetch original before (.expression node) rest held tasks]
    simp only [currentWffTokenPlan,read,List.append_assoc,List.singleton_append]
    rfl
  have push : currentWffMixedSourceMicroStep original fetched =
      some (currentWffMixedSourceMarkerChildren before node children rest) := rfl
  exact .step 1 before fetched _ fetch (.step 0 fetched _ _ push (.zero _))

-- The child premise is an operational rank-induction hypothesis. It includes
-- actual executions, not an externally supplied successful semantic provider.
theorem current_wff_mixed_source_produce_children {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (children : List (Fin N))
    (childTotal : ∀ node ∈ children, ∀ (rest : List (CurrentWffTokenTask N))
      (before : CurrentWffMixedSourceState N), before.2.1 = none →
      before.1 = .expression node::rest → CurrentWffMixedSourceAvailable original before →
      CurrentWffRegisteredCacheInvariant currentWffMixedRecipe
        currentWffMixedDeps before.2.2.2.2.1 →
      ∃ after tree wire log,
        CurrentWffMixedSourceProduced original node rest before after tree wire log)
    (rest : List (CurrentWffTokenTask N)) (before : CurrentWffMixedSourceState N)
    (held : before.2.1 = none)
    (tasks : before.1 = children.map CurrentWffTokenTask.expression ++ rest)
    (plain : currentWffStackTopNot before.2.2.1 = false)
    (available : CurrentWffMixedSourceAvailable original before)
    (hi : CurrentWffRegisteredCacheInvariant currentWffMixedRecipe
      currentWffMixedDeps before.2.2.2.2.1) :
    ∃ after trees wires log n,
      CurrentWffMixedSourceRun original n before after ∧
      CurrentWffObjectRun original (.children children) before.2.2.2.1 trees after.2.2.2.1 log ∧
      after.1 = rest ∧ after.2.1 = none ∧
      after.2.2.1 = wires.reverse.map CurrentWffToken.variable ++ before.2.2.1 ∧
      trees.length = children.length ∧ wires.length = children.length ∧
      List.Forall₂ (fun node pair => CurrentWffMixedSourceResult after node pair.1 pair.2)
        children (trees.zip wires) ∧
      CurrentWffMixedSourceCacheRun original after (.children children) before.2.2.2.1 wires after.2.2.2.1 := by
  induction children generalizing before with
  | nil =>
    exact ⟨before,[],[],[],0,.zero before,.nil _,by simpa using tasks,held,rfl,rfl,rfl,.nil,.nil _⟩
  | cons node nodes ih =>
    have headTasks : before.1 = .expression node::(nodes.map CurrentWffTokenTask.expression ++ rest) := by
      simpa using tasks
    obtain ⟨producedState,tree,wire,headLog,produced⟩ :=
      childTotal node (by simp) _ before held headTasks available hi
    obtain ⟨middle,completed⟩ := current_wff_mixed_source_produced_complete original node
      (nodes.map CurrentWffTokenTask.expression ++ rest) before producedState tree wire headLog produced plain
    obtain ⟨⟨a,headRun⟩,headObjects,mt,mh,ms,headResult,headCertificate⟩ := completed
    obtain ⟨ma,mi,_⟩ := current_wff_mixed_source_run_available original a before middle headRun available hi
    have mp : currentWffStackTopNot middle.2.2.1 = false := by
      simp only [ms,currentWffStackTopNot]
    obtain ⟨after,trees,wires,tailLog,b,tailRun,tailObjects,afterTasks,ah,ast,tl,wl,observed,tailCertificate⟩ :=
      ih (fun child hc => childTotal child (by simp [hc])) middle mh mt mp ma mi
    have preserved := current_wff_mixed_source_result_persists original b middle after tailRun
      (.children nodes) trees tailLog tailObjects ma mi node tree wire headResult
    refine ⟨after,tree::trees,wire::wires,headLog++tailLog,a+b,
      current_wff_mixed_source_run_append original a b before middle after headRun tailRun,
      .cons node nodes _ _ _ tree trees headLog tailLog headObjects tailObjects,afterTasks,ah,?_,by simp [tl],by simp [wl],?_,?_⟩
    · simp only [List.reverse_cons,List.map_append,List.map_cons,List.map_nil,List.append_assoc] 
      simpa only [List.singleton_append,ms] using ast
    · exact .cons preserved observed
    · have lifted := current_wff_mixed_source_cache_run_mono original middle after
        (current_wff_mixed_source_run_cache_frame original b middle after tailRun ma mi)
        _ _ _ _ headCertificate
      exact .cons node nodes before.2.2.2.1 middle.2.2.2.1 after.2.2.2.1 wire wires lifted tailCertificate

-- Close only after the actual ordered child execution; the owner remains live
-- by rank ownership even when child identities repeat or share descendants.
theorem current_wff_mixed_source_produce_marker_of_children {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (original node) → rank child < rank node)
    (node : Fin N) (code index payload : Nat) (makeInput : List String → CurrentWffMixedInput) (children : List (Fin N))
    (rest : List (CurrentWffTokenTask N)) (before during : CurrentWffMixedSourceState N)
    (trees : List (CurrentWffStackTree N)) (wires : List String)
    (log : List (Fin N × Option String)) (n : Nat)
    (held : before.2.1 = none) (tasks : before.1 = .expression node::rest)
    (read : currentWffReadHeap original before.2.2.2.1 node = .marker code index payload children)
    (tag : currentWffMixedMarkerInput code payload = some makeInput)
    (inRange : ∀ inputs : List String, inputs.length = children.length →
      index < currentWffMixedRecipe.2.1 (currentWffMixedEvent (makeInput inputs)).1)
    (available : CurrentWffMixedSourceAvailable original before)
    (hi : CurrentWffRegisteredCacheInvariant currentWffMixedRecipe
      currentWffMixedDeps before.2.2.2.2.1)
    (run : CurrentWffMixedSourceRun original n
      (currentWffMixedSourceMarkerChildren before node children rest) during)
    (objects : CurrentWffObjectRun original (.children children) before.2.2.2.1 trees during.2.2.2.1 log)
    (dt : during.1 = .emit (.marker node)::rest) (dh : during.2.1 = none)
    (ds : during.2.2.1 = wires.reverse.map CurrentWffToken.variable ++ .leftParen::before.2.2.1)
    (lengths : wires.length = children.length)
    (certificate : CurrentWffMixedSourceCacheRun original during (.children children) before.2.2.2.1 wires during.2.2.2.1) :
    during.2.2.2.1 node = none ∧
    ∃ after wire, CurrentWffMixedSourceProduced original node rest before after
      (.marker node trees) wire (log++[(node,none)]) := by
  have miss : before.2.2.2.1 node = none := by
    cases hit : before.2.2.2.1 node with
    | none => rfl
    | some wire => simp [currentWffReadHeap,hit] at read
  have shape : original node = .marker code index payload children := by
    simpa [currentWffReadHeap,miss] using read
  obtain ⟨closing,live⟩ := current_wff_object_children_live_owner original rank acyclic node children
    before.2.2.2.1 during.2.2.2.1 trees log objects miss
    (by intro child hc; simpa [shape,currentWffHeapChildren] using hc)
  have enterRun := current_wff_mixed_source_marker_children_prefix original node code index payload children rest before held tasks read
  have start := current_wff_mixed_source_run_append original 2 n before _ during enterRun run
  let closingState : CurrentWffMixedSourceState N :=
    (rest,some (.marker node),during.2.2.1,during.2.2.2.1,during.2.2.2.2.1,during.2.2.2.2.2)
  have fetch : currentWffMixedSourceMicroStep original during = some closingState := by
    rw [current_wff_mixed_source_fetch original during (.emit (.marker node)) rest dh dt]
    simp only [currentWffTokenPlan,List.nil_append]
    rfl
  have toClose := current_wff_mixed_source_run_append original (2+n) 1 before during closingState start
    (.step 0 during closingState closingState fetch (.zero closingState))
  obtain ⟨ca,ci,_⟩ := current_wff_mixed_source_run_available original (2+n+1) before closingState toClose available hi
  have pop : currentWffStackPop children.length closingState.2.2.1 = some (wires,.leftParen::before.2.2.1) := by
    rw [← lengths]
    exact ds ▸ current_wff_stack_pop_values wires (.leftParen::before.2.2.1)
  have covered : currentWffMixedSourceInputNames (makeInput wires) ⊆
      closingState.2.2.2.2.1.1.2.2.2 := by
    intro wire hw
    rw [current_wff_mixed_marker_input_names code payload makeInput tag wires] at hw
    apply ca.2.2.1 wire
    exact current_wff_stack_pop_name_origin _ _ _ _ pop wire (List.mem_toFinset.mp hw)
  obtain ⟨wire,gateState,gate,_,_,_,_⟩ := current_wff_mixed_source_apply_gate_registered
    (makeInput wires) index closingState ci covered (inRange wires lengths)
  let after : CurrentWffMixedSourceState N :=
    (gateState.1,some (.variable wire),before.2.2.1,Function.update during.2.2.2.1 node (some wire),
      gateState.2.2.2.2.1,gateState.2.2.2.2.2)
  have close : currentWffMixedSourceMicroStep original closingState = some after := by
    have hh : closingState.2.1 = some (.marker node) := rfl
    have hl : currentWffReadHeap original closingState.2.2.2.1 node = .marker code index payload children := live.trans shape
    simp only [currentWffMixedSourceMicroStep,hh,hl,tag,bind,Option.bind_some,pop]
    rw [gate]
    rfl
  have controls := current_wff_mixed_source_apply_gate_controls _ index closingState gateState wire gate
  refine ⟨closing,after,wire,⟨2+n+1+1,current_wff_mixed_source_run_append original (2+n+1) 1
    before closingState after toClose (.step 0 closingState after after close (.zero after))⟩,?_,?_,rfl,rfl,?_⟩
  · simpa only [after,closing] using
      (CurrentWffObjectRun.marker node code index payload children before.2.2.2.1 during.2.2.2.1 trees log wire miss shape objects)
  · exact controls.1
  · refine ⟨by simp [CurrentWffMixedSourceResult,after],?_⟩
    have remaining : CurrentWffMixedSourceRun original 2 during after :=
      .step 1 during closingState after fetch (.step 0 closingState after after close (.zero after))
    obtain ⟨da,di,_⟩ := current_wff_mixed_source_run_available original (2+n) before during start available hi
    have lifted := current_wff_mixed_source_cache_run_mono original during after
      (current_wff_mixed_source_run_cache_frame original 2 during after remaining da di)
      _ _ _ _ certificate
    obtain ⟨outputs,cached,selected⟩ := current_wff_mixed_source_apply_gate_cached_output
      (makeInput wires) index closingState gateState wire gate
    exact .marker node code index payload makeInput children before.2.2.2.1 during.2.2.2.1 wires wire
      shape tag lifted ⟨outputs,cached,selected⟩

theorem current_wff_mixed_source_node_production_total {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (original node) → rank child < rank node)
    (safe : CurrentWffHeapNoDoubleNot original) (supported : CurrentWffMixedSourceSupportedHeap original)
    (node : Fin N) (rest : List (CurrentWffTokenTask N)) (before : CurrentWffMixedSourceState N)
    (held : before.2.1 = none) (tasks : before.1 = .expression node::rest)
    (available : CurrentWffMixedSourceAvailable original before)
    (hi : CurrentWffRegisteredCacheInvariant currentWffMixedRecipe
      currentWffMixedDeps before.2.2.2.2.1) :
    ∃ after tree wire log, CurrentWffMixedSourceProduced original node rest before after tree wire log := by
  suffices total : ∀ k, ∀ node, rank node = k → ∀ rest before,
      before.2.1 = none → before.1 = .expression node::rest →
      CurrentWffMixedSourceAvailable original before →
      CurrentWffRegisteredCacheInvariant currentWffMixedRecipe
        currentWffMixedDeps before.2.2.2.2.1 →
      ∃ after tree wire log, CurrentWffMixedSourceProduced original node rest before after tree wire log
    from total _ node rfl rest before held tasks available hi
  intro k
  refine Nat.strongRecOn k ?_
  intro k ih node hn rest before held tasks available hi
  cases hit : before.2.2.2.1 node with
  | some wire =>
    obtain ⟨after,produced⟩ := current_wff_mixed_source_produce_variable original node rest before wire held tasks
      (by simp [currentWffReadHeap,hit])
    exact ⟨after,.variable wire,wire,[],produced⟩
  | none =>
    have read : currentWffReadHeap original before.2.2.2.1 node = original node := by
      simp [currentWffReadHeap,hit]
    cases shape : original node with
    | «variable» wire =>
      obtain ⟨after,produced⟩ := current_wff_mixed_source_produce_variable original node rest before wire held tasks (read.trans shape)
      exact ⟨after,.variable wire,wire,[],produced⟩
    | constant value =>
      obtain ⟨after,wire,produced⟩ := current_wff_mixed_source_produce_constant original node rest before value held tasks (read.trans shape) available hi
      exact ⟨after,.constant value,wire,[],produced⟩
    | negative child =>
      have edge : rank child < k := by
        rw [← hn]; exact acyclic node child (by simp [shape,currentWffHeapChildren])
      have enterRun := current_wff_mixed_source_negative_prefix original node child rest before held tasks (read.trans shape)
      obtain ⟨ca,ci,_⟩ := current_wff_mixed_source_run_available original 2 before _ enterRun available hi
      obtain ⟨during,tree,input,log,childRun⟩ := ih (rank child) edge child rfl rest
        (currentWffMixedSourceNegativeChild before node child rest) rfl rfl ca ci
      obtain ⟨_,after,wire,produced⟩ := current_wff_mixed_source_produce_negative_of_child original rank acyclic safe
        node child rest before during tree input log held tasks (read.trans shape) available hi childRun
      exact ⟨after,.negative node tree,wire,log++[(node,none)],produced⟩
    | binary code left right =>
      have el : rank left < k := by
        rw [← hn]; exact acyclic node left (by simp [shape,currentWffHeapChildren])
      have er : rank right < k := by
        rw [← hn]; exact acyclic node right (by simp [shape,currentWffHeapChildren])
      let leftStart := currentWffMixedSourceBinaryLeft before node code left right rest
      have enterRun := current_wff_mixed_source_binary_left_prefix original node code left right rest before held tasks (read.trans shape)
      obtain ⟨sa,si,_⟩ := current_wff_mixed_source_run_available original 2 before leftStart enterRun available hi
      obtain ⟨leftProduced,a,lw,la,lp⟩ := ih (rank left) el left rfl
        (.emit (.binary code)::.expression right::.emit (.rightParen node)::rest) leftStart rfl rfl sa si
      obtain ⟨leftDone,lc⟩ := current_wff_mixed_source_produced_complete original left _ leftStart leftProduced a lw la lp rfl
      have leftCompleted := lc
      obtain ⟨⟨ln,lr⟩,_,lt,lh,_,_⟩ := lc
      obtain ⟨ma,mi,_⟩ := current_wff_mixed_source_run_available original ln leftStart leftDone lr sa si
      let rightStart := currentWffMixedSourceBinaryRight leftDone node code right rest
      have opcodeRun := current_wff_mixed_source_binary_right_prefix original node code right rest leftDone lh lt
      obtain ⟨ra,ri,_⟩ := current_wff_mixed_source_run_available original 2 leftDone rightStart opcodeRun ma mi
      obtain ⟨rightProduced,b,rw,lb,rp⟩ := ih (rank right) er right rfl
        (.emit (.rightParen node)::rest) rightStart rfl rfl ra ri
      obtain ⟨rightDone,rc⟩ := current_wff_mixed_source_produced_complete original right _ rightStart rightProduced b rw lb rp rfl
      obtain ⟨_,after,wire,produced⟩ := current_wff_mixed_source_produce_binary_of_children original rank acyclic
        node code left right rest before leftDone rightDone a b lw rw la lb held tasks (read.trans shape) available hi leftCompleted rc
      exact ⟨after,.binary node code a b,wire,la++lb++[(node,none)],produced⟩
    | marker code index payload children =>
      obtain ⟨makeInput,tag,inRange⟩ := supported node code index payload children shape
      let childStart := currentWffMixedSourceMarkerChildren before node children rest
      have enterRun := current_wff_mixed_source_marker_children_prefix original node code index payload children rest before held tasks (read.trans shape)
      obtain ⟨sa,si,_⟩ := current_wff_mixed_source_run_available original 2 before childStart enterRun available hi
      obtain ⟨during,trees,wires,log,n,run,objects,dt,dh,ds,_tl,wl,_observed,certificate⟩ :=
        current_wff_mixed_source_produce_children original children
          (fun child hc suffix state sh st av inv => ih (rank child)
            (by rw [← hn]; exact acyclic node child (by simpa [shape,currentWffHeapChildren] using hc))
            child rfl suffix state sh st av inv)
          (.emit (.marker node)::rest) childStart rfl rfl rfl sa si
      obtain ⟨_,after,wire,produced⟩ := current_wff_mixed_source_produce_marker_of_children original rank acyclic
        node code index payload makeInput children rest before during trees wires log n held tasks (read.trans shape) tag inRange
        available hi run objects dt dh ds wl certificate
      exact ⟨after,.marker node trees,wire,log++[(node,none)],produced⟩

theorem current_wff_mixed_source_node_completion_total {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N) 
    (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (original node) → rank child < rank node)
    (safe : CurrentWffHeapNoDoubleNot original) (supported : CurrentWffMixedSourceSupportedHeap original)
    (node : Fin N) (rest : List (CurrentWffTokenTask N)) (before : CurrentWffMixedSourceState N)
    (held : before.2.1 = none) (tasks : before.1 = .expression node::rest)
    (plain : currentWffStackTopNot before.2.2.1 = false)
    (available : CurrentWffMixedSourceAvailable original before)
    (hi : CurrentWffRegisteredCacheInvariant currentWffMixedRecipe
      currentWffMixedDeps before.2.2.2.2.1) :
    ∃ after tree wire log, CurrentWffMixedSourceCompleted original node rest before after tree wire log := by
  obtain ⟨during,tree,wire,log,produced⟩ := current_wff_mixed_source_node_production_total original rank acyclic
    safe supported node rest before held tasks available hi
  obtain ⟨after,completed⟩ := current_wff_mixed_source_produced_complete original node rest before during tree wire log produced plain
  exact ⟨after,tree,wire,log,completed⟩


-- Literal source Boolean tuple relation before destructive compilation. BOTH
-- complete payload and stored selected index remain in the original meaning.
def currentWffMixedSourceMarkerValues (code payload : Nat) (bits : List Bool) : Option (List Bool) :=
  match currentWffSourceLogicalKind code with
  | some kind => some [currentWffSourceLogicalValues kind bits]
  | none => if CurrentWffTruthTableFallbackTag code then
      (Encodable.decode (α := List Int) payload).map (fun masks =>
        masks.map (fun mask => decide (Int.land mask
          (1 <<< (((bits.foldl (fun (acc : Nat) (bit : Bool) => 2*acc+bit.toNat) 0) : Nat) : Int)) ≠ 0)))
    else none

theorem current_wff_mixed_marker_source_values (code payload : Nat)
    (makeInput : List String → CurrentWffMixedInput)
    (decoded : currentWffMixedMarkerInput code payload = some makeInput)
    (inputs : List String) (assignment : String → Bool) :
    currentWffMixedSourceMarkerValues code payload (inputs.map assignment) =
      some (currentWffMixedSourceValues assignment (currentWffMixedEvent (makeInput inputs)).1) := by
  cases kind : currentWffSourceLogicalKind code with
  | some value =>
    simp only [currentWffMixedMarkerInput,kind,Option.some.injEq] at decoded
    subst makeInput
    simp only [currentWffMixedSourceMarkerValues,kind]
    change some [currentWffSourceLogicalValues value (inputs.map assignment)] =
      some [currentWffLogicalKeyValue assignment (currentWffLogicalLookup value payload inputs)]
    rw [current_wff_logical_lookup_value,current_wff_source_logical_values]
  | none =>
    simp only [currentWffMixedMarkerInput,kind] at decoded
    split at decoded
    · rename_i tag
      obtain ⟨masks,decode,equal⟩ := Option.map_eq_some_iff.mp decoded
      subst makeInput
      have index : (inputs.map assignment).foldl (fun acc bit => 2*acc+bit.toNat) 0 =
          currentWffTruthTableSourceIndex inputs assignment := by
        unfold currentWffTruthTableSourceIndex
        rw [← current_wff_truth_table_source_shift_index]
        simp only [List.foldl_map,cnfNaryMetadataIndex]
      simp only [currentWffMixedSourceMarkerValues,kind,ite_eq_left tag,decode,Option.map_some,index]
      rfl
    · simp at decoded

theorem current_wff_mixed_marker_source_width (code payload : Nat)
    (makeInput : List String → CurrentWffMixedInput)
    (decoded : currentWffMixedMarkerInput code payload = some makeInput)
    (inputs : List String) (bits : List Bool) :
    (currentWffMixedSourceMarkerValues code payload bits).map List.length =
      some (currentWffMixedRecipe.2.1 (currentWffMixedEvent (makeInput inputs)).1) := by
  cases kind : currentWffSourceLogicalKind code with
  | some value =>
    simp only [currentWffMixedMarkerInput,kind,Option.some.injEq] at decoded
    subst makeInput
    simp only [currentWffMixedSourceMarkerValues,kind,Option.map_some,List.length_cons,List.length_nil]
    rfl
  | none =>
    simp only [currentWffMixedMarkerInput,kind] at decoded
    split at decoded
    · rename_i tag
      obtain ⟨masks,decode,equal⟩ := Option.map_eq_some_iff.mp decoded
      subst makeInput
      simp only [currentWffMixedSourceMarkerValues,kind,ite_eq_left tag,decode,Option.map_some,List.length_map]
      rfl
    · simp at decoded

def CurrentWffMixedSourceCacheModel {N : Nat} (final : CurrentWffMixedSourceState N)
    (assignment : String → Bool) : Prop :=
  ∀ key outputs, final.2.2.2.2.1.1.2.1 key = some outputs →
    outputs.map assignment = currentWffMixedSourceValues assignment key

theorem current_wff_mixed_source_cache_output_value {N : Nat}
    (final : CurrentWffMixedSourceState N) (input : CurrentWffMixedInput) (index : Nat) (wire : String)
    (selected : CurrentWffMixedSourceCacheOutput final input index wire)
    (assignment : String → Bool) (model : CurrentWffMixedSourceCacheModel final assignment) :
    (currentWffMixedSourceValues assignment (currentWffMixedEvent input).1)[index]? = some (assignment wire) := by
  obtain ⟨outputs,cached,indexed⟩ := selected
  have equation := congrArg (fun xs : List Bool => xs[index]?) (model _ outputs cached)
  simpa only [List.getElem?_map,indexed,Option.map_some] using equation.symm

def CurrentWffMixedSourceOriginalValues {N : Nat} (original : Fin N → CurrentWffHeapShape N)
    (assignment : String → Bool) (values : Fin N → Bool) : Prop :=
  ∀ node, match original node with
    | .variable name => values node = assignment name
    | .constant value => values node = value
    | .negative child => values node = !values child
    | .binary code left right => values node = currentWffOpcodeValue code (values left) (values right)
    | .marker code index payload children =>
      (currentWffMixedSourceMarkerValues code payload (children.map values)).bind
        (fun outputs => outputs[index]?) = some (values node)

-- Same exact meaning for cleared/shared heap slots; independent original values.
def CurrentWffMixedSourceHeapMeaning {N : Nat} (assignment : String → Bool)
    (values : Fin N → Bool) (heap : Fin N → Option String) : Prop :=
  ∀ node wire, heap node = some wire → assignment wire = values node

theorem current_wff_mixed_source_heap_meaning_write {N : Nat} (assignment : String → Bool)
    (values : Fin N → Bool) (heap : Fin N → Option String)
    (meaning : CurrentWffMixedSourceHeapMeaning assignment values heap)
    (node : Fin N) (wire : String) (value : assignment wire = values node) :
    CurrentWffMixedSourceHeapMeaning assignment values (Function.update heap node (some wire)) := by
  exact current_wff_source_heap_meaning_write assignment values heap meaning node wire value

theorem current_wff_mixed_source_cache_run_original_meaning {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (final : CurrentWffMixedSourceState N)
    (assignment : String → Bool) (values : Fin N → Bool)
    (model : CurrentWffMixedSourceCacheModel final assignment)
    (originalValues : CurrentWffMixedSourceOriginalValues original assignment values)
    (job : CurrentWffObjectJob N) (before after : Fin N → Option String) (outputs : List String)
    (run : CurrentWffMixedSourceCacheRun original final job before outputs after)
    (meaning : CurrentWffMixedSourceHeapMeaning assignment values before) :
    CurrentWffMixedSourceHeapMeaning assignment values after ∧
      outputs.map assignment = (currentWffObjectJobRoots job).map values := by
  induction run with
  | cached node heap wire hit =>
    exact ⟨meaning,by simpa [currentWffObjectJobRoots] using meaning node wire hit⟩
  | «variable» node heap wire shape =>
    have value := originalValues node
    rw [shape] at value
    exact ⟨meaning,by simpa [currentWffObjectJobRoots] using value.symm⟩
  | constant node heap value wire shape selected =>
    have output := current_wff_mixed_source_cache_output_value final _ 0 wire selected assignment model
    have valueEq := originalValues node
    rw [shape] at valueEq
    have gate : assignment wire = value := by
      simpa [currentWffMixedSourceValues,currentWffMixedEvent,currentWffScalarLogicalRegisteredEvent,
        currentWffScalarRegisteredEvent,currentWffScalarLogicalRecipe,currentWffScalarValue] using output.symm
    exact ⟨meaning,by simpa [currentWffObjectJobRoots] using gate.trans valueEq.symm⟩
  | negative node child before middle input wire shape childRun selected ih =>
    obtain ⟨mh,childValue⟩ := ih meaning
    have cv : assignment input = values child := by simpa [currentWffObjectJobRoots] using childValue
    have gate := current_wff_mixed_source_cache_output_value final _ 0 wire selected assignment model
    have valueEq := originalValues node
    rw [shape] at valueEq
    have output : assignment wire = values node := by
      simpa [currentWffMixedSourceValues,currentWffMixedEvent,currentWffScalarLogicalRegisteredEvent,
        currentWffScalarRegisteredEvent,currentWffScalarLogicalRecipe,currentWffScalarValue,cv,valueEq] using gate.symm
    exact ⟨current_wff_mixed_source_heap_meaning_write assignment values middle mh node wire output,
      by simpa [currentWffObjectJobRoots] using output⟩
  | binary node left right code before middle after a b wire shape leftRun rightRun selected ihl ihr =>
    obtain ⟨mh,leftValue⟩ := ihl meaning
    obtain ⟨ah,rightValue⟩ := ihr mh
    have av : assignment a = values left := by simpa [currentWffObjectJobRoots] using leftValue
    have bv : assignment b = values right := by simpa [currentWffObjectJobRoots] using rightValue
    have gate := current_wff_mixed_source_cache_output_value final _ 0 wire selected assignment model
    have valueEq := originalValues node
    rw [shape] at valueEq
    have output : assignment wire = values node := by
      simpa [currentWffMixedSourceValues,currentWffMixedEvent,currentWffScalarLogicalRegisteredEvent,
        currentWffScalarRegisteredEvent,currentWffScalarLogicalRecipe,currentWffScalarValue,av,bv,valueEq] using gate.symm
    exact ⟨current_wff_mixed_source_heap_meaning_write assignment values after ah node wire output,
      by simpa [currentWffObjectJobRoots] using output⟩
  | marker node code index payload makeInput children before after inputs wire shape tag childRun selected ih =>
    obtain ⟨ah,childValues⟩ := ih meaning
    have listValues : inputs.map assignment = children.map values := by simpa [currentWffObjectJobRoots] using childValues
    have gate := current_wff_mixed_source_cache_output_value final _ index wire selected assignment model
    have raw := current_wff_mixed_marker_source_values code payload makeInput tag inputs assignment
    have valueEq := originalValues node
    rw [shape] at valueEq
    have actual : (currentWffMixedSourceMarkerValues code payload (children.map values)).bind
        (fun outputs => outputs[index]?) = some (assignment wire) := by
      rw [← listValues,raw]
      exact gate
    have output : assignment wire = values node := Option.some.inj (actual.symm.trans valueEq)
    exact ⟨current_wff_mixed_source_heap_meaning_write assignment values after ah node wire output,
      by simpa [currentWffObjectJobRoots] using output⟩
  | nil heap => exact ⟨meaning,rfl⟩
  | cons node nodes before middle after wire wires head tail ihh iht =>
    obtain ⟨mh,hv⟩ := ihh meaning
    obtain ⟨ah,tv⟩ := iht mh
    exact ⟨ah,by simpa [currentWffObjectJobRoots] using congrArg₂ List.append hv tv⟩

def currentWffMixedSourceOriginalFuel {N : Nat} (original : Fin N → CurrentWffHeapShape N)
    (assignment : String → Bool) : Nat → Fin N → Bool
  | 0,_ => false
  | fuel+1,node => match original node with
    | .variable name => assignment name
    | .constant value => value
    | .negative child => !currentWffMixedSourceOriginalFuel original assignment fuel child
    | .binary code left right => currentWffOpcodeValue code
        (currentWffMixedSourceOriginalFuel original assignment fuel left)
        (currentWffMixedSourceOriginalFuel original assignment fuel right)
    | .marker code index payload children =>
      ((currentWffMixedSourceMarkerValues code payload
        (children.map (currentWffMixedSourceOriginalFuel original assignment fuel))).bind
          (fun outputs => outputs[index]?)).getD false

theorem current_wff_mixed_source_original_fuel_stable {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (assignment : String → Bool) (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (original node) → rank child < rank node)
    (node : Fin N) (a b : Nat) (ha : rank node < a) (hb : rank node < b) :
    currentWffMixedSourceOriginalFuel original assignment a node = currentWffMixedSourceOriginalFuel original assignment b node := by
  suffices stable : ∀ k, ∀ node, rank node = k → ∀ a b, rank node < a → rank node < b →
      currentWffMixedSourceOriginalFuel original assignment a node = currentWffMixedSourceOriginalFuel original assignment b node
    from stable _ node rfl a b ha hb
  intro k
  refine Nat.strongRecOn k ?_
  intro k ih node hn a b ha hb
  cases a with
  | zero => omega
  | succ a =>
    cases b with
    | zero => omega
    | succ b =>
      have children : ∀ child ∈ currentWffHeapChildren (original node),
          currentWffMixedSourceOriginalFuel original assignment a child = currentWffMixedSourceOriginalFuel original assignment b child := by
        intro child hc
        have edge := acyclic node child hc
        exact ih (rank child) (by omega) child rfl a b (by omega) (by omega)
      cases shape : original node with
      | «variable» name => simp only [currentWffMixedSourceOriginalFuel,shape]
      | constant value => simp only [currentWffMixedSourceOriginalFuel,shape]
      | negative child =>
        simp only [currentWffMixedSourceOriginalFuel,shape]
        rw [children child (by simp [shape,currentWffHeapChildren])]
      | binary code left right =>
        simp only [currentWffMixedSourceOriginalFuel,shape]
        rw [children left (by simp [shape,currentWffHeapChildren]),children right (by simp [shape,currentWffHeapChildren])]
      | marker code index payload nodes =>
        simp only [currentWffMixedSourceOriginalFuel,shape]
        have same : nodes.map (currentWffMixedSourceOriginalFuel original assignment a) =
            nodes.map (currentWffMixedSourceOriginalFuel original assignment b) := by
          apply List.map_congr_left
          intro child hc
          exact children child (by simpa [shape,currentWffHeapChildren] using hc)
        rw [same]

def currentWffMixedSourceOriginalEval {N : Nat} (original : Fin N → CurrentWffHeapShape N)
    (assignment : String → Bool) (rank : Fin N → Nat) (node : Fin N) : Bool :=
  currentWffMixedSourceOriginalFuel original assignment (rank node+1) node

theorem current_wff_mixed_source_original_eval_values {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (assignment : String → Bool) (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (original node) → rank child < rank node)
    (supported : CurrentWffMixedSourceSupportedHeap original) :
    CurrentWffMixedSourceOriginalValues original assignment (currentWffMixedSourceOriginalEval original assignment rank) := by
  intro node
  have childValue : ∀ child ∈ currentWffHeapChildren (original node),
      currentWffMixedSourceOriginalFuel original assignment (rank node) child =
        currentWffMixedSourceOriginalEval original assignment rank child := by
    intro child hc
    exact current_wff_mixed_source_original_fuel_stable original assignment rank acyclic child _ _
      (acyclic node child hc) (Nat.lt_succ_self _)
  cases shape : original node with
  | «variable» name => simp only [currentWffMixedSourceOriginalEval,currentWffMixedSourceOriginalFuel,shape]
  | constant value => simp only [currentWffMixedSourceOriginalEval,currentWffMixedSourceOriginalFuel,shape]
  | negative child =>
    simp only [currentWffMixedSourceOriginalEval,currentWffMixedSourceOriginalFuel,shape]
    rw [childValue child (by simp [shape,currentWffHeapChildren])]
    rfl
  | binary code left right =>
    simp only [currentWffMixedSourceOriginalEval,currentWffMixedSourceOriginalFuel,shape]
    rw [childValue left (by simp [shape,currentWffHeapChildren]),childValue right (by simp [shape,currentWffHeapChildren])]
    rfl
  | marker code index payload nodes =>
    obtain ⟨makeInput,tag,inRange⟩ := supported node code index payload nodes shape
    let inputs : List String := List.replicate nodes.length ""
    have bound := inRange inputs (by simp [inputs])
    let bits := nodes.map (currentWffMixedSourceOriginalEval original assignment rank)
    have width := current_wff_mixed_marker_source_width code payload makeInput tag inputs bits
    have existsValue : ∃ bit, (currentWffMixedSourceMarkerValues code payload bits).bind
        (fun outputs => outputs[index]?) = some bit := by
      cases found : currentWffMixedSourceMarkerValues code payload bits with
      | none => simp [found] at width
      | some outputs =>
        have len : outputs.length = currentWffMixedRecipe.2.1 (currentWffMixedEvent (makeInput inputs)).1 := by
          simpa only [found,Option.map_some,Option.some.injEq] using width
        have valid : index < outputs.length := by rw [len]; exact bound
        refine ⟨outputs[index],?_⟩
        exact List.getElem?_eq_getElem valid
    obtain ⟨bit,chosen⟩ := existsValue
    have values : nodes.map (currentWffMixedSourceOriginalFuel original assignment (rank node)) = bits := by
      apply List.map_congr_left
      intro child hc
      exact childValue child (by simpa [shape,currentWffHeapChildren] using hc)
    change (currentWffMixedSourceMarkerValues code payload bits).bind (fun outputs => outputs[index]?) =
      some (currentWffMixedSourceOriginalEval original assignment rank node)
    simp only [currentWffMixedSourceOriginalEval,currentWffMixedSourceOriginalFuel,shape,values,chosen,Option.getD_some]

theorem current_wff_mixed_source_original_eval_assignment_frame {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (assignment extended : String → Bool)
    (rank : Fin N → Nat)
    (frame : ∀ node name, original node = .variable name → extended name = assignment name)
    (node : Fin N) :
    currentWffMixedSourceOriginalEval original extended rank node = currentWffMixedSourceOriginalEval original assignment rank node := by
  have fuelFrame : ∀ fuel node, currentWffMixedSourceOriginalFuel original extended fuel node =
      currentWffMixedSourceOriginalFuel original assignment fuel node := by
    intro fuel
    induction fuel with
    | zero => intro node; rfl
    | succ fuel ih =>
      intro node
      cases shape : original node with
      | «variable» name => simpa only [currentWffMixedSourceOriginalFuel,shape] using frame node name shape
      | constant value => simp only [currentWffMixedSourceOriginalFuel,shape]
      | negative child => simp only [currentWffMixedSourceOriginalFuel,shape,ih]
      | binary code left right => simp only [currentWffMixedSourceOriginalFuel,shape,ih]
      | marker code index payload children =>
        simp only [currentWffMixedSourceOriginalFuel,shape]
        have same : children.map (currentWffMixedSourceOriginalFuel original extended fuel) =
            children.map (currentWffMixedSourceOriginalFuel original assignment fuel) := by
          apply List.map_congr_left
          intro child _
          exact ih child
        rw [same]
  exact fuelFrame _ node


-- Actual terminal execution AND original meaning, with ONE joint valuation of
-- the entire emitted mixed cache. There is NO successful-run/value/cache model
-- provider premise. Compilation state/wire is fixed before the input valuation.
theorem current_wff_mixed_source_initial_terminal_original_joint {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (original node) → rank child < rank node)
    (safe : CurrentWffHeapNoDoubleNot original) (supported : CurrentWffMixedSourceSupportedHeap original)
    (node : Fin N) (reserved : Finset String)
    (covered : ∀ id wire, original id = .variable wire → wire ∈ reserved) :
    ∃ after tree wire log n,
      CurrentWffMixedSourceRun original n (currentWffMixedSourceInitial node reserved) after ∧
      CurrentWffObjectRun original (.node node) (fun _ => none) [tree] after.2.2.2.1 log ∧
      after.1 = [] ∧ after.2.1 = none ∧ after.2.2.1 = [.variable wire] ∧
      CurrentWffMixedSourceResult after node tree wire ∧
      CurrentWffMixedSourceCacheRun original after (.node node) (fun _ => none) [wire] after.2.2.2.1 ∧
      CurrentWffMixedSourceTerminal after ∧
      CurrentWffMixedSourceProgramHistory reserved after ∧
      CurrentWffRegisteredCacheInvariant currentWffMixedRecipe currentWffMixedDeps after.2.2.2.2.1 ∧
      ∀ assignment : String → Bool, ∃ extended : String → Bool,
        (∀ name ∈ reserved, extended name = assignment name) ∧
        CurrentWffMixedSourceHeapMeaning extended (currentWffMixedSourceOriginalEval original assignment rank) after.2.2.2.1 ∧
        extended wire = currentWffMixedSourceOriginalEval original assignment rank node ∧
        (∀ outputs key, (outputs,key) ∈ after.2.2.2.2.1.1.1 →
          outputs.map extended = currentWffMixedSourceValues extended key) ∧
        List.Forall₂ (fun outputs request => outputs.map extended = currentWffMixedSourceValues extended request.2)
          (currentWffRegisteredCacheRun currentWffMixedRecipe (currentWffRegisteredCacheInitial reserved)
            (after.2.2.2.2.2.map currentWffMixedEvent)).1
          (currentWffRegisteredCacheRequests currentWffMixedRecipe (currentWffRegisteredCacheInitial reserved)
            (after.2.2.2.2.2.map currentWffMixedEvent)) ∧
        (∀ key outputs, after.2.2.2.2.1.1.2.1 key = some outputs →
          outputs.map extended = currentWffMixedSourceValues extended key) ∧
        ∀ key outputs, after.2.2.2.2.1.1.2.1 key = some outputs → ∀ selected : Nat,
          (outputs[selected]?).map extended = (currentWffMixedSourceValues extended key)[selected]? := by
  obtain ⟨after,tree,wire,log,completed⟩ := current_wff_mixed_source_node_completion_total original rank acyclic
    safe supported node [] (currentWffMixedSourceInitial node reserved) rfl rfl rfl
    (current_wff_mixed_source_initial_available original node reserved covered)
    (current_wff_registered_cache_initial _ _ reserved)
  obtain ⟨⟨n,run⟩,objects,tasks,held,stack,result,certificate⟩ := completed
  have history := current_wff_mixed_source_initial_run_program original node reserved covered n after run
  obtain ⟨_,invariant,_⟩ := current_wff_mixed_source_initial_run_available original node reserved covered n after run
  refine ⟨after,tree,wire,log,n,run,objects,tasks,held,stack,result,certificate,
    ⟨tasks,held,wire,stack⟩,history,invariant,?_⟩
  intro assignment
  obtain ⟨_,_,_,_,extended,frame,logValues,requests,cached,selected⟩ :=
    current_wff_mixed_source_initial_run_joint_witness original node reserved covered n after run assignment
  have originalValues := current_wff_mixed_source_original_eval_values original extended rank acyclic supported
  have emptyMeaning : CurrentWffMixedSourceHeapMeaning extended
      (currentWffMixedSourceOriginalEval original extended rank) (fun _ => none) := by
    intro id name hit
    exact nomatch hit
  obtain ⟨meaning,value⟩ := current_wff_mixed_source_cache_run_original_meaning original after extended
    (currentWffMixedSourceOriginalEval original extended rank) cached originalValues
    (.node node) (fun _ => none) after.2.2.2.1 [wire] certificate emptyMeaning
  have same : currentWffMixedSourceOriginalEval original extended rank =
      currentWffMixedSourceOriginalEval original assignment rank := by
    funext id
    exact current_wff_mixed_source_original_eval_assignment_frame original assignment extended rank
      (fun id name shape => frame name (covered id name shape)) id
  rw [same] at meaning value
  refine ⟨extended,frame,meaning,?_,logValues,requests,cached,selected⟩
  simpa only [List.map_cons,List.map_nil,currentWffObjectJobRoots,List.cons.injEq,and_true] using value

end CryptoQUBO
