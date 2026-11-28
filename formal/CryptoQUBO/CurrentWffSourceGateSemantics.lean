module
public import CryptoQUBO.CurrentWffSourceTotalProduction
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- This is the final cache valuation already supplied by the accepted numeric
-- witness, not a choice of source outputs or a successful execution provider.
def CurrentWffSourceCacheModel {N : Nat} {Payload : Type}
    (state : CurrentWffSourceState N Payload) (assignment : String → Bool) : Prop :=
  ∀ key outputs, state.2.2.2.2.1.1.2.1 key = some outputs →
    outputs.map assignment = (currentWffScalarLogicalRecipe Payload).2.2 assignment key

def currentWffSourceEventValue {Payload : Type} (assignment : String → Bool) :
    CurrentWffScalarLogicalEventInput Payload → Bool
  | .inl scalar => currentWffScalarValue assignment scalar
  | .inr logical => currentWffLogicalMetadataValue logical.1 logical.2.2 assignment

theorem current_wff_source_event_recipe_value {Payload : Type}
    (input : CurrentWffScalarLogicalEventInput Payload) (assignment : String → Bool) :
    (currentWffScalarLogicalRecipe Payload).2.2 assignment
      (currentWffScalarLogicalRegisteredEvent input).1 = [currentWffSourceEventValue assignment input] := by
  cases input with
  | inl scalar => rfl
  | inr logical =>
    rcases logical with ⟨kind,payload,inputs⟩
    change [currentWffLogicalKeyValue assignment (currentWffLogicalLookup kind payload inputs)] = _
    rw [current_wff_logical_lookup_value]
    rfl

-- A selected output of an actual gate is interpreted using ONE final valuation
-- after an actual suffix. Exact gate-cache provenance and suffix frames are
-- reused; no truth table, name provider or shortened execution is introduced.
theorem current_wff_source_gate_final_value {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (input : CurrentWffScalarLogicalEventInput Payload) (index : Nat)
    (before gateState middle final : CurrentWffSourceState N Payload) (wire : String)
    (gate : currentWffSourceApplyGate input index before = some (wire,gateState))
    (program : middle.2.2.2.2.1 = gateState.2.2.2.2.1)
    (n : Nat) (suffix : CurrentWffSourceRun original payloads n middle final)
    (available : CurrentWffSourceAvailable original middle)
    (hi : CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
      currentWffScalarLogicalRegisteredDeps middle.2.2.2.2.1)
    (assignment : String → Bool) (model : CurrentWffSourceCacheModel final assignment) :
    assignment wire = currentWffSourceEventValue assignment input := by
  obtain ⟨outputs,cached,selected⟩ := current_wff_source_selected_output_final_cache original payloads
    input index before gateState middle final wire gate program n suffix available hi
  have values := model _ outputs cached
  rw [current_wff_source_event_recipe_value] at values
  cases index with
  | zero =>
    have first := congrArg (fun xs : List Bool => xs[0]?) values
    simpa only [List.getElem?_map,selected,Option.map_some,List.getElem?_cons_zero,Option.some.injEq] using first
  | succ index =>
    have atIndex := congrArg (fun xs : List Bool => xs[index+1]?) values
    simp only [List.getElem?_map,selected,Option.map_some,List.getElem?_cons_succ,List.getElem?_nil] at atIndex
    cases atIndex

-- Every gate-bearing held microphase states its meaning on the actual operands
-- and actual returned wire. Pure fetch/push phases impose no gate equation.
def CurrentWffSourceSemanticStep {N : Nat} {Payload : Type}
    (original : Fin N → CurrentWffHeapShape N)
    (assignment : String → Bool) (before after : CurrentWffSourceState N Payload) : Prop :=
  match before.2.1 with
  | some (.constant value) => ∃ wire, after.2.1 = some (.variable wire) ∧ assignment wire = value
  | some (.variable input) => match before.2.2.1 with
    | .negative _::rest => ∃ wire, after.2.2.1 = .variable wire::rest ∧ assignment wire = !assignment input
    | _ => True
  | some (.rightParen _) => match before.2.2.1 with
    | .variable right::.binary code::.variable left::.leftParen::_ =>
      ∃ wire, after.2.1 = some (.variable wire) ∧
        assignment wire = currentWffOpcodeValue code (assignment left) (assignment right)
    | _ => False
  | some (.marker owner) => ∃ code index payload children kind inputs rest wire,
      currentWffReadHeap original before.2.2.2.1 owner = .marker code index payload children ∧
      currentWffSourceLogicalKind code = some kind ∧
      currentWffStackPop children.length before.2.2.1 = some (inputs,.leftParen::rest) ∧
      after.2.1 = some (.variable wire) ∧
      assignment wire = currentWffLogicalMetadataValue kind inputs assignment
  | _ => True

-- A semantic equation is proved for EACH actual held transition against the
-- SAME final assignment after its actual suffix, including shared cache hits.
theorem current_wff_source_step_final_semantics {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (before after final : CurrentWffSourceState N Payload)
    (step : currentWffSourceMicroStep original payloads before = some after)
    (n : Nat) (suffix : CurrentWffSourceRun original payloads n after final)
    (available : CurrentWffSourceAvailable original before)
    (hi : CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
      currentWffScalarLogicalRegisteredDeps before.2.2.2.2.1)
    (assignment : String → Bool) (model : CurrentWffSourceCacheModel final assignment) :
    CurrentWffSourceSemanticStep original assignment before after := by
  obtain ⟨aa,ai,_⟩ := current_wff_source_microstep_available original payloads before after available hi step
  cases held : before.2.1 with
  | none => simp [CurrentWffSourceSemanticStep,held]
  | some token =>
    cases token with
    | constant value =>
      simp only [CurrentWffSourceSemanticStep,held]
      cases gate : currentWffSourceApplyGate (.inl (.constant value)) 0 before with
      | none => simp [currentWffSourceMicroStep,held,gate] at step
      | some pair =>
        rcases pair with ⟨wire,next⟩
        simp only [currentWffSourceMicroStep,held,gate,bind,Option.bind_some,pure] at step
        have eq := Option.some.inj step
        have valueEq := current_wff_source_gate_final_value original payloads (.inl (.constant value)) 0
          before next after final wire gate (by rw [← eq]) n suffix aa ai assignment model
        exact ⟨wire,by rw [← eq],valueEq⟩
    | «variable» input =>
      simp only [CurrentWffSourceSemanticStep,held]
      split
      · rename_i owner rest stack
        cases gate : currentWffSourceApplyGate (.inl (.negative input)) 0 before with
        | none => simp [currentWffSourceMicroStep,held,stack,gate] at step
        | some pair =>
          rcases pair with ⟨wire,next⟩
          simp only [currentWffSourceMicroStep,held,stack,gate,bind,Option.bind_some,pure] at step
          have eq := Option.some.inj step
          have valueEq := current_wff_source_gate_final_value original payloads (.inl (.negative input)) 0
            before next after final wire gate (by rw [← eq]) n suffix aa ai assignment model
          exact ⟨wire,by rw [← eq],valueEq⟩
      · trivial
    | rightParen owner =>
      simp only [CurrentWffSourceSemanticStep,held]
      split
      · rename_i right code left rest stack
        cases gate : currentWffSourceApplyGate (.inl (.binary code left right)) 0 before with
        | none => simp [currentWffSourceMicroStep,held,stack,gate] at step
        | some pair =>
          rcases pair with ⟨wire,next⟩
          simp only [currentWffSourceMicroStep,held,stack,gate,bind,Option.bind_some,pure] at step
          have eq := Option.some.inj step
          have valueEq := current_wff_source_gate_final_value original payloads (.inl (.binary code left right)) 0
            before next after final wire gate (by rw [← eq]) n suffix aa ai assignment model
          exact ⟨wire,by rw [← eq],valueEq⟩
      · simp only [currentWffSourceMicroStep,held] at step
        simp at step
    | marker owner =>
      simp only [CurrentWffSourceSemanticStep,held]
      simp only [currentWffSourceMicroStep,held] at step
      cases live : currentWffReadHeap original before.2.2.2.1 owner <;> try (solve | simp [live] at step)
      rename_i code index payload children
      simp only [live] at step
      cases tag : currentWffSourceLogicalKind code with
      | none => simp [tag] at step
      | some kind =>
        simp only [tag,bind,Option.bind_some] at step
        cases pop : currentWffStackPop children.length before.2.2.1 with
        | none => simp [pop] at step
        | some pair =>
          rcases pair with ⟨inputs,rest⟩
          simp only [pop,Option.bind_some] at step
          split at step
          · rename_i _tail restEq
            cases gate : currentWffSourceApplyGate (.inr (kind,payloads payload,inputs)) index before with
            | none => simp [gate] at step
            | some pair =>
              rcases pair with ⟨wire,next⟩
              simp only [gate,Option.bind_some,pure] at step
              have eq := Option.some.inj step
              have valueEq := current_wff_source_gate_final_value original payloads (.inr (kind,payloads payload,inputs)) index
                before next after final wire gate (by rw [← eq]) n suffix aa ai assignment model
              exact ⟨code,index,payload,children,kind,inputs,restEq,wire,rfl,tag,pop,by rw [← eq],valueEq⟩
          · simp at step
    | negative owner => simp [CurrentWffSourceSemanticStep,held]
    | leftParen => simp [CurrentWffSourceSemanticStep,held]
    | binary code => simp [CurrentWffSourceSemanticStep,held]

inductive CurrentWffSourceSemanticRun {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (assignment : String → Bool) : Nat → CurrentWffSourceState N Payload → CurrentWffSourceState N Payload → Prop where
  | zero : ∀ (state : CurrentWffSourceState N Payload),
      CurrentWffSourceSemanticRun original payloads assignment 0 state state
  | step : ∀ (n : Nat) (before middle after : CurrentWffSourceState N Payload)
      (_actual : currentWffSourceMicroStep original payloads before = some middle)
      (_meaning : CurrentWffSourceSemanticStep original assignment before middle)
      (_tail : CurrentWffSourceSemanticRun original payloads assignment n middle after),
      CurrentWffSourceSemanticRun original payloads assignment (n+1) before after

-- A prefix and its actual suffix share ONE final cache model. The induction
-- derives availability/invariants at each transition; it supplies no providers.
theorem current_wff_source_run_final_semantics {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (n m : Nat) (before after final : CurrentWffSourceState N Payload)
    (run : CurrentWffSourceRun original payloads n before after)
    (suffix : CurrentWffSourceRun original payloads m after final)
    (available : CurrentWffSourceAvailable original before)
    (hi : CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
      currentWffScalarLogicalRegisteredDeps before.2.2.2.2.1)
    (assignment : String → Bool) (model : CurrentWffSourceCacheModel final assignment) :
    CurrentWffSourceSemanticRun original payloads assignment n before after := by
  induction run with
  | zero => exact .zero _
  | step n before middle after one tail ih =>
    obtain ⟨ma,mi,_⟩ := current_wff_source_microstep_available original payloads before middle available hi one
    have remaining := current_wff_source_run_append original payloads n m middle after final tail suffix
    exact .step n before middle after one
      (current_wff_source_step_final_semantics original payloads before middle final one (n+m) remaining available hi assignment model)
      (ih suffix ma mi)

-- This strengthens the accepted numeric witness with actual per-transition
-- semantics under its SAME chosen extended assignment, without replaying or
-- changing the accepted program/cache theorem.
theorem current_wff_source_initial_run_semantic_numeric {N : Nat} {Payload : Type} [DecidableEq Payload]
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
      CurrentWffSourceCacheModel after extended ∧
      CurrentWffSourceSemanticRun original payloads extended n (currentWffSourceInitial Payload node reserved) after := by
  obtain ⟨extended,numeric,frame,codec,model,satisfied,table⟩ :=
    current_wff_source_initial_run_numeric_witness original payloads node reserved covered n after run assignment
  exact ⟨extended,numeric,frame,codec,model,satisfied,table,
    current_wff_source_run_final_semantics original payloads n 0 _ after after run (.zero after)
      (current_wff_source_initial_available original node reserved covered)
      (current_wff_registered_cache_initial _ _ reserved) extended table⟩

end CryptoQUBO
