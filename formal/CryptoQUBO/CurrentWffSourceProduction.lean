module
public import CryptoQUBO.CurrentWffSourceCacheCertificate
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_wff_source_run_append {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (a b : Nat) (before middle after : CurrentWffSourceState N Payload)
    (first : CurrentWffSourceRun original payloads a before middle)
    (second : CurrentWffSourceRun original payloads b middle after) :
    CurrentWffSourceRun original payloads (a+b) before after := by
  induction first with
  | zero => simpa only [Nat.zero_add] using second
  | step n before during middle one tail ih =>
    simpa only [Nat.add_assoc,Nat.add_comm,Nat.add_left_comm] using
      CurrentWffSourceRun.step (original:=original) (payloads:=payloads) (n+b) before during after one (ih second)

-- Result names are observed in ONE output state: original variable, final
-- constant dictionary, or the object's actual cleared slot. No arbitrary names.
def CurrentWffSourceResult {N : Nat} {Payload : Type}
    (state : CurrentWffSourceState N Payload) (node : Fin N)
    (tree : CurrentWffStackTree N) (wire : String) : Prop :=
  match tree with
  | .variable name => wire = name
  | .constant value => ∃ outputs,
      state.2.2.2.2.1.1.2.1
        (currentWffScalarLogicalRegisteredEvent (Payload:=Payload) (.inl (.constant value))).1 = some outputs ∧
      outputs[0]? = some wire
  | _ => state.2.2.2.1 node = some wire

-- Presence is explicit, so a default empty dictionary value cannot masquerade
-- as a produced constant. Both cache and completed-object frames are reused.
theorem current_wff_source_result_persists {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (n : Nat) (before after : CurrentWffSourceState N Payload)
    (run : CurrentWffSourceRun original payloads n before after)
    (job : CurrentWffObjectJob N) (trees : List (CurrentWffStackTree N))
    (log : List (Fin N × Option String))
    (objects : CurrentWffObjectRun original job before.2.2.2.1 trees after.2.2.2.1 log)
    (available : CurrentWffSourceAvailable original before)
    (hi : CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
      currentWffScalarLogicalRegisteredDeps before.2.2.2.2.1)
    (node : Fin N) (tree : CurrentWffStackTree N) (wire : String)
    (result : CurrentWffSourceResult before node tree wire) :
    CurrentWffSourceResult after node tree wire := by
  cases tree with
  | «variable» name => exact result
  | constant value =>
    obtain ⟨outputs,cached,selected⟩ := result
    exact ⟨outputs,current_wff_source_run_cache_frame original payloads n before after run
      available hi _ _ cached,selected⟩
  | negative owner child =>
    exact current_wff_object_run_preserves_completed original job _ _ trees log objects node wire result
  | binary owner code left right =>
    exact current_wff_object_run_preserves_completed original job _ _ trees log objects node wire result
  | marker owner children =>
    exact current_wff_object_run_preserves_completed original job _ _ trees log objects node wire result

theorem current_wff_source_result_constant_lookup {N : Nat} {Payload : Type}
    (state : CurrentWffSourceState N Payload) (node : Fin N) (value : Bool) (wire : String)
    (result : CurrentWffSourceResult state node (.constant value) wire) :
    currentWffSourceFinalConstants state value = wire := by
  obtain ⟨outputs,cached,selected⟩ := result
  simp only [currentWffSourceFinalConstants,cached,Option.getD_some,selected]

-- Produce stops before feeding a final nonnegative VAR. A negative expression
-- instead consumes its child's held VAR into its own final stack slot. This
-- continuation-sensitive boundary records both actual source cases exactly.
def CurrentWffSourceProduced {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (node : Fin N) (rest : List (CurrentWffTokenTask N))
    (before after : CurrentWffSourceState N Payload) (tree : CurrentWffStackTree N)
    (wire : String) (log : List (Fin N × Option String)) : Prop :=
  (∃ n, CurrentWffSourceRun original payloads n before after) ∧
  CurrentWffObjectRun original (.node node) before.2.2.2.1 [tree] after.2.2.2.1 log ∧
  after.1 = rest ∧
  after.2.1 = (if currentWffStackTreeNegative tree then none else some (.variable wire)) ∧
  after.2.2.1 = (if currentWffStackTreeNegative tree then .variable wire::before.2.2.1 else before.2.2.1) ∧
  CurrentWffSourceResult after node tree wire ∧
  CurrentWffSourceCacheRun original payloads after (.node node) before.2.2.2.1 [wire] after.2.2.2.1

-- Finishing a produced subtree in a plain context makes no cache or heap edit.
-- No name/truth provider is supplied: the wire was returned by the actual run.
theorem current_wff_source_produced_finish {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (node : Fin N) (rest : List (CurrentWffTokenTask N))
    (before after : CurrentWffSourceState N Payload) (tree : CurrentWffStackTree N)
    (wire : String) (log : List (Fin N × Option String))
    (produced : CurrentWffSourceProduced original payloads node rest before after tree wire log)
    (plain : currentWffStackTopNot before.2.2.1 = false) :
    ∃ final n, CurrentWffSourceRun original payloads n before final ∧
      CurrentWffObjectRun original (.node node) before.2.2.2.1 [tree] final.2.2.2.1 log ∧
      final.1 = rest ∧ final.2.1 = none ∧ final.2.2.1 = .variable wire::before.2.2.1 ∧
      CurrentWffSourceResult final node tree wire ∧
      CurrentWffSourceCacheRun original payloads final (.node node) before.2.2.2.1 [wire] final.2.2.2.1 := by
  obtain ⟨⟨n,run⟩,objects,tasks,held,stack,_result,certificate⟩ := produced
  cases hn : currentWffStackTreeNegative tree with
  | true =>
    simp [hn] at held stack
    exact ⟨after,n,run,objects,tasks,held,stack,_result,certificate⟩
  | false =>
    simp [hn] at held stack
    let final : CurrentWffSourceState N Payload :=
      (after.1,none,.variable wire::after.2.2.1,after.2.2.2.1,after.2.2.2.2.1,after.2.2.2.2.2)
    have step : currentWffSourceMicroStep original payloads after = some final := by
      have top : currentWffStackTopNot after.2.2.1 = false := by simpa only [stack] using plain
      cases hs : after.2.2.1 with
      | nil => simp [currentWffSourceMicroStep,held,hs,final]
      | cons token tail =>
        cases token <;> simp [currentWffStackTopNot,hs] at top <;>
          simp [currentWffSourceMicroStep,held,hs,final]
    exact ⟨final,n+1,current_wff_source_run_append original payloads n 1 before after final run
      (.step 0 after final final step (.zero final)),objects,tasks,rfl,by simp only [final,stack],
      by simpa only [CurrentWffSourceResult,final] using _result,
      current_wff_source_cache_run_mono original payloads after final (fun _ _ hit => hit) _ _ _ _ certificate⟩

-- A current compiled cut or an original variable produces exactly its actual
-- read wire. Neither case clears the object or resumes a pending continuation.
theorem current_wff_source_produce_variable {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (node : Fin N) (rest : List (CurrentWffTokenTask N))
    (before : CurrentWffSourceState N Payload) (wire : String)
    (held : before.2.1 = none) (tasks : before.1 = .expression node::rest)
    (read : currentWffReadHeap original before.2.2.2.1 node = .variable wire) :
    ∃ after, CurrentWffSourceProduced original payloads node rest before after (.variable wire) wire [] := by
  let after : CurrentWffSourceState N Payload :=
    (rest,some (.variable wire),before.2.2.1,before.2.2.2.1,before.2.2.2.2.1,before.2.2.2.2.2)
  have step : currentWffSourceMicroStep original payloads before = some after := by
    rw [current_wff_source_fetch original payloads before (.expression node) rest held tasks]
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

theorem current_wff_source_produce_constant {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (node : Fin N) (rest : List (CurrentWffTokenTask N))
    (before : CurrentWffSourceState N Payload) (value : Bool)
    (held : before.2.1 = none) (tasks : before.1 = .expression node::rest)
    (read : currentWffReadHeap original before.2.2.2.1 node = .constant value)
    (available : CurrentWffSourceAvailable original before)
    (hi : CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
      currentWffScalarLogicalRegisteredDeps before.2.2.2.2.1) :
    ∃ after wire, CurrentWffSourceProduced original payloads node rest before after (.constant value) wire [] := by
  let fetched : CurrentWffSourceState N Payload :=
    (rest,some (.constant value),before.2.2.1,before.2.2.2.1,before.2.2.2.2.1,before.2.2.2.2.2)
  have fetch : currentWffSourceMicroStep original payloads before = some fetched := by
    rw [current_wff_source_fetch original payloads before (.expression node) rest held tasks]
    simp only [currentWffTokenPlan,read,List.nil_append]
    rfl
  obtain ⟨fa,fi,_⟩ := current_wff_source_microstep_available original payloads before fetched available hi fetch
  have covered : currentWffSourceInputNames (Payload:=Payload) (.inl (.constant value)) ⊆
      fetched.2.2.2.2.1.1.2.2.2 := by simp [currentWffSourceInputNames,currentWffScalarInputs]
  obtain ⟨wire,gateState,gate,_,_,_,_⟩ := current_wff_source_apply_gate_registered
    (.inl (.constant value)) fetched fi covered
  let after : CurrentWffSourceState N Payload :=
    (gateState.1,some (.variable wire),gateState.2.2.1,gateState.2.2.2.1,gateState.2.2.2.2.1,gateState.2.2.2.2.2)
  have close : currentWffSourceMicroStep original payloads fetched = some after := by
    simp [currentWffSourceMicroStep,fetched,gate,after]
  have frame := current_wff_source_apply_gate_controls _ 0 fetched gateState wire gate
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
  · obtain ⟨outputs,cached,selected⟩ := current_wff_source_apply_gate_cached_output
      (.inl (.constant value)) 0 fetched gateState wire gate
    refine ⟨⟨outputs,cached,selected⟩,?_⟩
    have cert : CurrentWffSourceCacheRun original payloads after (.node node)
        before.2.2.2.1 [wire] before.2.2.2.1 :=
      .constant node before.2.2.2.1 value wire shape ⟨outputs,cached,selected⟩
    simpa only [after,frame.2.2.2] using cert

def currentWffSourceNegativeChild {N : Nat} {Payload : Type}
    (before : CurrentWffSourceState N Payload) (node child : Fin N)
    (rest : List (CurrentWffTokenTask N)) : CurrentWffSourceState N Payload :=
  (.expression child::rest,none,.negative node::before.2.2.1,before.2.2.2.1,before.2.2.2.2.1,before.2.2.2.2.2)

theorem current_wff_source_negative_prefix {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (node child : Fin N) (rest : List (CurrentWffTokenTask N))
    (before : CurrentWffSourceState N Payload)
    (held : before.2.1 = none) (tasks : before.1 = .expression node::rest)
    (read : currentWffReadHeap original before.2.2.2.1 node = .negative child) :
    CurrentWffSourceRun original payloads 2 before (currentWffSourceNegativeChild before node child rest) := by
  let fetched : CurrentWffSourceState N Payload :=
    (.expression child::rest,some (.negative node),before.2.2.1,before.2.2.2.1,before.2.2.2.2.1,before.2.2.2.2.2)
  have fetch : currentWffSourceMicroStep original payloads before = some fetched := by
    rw [current_wff_source_fetch original payloads before (.expression node) rest held tasks]
    simp only [currentWffTokenPlan,read,List.cons_append,List.nil_append]
    rfl
  have push : currentWffSourceMicroStep original payloads fetched =
      some (currentWffSourceNegativeChild before node child rest) := rfl
  exact .step 1 before fetched _ fetch (.step 0 fetched _ _ push (.zero _))

-- This is the induction step for a negative object. Its recursive premise is
-- an ACTUAL child production, not an assumed correct output/name provider.
-- Rank ownership proves the closing heap slot is still none, rather than
-- adding that observation as a premise of source execution.
theorem current_wff_source_produce_negative_of_child {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (original node) → rank child < rank node)
    (safe : CurrentWffHeapNoDoubleNot original)
    (node child : Fin N) (rest : List (CurrentWffTokenTask N))
    (before during : CurrentWffSourceState N Payload) (tree : CurrentWffStackTree N)
    (input : String) (log : List (Fin N × Option String))
    (held : before.2.1 = none) (tasks : before.1 = .expression node::rest)
    (read : currentWffReadHeap original before.2.2.2.1 node = .negative child)
    (available : CurrentWffSourceAvailable original before)
    (hi : CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
      currentWffScalarLogicalRegisteredDeps before.2.2.2.2.1)
    (produced : CurrentWffSourceProduced original payloads child rest
      (currentWffSourceNegativeChild before node child rest) during tree input log) :
    during.2.2.2.1 node = none ∧
    ∃ after wire, CurrentWffSourceProduced original payloads node rest before after
      (.negative node tree) wire (log++[(node,none)]) := by
  have miss : before.2.2.2.1 node = none := by
    cases hit : before.2.2.2.1 node with
    | none => rfl
    | some wire => simp [currentWffReadHeap,hit] at read
  have shape : original node = .negative child := by simpa [currentWffReadHeap,miss] using read
  have enterRun := current_wff_source_negative_prefix original payloads node child rest before held tasks read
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
  have start := current_wff_source_run_append original payloads 2 n before _ during enterRun run
  obtain ⟨da,di,_⟩ := current_wff_source_run_available original payloads (2+n) before during start available hi
  have covered : currentWffSourceInputNames (Payload:=Payload) (.inl (.negative input)) ⊆
      during.2.2.2.2.1.1.2.2.2 := by
    simpa [currentWffSourceInputNames,currentWffScalarInputs] using da.2.2.2.1 input dh
  obtain ⟨wire,gateState,gate,_,_,_,_⟩ := current_wff_source_apply_gate_registered
    (.inl (.negative input)) during di covered
  let after : CurrentWffSourceState N Payload :=
    (gateState.1,none,.variable wire::before.2.2.1,Function.update during.2.2.2.1 node (some wire),
      gateState.2.2.2.2.1,gateState.2.2.2.2.2)
  have close : currentWffSourceMicroStep original payloads during = some after := by
    simp [currentWffSourceMicroStep,dh,ds,currentWffSourceNegativeChild,gate,after]
  have controls := current_wff_source_apply_gate_controls _ 0 during gateState wire gate
  refine ⟨closing,after,wire,⟨2+n+1,current_wff_source_run_append original payloads (2+n) 1
    before during after start (.step 0 during after after close (.zero after))⟩,?_,?_,rfl,rfl,?_⟩
  · simpa only [after,currentWffSourceNegativeChild,closing] using
      (CurrentWffObjectRun.negative node child before.2.2.2.1 during.2.2.2.1 tree log wire miss shape objects)
  · exact controls.1.trans dt
  · refine ⟨by simp [CurrentWffSourceResult,after],?_⟩
    have suffixRun : CurrentWffSourceRun original payloads 1 during after :=
      .step 0 during after after close (.zero after)
    have lifted := current_wff_source_cache_run_mono original payloads during after
      (current_wff_source_run_cache_frame original payloads 1 during after suffixRun da di)
      _ _ _ _ childCertificate
    obtain ⟨outputs,cached,selected⟩ := current_wff_source_apply_gate_cached_output
      (.inl (.negative input)) 0 during gateState wire gate
    exact .negative node child before.2.2.2.1 during.2.2.2.1 input wire shape lifted ⟨outputs,cached,selected⟩

-- Completed is the recursive child boundary used inside delimiters/opcodes.
def CurrentWffSourceCompleted {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (node : Fin N) (rest : List (CurrentWffTokenTask N))
    (before after : CurrentWffSourceState N Payload) (tree : CurrentWffStackTree N)
    (wire : String) (log : List (Fin N × Option String)) : Prop :=
  (∃ n, CurrentWffSourceRun original payloads n before after) ∧
  CurrentWffObjectRun original (.node node) before.2.2.2.1 [tree] after.2.2.2.1 log ∧
  after.1 = rest ∧ after.2.1 = none ∧ after.2.2.1 = .variable wire::before.2.2.1 ∧
  CurrentWffSourceResult after node tree wire ∧
  CurrentWffSourceCacheRun original payloads after (.node node) before.2.2.2.1 [wire] after.2.2.2.1

theorem current_wff_source_produced_complete {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (node : Fin N) (rest : List (CurrentWffTokenTask N))
    (before after : CurrentWffSourceState N Payload) (tree : CurrentWffStackTree N)
    (wire : String) (log : List (Fin N × Option String))
    (produced : CurrentWffSourceProduced original payloads node rest before after tree wire log)
    (plain : currentWffStackTopNot before.2.2.1 = false) :
    ∃ final, CurrentWffSourceCompleted original payloads node rest before final tree wire log := by
  obtain ⟨final,n,run,objects,tasks,held,stack,result,certificate⟩ :=
    current_wff_source_produced_finish original payloads node rest before after tree wire log produced plain
  exact ⟨final,⟨n,run⟩,objects,tasks,held,stack,result,certificate⟩

end CryptoQUBO
