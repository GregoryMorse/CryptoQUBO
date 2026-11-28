module
public import CryptoQUBO.CurrentWffSourceBinaryProduction
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def currentWffSourceMarkerChildren {N : Nat} {Payload : Type}
    (before : CurrentWffSourceState N Payload) (node : Fin N) (children : List (Fin N))
    (rest : List (CurrentWffTokenTask N)) : CurrentWffSourceState N Payload :=
  (children.map CurrentWffTokenTask.expression ++ .emit (.marker node)::rest,
    none,.leftParen::before.2.2.1,before.2.2.2.1,before.2.2.2.2.1,before.2.2.2.2.2)

theorem current_wff_source_marker_children_prefix {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (node : Fin N) (code index payload : Nat) (children : List (Fin N))
    (rest : List (CurrentWffTokenTask N)) (before : CurrentWffSourceState N Payload)
    (held : before.2.1 = none) (tasks : before.1 = .expression node::rest)
    (read : currentWffReadHeap original before.2.2.2.1 node = .marker code index payload children) :
    CurrentWffSourceRun original payloads 2 before
      (currentWffSourceMarkerChildren before node children rest) := by
  let fetched : CurrentWffSourceState N Payload :=
    (children.map CurrentWffTokenTask.expression ++ .emit (.marker node)::rest,
      some .leftParen,before.2.2.1,before.2.2.2.1,before.2.2.2.2.1,before.2.2.2.2.2)
  have fetch : currentWffSourceMicroStep original payloads before = some fetched := by
    rw [current_wff_source_fetch original payloads before (.expression node) rest held tasks]
    simp only [currentWffTokenPlan,read,List.append_assoc,List.singleton_append]
    rfl
  have push : currentWffSourceMicroStep original payloads fetched =
      some (currentWffSourceMarkerChildren before node children rest) := rfl
  exact .step 1 before fetched _ fetch (.step 0 fetched _ _ push (.zero _))

-- The child premise is an operational rank-induction hypothesis. It includes
-- actual executions, not an externally supplied successful semantic provider.
theorem current_wff_source_produce_children {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (children : List (Fin N))
    (childTotal : ∀ node ∈ children, ∀ (rest : List (CurrentWffTokenTask N))
      (before : CurrentWffSourceState N Payload), before.2.1 = none →
      before.1 = .expression node::rest → CurrentWffSourceAvailable original before →
      CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
        currentWffScalarLogicalRegisteredDeps before.2.2.2.2.1 →
      ∃ after tree wire log,
        CurrentWffSourceProduced original payloads node rest before after tree wire log)
    (rest : List (CurrentWffTokenTask N)) (before : CurrentWffSourceState N Payload)
    (held : before.2.1 = none)
    (tasks : before.1 = children.map CurrentWffTokenTask.expression ++ rest)
    (plain : currentWffStackTopNot before.2.2.1 = false)
    (available : CurrentWffSourceAvailable original before)
    (hi : CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
      currentWffScalarLogicalRegisteredDeps before.2.2.2.2.1) :
    ∃ after trees wires log n,
      CurrentWffSourceRun original payloads n before after ∧
      CurrentWffObjectRun original (.children children) before.2.2.2.1 trees after.2.2.2.1 log ∧
      after.1 = rest ∧ after.2.1 = none ∧
      after.2.2.1 = wires.reverse.map CurrentWffToken.variable ++ before.2.2.1 ∧
      trees.length = children.length ∧ wires.length = children.length ∧
      List.Forall₂ (fun node pair => CurrentWffSourceResult after node pair.1 pair.2)
        children (trees.zip wires) ∧
      CurrentWffSourceCacheRun original payloads after (.children children) before.2.2.2.1 wires after.2.2.2.1 := by
  induction children generalizing before with
  | nil =>
    exact ⟨before,[],[],[],0,.zero before,.nil _,by simpa using tasks,held,rfl,rfl,rfl,.nil,.nil _⟩
  | cons node nodes ih =>
    have headTasks : before.1 = .expression node::(nodes.map CurrentWffTokenTask.expression ++ rest) := by
      simpa using tasks
    obtain ⟨producedState,tree,wire,headLog,produced⟩ :=
      childTotal node (by simp) _ before held headTasks available hi
    obtain ⟨middle,completed⟩ := current_wff_source_produced_complete original payloads node
      (nodes.map CurrentWffTokenTask.expression ++ rest) before producedState tree wire headLog produced plain
    obtain ⟨⟨a,headRun⟩,headObjects,mt,mh,ms,headResult,headCertificate⟩ := completed
    obtain ⟨ma,mi,_⟩ := current_wff_source_run_available original payloads a before middle headRun available hi
    have mp : currentWffStackTopNot middle.2.2.1 = false := by
      simp only [ms,currentWffStackTopNot]
    obtain ⟨after,trees,wires,tailLog,b,tailRun,tailObjects,afterTasks,ah,ast,tl,wl,observed,tailCertificate⟩ :=
      ih (fun child hc => childTotal child (by simp [hc])) middle mh mt mp ma mi
    have preserved := current_wff_source_result_persists original payloads b middle after tailRun
      (.children nodes) trees tailLog tailObjects ma mi node tree wire headResult
    refine ⟨after,tree::trees,wire::wires,headLog++tailLog,a+b,
      current_wff_source_run_append original payloads a b before middle after headRun tailRun,
      .cons node nodes _ _ _ tree trees headLog tailLog headObjects tailObjects,afterTasks,ah,?_,by simp [tl],by simp [wl],?_,?_⟩
    · simp only [List.reverse_cons,List.map_append,List.map_cons,List.map_nil,List.append_assoc] 
      simpa only [List.singleton_append,ms] using ast
    · exact .cons preserved observed
    · have lifted := current_wff_source_cache_run_mono original payloads middle after
        (current_wff_source_run_cache_frame original payloads b middle after tailRun ma mi)
        _ _ _ _ headCertificate
      exact .cons node nodes before.2.2.2.1 middle.2.2.2.1 after.2.2.2.1 wire wires lifted tailCertificate

-- Close only after the actual ordered child execution; the owner remains live
-- by rank ownership even when child identities repeat or share descendants.
theorem current_wff_source_produce_marker_of_children {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (original node) → rank child < rank node)
    (node : Fin N) (code payload : Nat) (kind : CurrentWffLogicalKind) (children : List (Fin N))
    (rest : List (CurrentWffTokenTask N)) (before during : CurrentWffSourceState N Payload)
    (trees : List (CurrentWffStackTree N)) (wires : List String)
    (log : List (Fin N × Option String)) (n : Nat)
    (held : before.2.1 = none) (tasks : before.1 = .expression node::rest)
    (read : currentWffReadHeap original before.2.2.2.1 node = .marker code 0 payload children)
    (tag : currentWffSourceLogicalKind code = some kind)
    (available : CurrentWffSourceAvailable original before)
    (hi : CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
      currentWffScalarLogicalRegisteredDeps before.2.2.2.2.1)
    (run : CurrentWffSourceRun original payloads n
      (currentWffSourceMarkerChildren before node children rest) during)
    (objects : CurrentWffObjectRun original (.children children) before.2.2.2.1 trees during.2.2.2.1 log)
    (dt : during.1 = .emit (.marker node)::rest) (dh : during.2.1 = none)
    (ds : during.2.2.1 = wires.reverse.map CurrentWffToken.variable ++ .leftParen::before.2.2.1)
    (lengths : wires.length = children.length)
    (certificate : CurrentWffSourceCacheRun original payloads during (.children children) before.2.2.2.1 wires during.2.2.2.1) :
    during.2.2.2.1 node = none ∧
    ∃ after wire, CurrentWffSourceProduced original payloads node rest before after
      (.marker node trees) wire (log++[(node,none)]) := by
  have miss : before.2.2.2.1 node = none := by
    cases hit : before.2.2.2.1 node with
    | none => rfl
    | some wire => simp [currentWffReadHeap,hit] at read
  have shape : original node = .marker code 0 payload children := by
    simpa [currentWffReadHeap,miss] using read
  obtain ⟨closing,live⟩ := current_wff_object_children_live_owner original rank acyclic node children
    before.2.2.2.1 during.2.2.2.1 trees log objects miss
    (by intro child hc; simpa [shape,currentWffHeapChildren] using hc)
  have enterRun := current_wff_source_marker_children_prefix original payloads node code 0 payload children rest before held tasks read
  have start := current_wff_source_run_append original payloads 2 n before _ during enterRun run
  let closingState : CurrentWffSourceState N Payload :=
    (rest,some (.marker node),during.2.2.1,during.2.2.2.1,during.2.2.2.2.1,during.2.2.2.2.2)
  have fetch : currentWffSourceMicroStep original payloads during = some closingState := by
    rw [current_wff_source_fetch original payloads during (.emit (.marker node)) rest dh dt]
    simp only [currentWffTokenPlan,List.nil_append]
    rfl
  have toClose := current_wff_source_run_append original payloads (2+n) 1 before during closingState start
    (.step 0 during closingState closingState fetch (.zero closingState))
  obtain ⟨ca,ci,_⟩ := current_wff_source_run_available original payloads (2+n+1) before closingState toClose available hi
  have pop : currentWffStackPop children.length closingState.2.2.1 = some (wires,.leftParen::before.2.2.1) := by
    rw [← lengths]
    exact ds ▸ current_wff_stack_pop_values wires (.leftParen::before.2.2.1)
  have covered : currentWffSourceInputNames (.inr (kind,payloads payload,wires)) ⊆
      closingState.2.2.2.2.1.1.2.2.2 := by
    intro wire hw
    apply ca.2.2.1 wire
    exact current_wff_stack_pop_name_origin _ _ _ _ pop wire (List.mem_toFinset.mp hw)
  obtain ⟨wire,gateState,gate,_,_,_,_⟩ := current_wff_source_apply_gate_registered
    (.inr (kind,payloads payload,wires)) closingState ci covered
  let after : CurrentWffSourceState N Payload :=
    (gateState.1,some (.variable wire),before.2.2.1,Function.update during.2.2.2.1 node (some wire),
      gateState.2.2.2.2.1,gateState.2.2.2.2.2)
  have close : currentWffSourceMicroStep original payloads closingState = some after := by
    have hh : closingState.2.1 = some (.marker node) := rfl
    have hl : currentWffReadHeap original closingState.2.2.2.1 node = .marker code 0 payload children := live.trans shape
    simp only [currentWffSourceMicroStep,hh,hl,tag,bind,Option.bind_some,pop]
    rw [gate]
    rfl
  have controls := current_wff_source_apply_gate_controls _ 0 closingState gateState wire gate
  refine ⟨closing,after,wire,⟨2+n+1+1,current_wff_source_run_append original payloads (2+n+1) 1
    before closingState after toClose (.step 0 closingState after after close (.zero after))⟩,?_,?_,rfl,rfl,?_⟩
  · simpa only [after,closing] using
      (CurrentWffObjectRun.marker node code 0 payload children before.2.2.2.1 during.2.2.2.1 trees log wire miss shape objects)
  · exact controls.1
  · refine ⟨by simp [CurrentWffSourceResult,after],?_⟩
    have remaining : CurrentWffSourceRun original payloads 2 during after :=
      .step 1 during closingState after fetch (.step 0 closingState after after close (.zero after))
    obtain ⟨da,di,_⟩ := current_wff_source_run_available original payloads (2+n) before during start available hi
    have lifted := current_wff_source_cache_run_mono original payloads during after
      (current_wff_source_run_cache_frame original payloads 2 during after remaining da di)
      _ _ _ _ certificate
    obtain ⟨outputs,cached,selected⟩ := current_wff_source_apply_gate_cached_output
      (.inr (kind,payloads payload,wires)) 0 closingState gateState wire gate
    exact .marker node code payload kind children before.2.2.2.1 during.2.2.2.1 wires wire
      shape tag lifted ⟨outputs,cached,selected⟩

end CryptoQUBO
