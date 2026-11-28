module
public import CryptoQUBO.CurrentWffSourceProduction
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def currentWffSourceBinaryLeft {N : Nat} {Payload : Type}
    (before : CurrentWffSourceState N Payload) (node : Fin N) (code : Fin 16)
    (left right : Fin N) (rest : List (CurrentWffTokenTask N)) : CurrentWffSourceState N Payload :=
  (.expression left::.emit (.binary code)::.expression right::.emit (.rightParen node)::rest,
    none,.leftParen::before.2.2.1,before.2.2.2.1,before.2.2.2.2.1,before.2.2.2.2.2)

def currentWffSourceBinaryRight {N : Nat} {Payload : Type}
    (leftDone : CurrentWffSourceState N Payload) (node : Fin N) (code : Fin 16)
    (right : Fin N) (rest : List (CurrentWffTokenTask N)) : CurrentWffSourceState N Payload :=
  (.expression right::.emit (.rightParen node)::rest,none,.binary code::leftDone.2.2.1,
    leftDone.2.2.2.1,leftDone.2.2.2.2.1,leftDone.2.2.2.2.2)

theorem current_wff_source_binary_left_prefix {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (node : Fin N) (code : Fin 16) (left right : Fin N) (rest : List (CurrentWffTokenTask N))
    (before : CurrentWffSourceState N Payload)
    (held : before.2.1 = none) (tasks : before.1 = .expression node::rest)
    (read : currentWffReadHeap original before.2.2.2.1 node = .binary code left right) :
    CurrentWffSourceRun original payloads 2 before
      (currentWffSourceBinaryLeft before node code left right rest) := by
  let fetched : CurrentWffSourceState N Payload :=
    (.expression left::.emit (.binary code)::.expression right::.emit (.rightParen node)::rest,
      some .leftParen,before.2.2.1,before.2.2.2.1,before.2.2.2.2.1,before.2.2.2.2.2)
  have fetch : currentWffSourceMicroStep original payloads before = some fetched := by
    rw [current_wff_source_fetch original payloads before (.expression node) rest held tasks]
    simp only [currentWffTokenPlan,read,List.cons_append,List.nil_append]
    rfl
  have push : currentWffSourceMicroStep original payloads fetched =
      some (currentWffSourceBinaryLeft before node code left right rest) := rfl
  exact .step 1 before fetched _ fetch (.step 0 fetched _ _ push (.zero _))

theorem current_wff_source_binary_right_prefix {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (node : Fin N) (code : Fin 16) (right : Fin N) (rest : List (CurrentWffTokenTask N))
    (leftDone : CurrentWffSourceState N Payload)
    (held : leftDone.2.1 = none)
    (tasks : leftDone.1 = .emit (.binary code)::.expression right::.emit (.rightParen node)::rest) :
    CurrentWffSourceRun original payloads 2 leftDone
      (currentWffSourceBinaryRight leftDone node code right rest) := by
  let fetched : CurrentWffSourceState N Payload :=
    (.expression right::.emit (.rightParen node)::rest,some (.binary code),leftDone.2.2.1,
      leftDone.2.2.2.1,leftDone.2.2.2.2.1,leftDone.2.2.2.2.2)
  have fetch : currentWffSourceMicroStep original payloads leftDone = some fetched := by
    rw [current_wff_source_fetch original payloads leftDone (.emit (.binary code)) _ held tasks]
    simp only [currentWffTokenPlan,List.nil_append]
    rfl
  have push : currentWffSourceMicroStep original payloads fetched =
      some (currentWffSourceBinaryRight leftDone node code right rest) := rfl
  exact .step 1 leftDone fetched _ fetch (.step 0 fetched _ _ push (.zero _))

-- Both recursive contracts contain their ACTUAL executions and ObjectRuns.
-- Their witnesses will be supplied by rank induction, not semantic providers.
theorem current_wff_source_produce_binary_of_children {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (original node) → rank child < rank node)
    (node : Fin N) (code : Fin 16) (left right : Fin N) (rest : List (CurrentWffTokenTask N))
    (before leftDone rightDone : CurrentWffSourceState N Payload)
    (a b : CurrentWffStackTree N) (lw rw : String) (la lb : List (Fin N × Option String))
    (held : before.2.1 = none) (tasks : before.1 = .expression node::rest)
    (read : currentWffReadHeap original before.2.2.2.1 node = .binary code left right)
    (available : CurrentWffSourceAvailable original before)
    (hi : CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
      currentWffScalarLogicalRegisteredDeps before.2.2.2.2.1)
    (leftRun : CurrentWffSourceCompleted original payloads left
      (.emit (.binary code)::.expression right::.emit (.rightParen node)::rest)
      (currentWffSourceBinaryLeft before node code left right rest) leftDone a lw la)
    (rightRun : CurrentWffSourceCompleted original payloads right (.emit (.rightParen node)::rest)
      (currentWffSourceBinaryRight leftDone node code right rest) rightDone b rw lb) :
    rightDone.2.2.2.1 node = none ∧
    ∃ after wire, CurrentWffSourceProduced original payloads node rest before after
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
  have lp := current_wff_source_binary_left_prefix original payloads node code left right rest before held tasks read
  have rp := current_wff_source_binary_right_prefix original payloads node code right rest leftDone lh lt
  have first := current_wff_source_run_append original payloads 2 ln before _ leftDone lp lrun
  have second := current_wff_source_run_append original payloads (2+ln) 2 before leftDone _ first rp
  have third := current_wff_source_run_append original payloads (2+ln+2) rn before _ rightDone second rrun
  have operandStack : rightDone.2.2.1 =
      .variable rw::.binary code::.variable lw::.leftParen::before.2.2.1 := by
    simpa only [currentWffSourceBinaryRight,ls,currentWffSourceBinaryLeft] using rs
  let closingState : CurrentWffSourceState N Payload :=
    (rest,some (.rightParen node),rightDone.2.2.1,rightDone.2.2.2.1,rightDone.2.2.2.2.1,rightDone.2.2.2.2.2)
  have fetch : currentWffSourceMicroStep original payloads rightDone = some closingState := by
    rw [current_wff_source_fetch original payloads rightDone (.emit (.rightParen node)) rest rh rt]
    simp only [currentWffTokenPlan,List.nil_append]
    rfl
  have toClose := current_wff_source_run_append original payloads (2+ln+2+rn) 1 before rightDone closingState third
    (.step 0 rightDone closingState closingState fetch (.zero closingState))
  obtain ⟨ca,ci,_⟩ := current_wff_source_run_available original payloads (2+ln+2+rn+1) before closingState
    toClose available hi
  have covered : currentWffSourceInputNames (Payload:=Payload) (.inl (.binary code lw rw)) ⊆
      closingState.2.2.2.2.1.1.2.2.2 := by
    intro wire hw
    simp only [currentWffSourceInputNames,currentWffScalarInputs,Finset.mem_insert,Finset.mem_singleton] at hw
    apply ca.2.2.1 wire
    rcases hw with rfl | rfl <;> simp [closingState,operandStack]
  obtain ⟨wire,gateState,gate,_,_,_,_⟩ := current_wff_source_apply_gate_registered
    (.inl (.binary code lw rw)) closingState ci covered
  let after : CurrentWffSourceState N Payload :=
    (gateState.1,some (.variable wire),before.2.2.1,Function.update rightDone.2.2.2.1 node (some wire),
      gateState.2.2.2.2.1,gateState.2.2.2.2.2)
  have close : currentWffSourceMicroStep original payloads closingState = some after := by
    have hh : closingState.2.1 = some (.rightParen node) := rfl
    have hs : closingState.2.2.1 = .variable rw::.binary code::.variable lw::.leftParen::before.2.2.1 := operandStack
    simp only [currentWffSourceMicroStep,hh,hs]
    rw [gate]
    rfl
  have controls := current_wff_source_apply_gate_controls _ 0 closingState gateState wire gate
  refine ⟨closing,after,wire,⟨2+ln+2+rn+1+1,current_wff_source_run_append original payloads (2+ln+2+rn+1) 1
    before closingState after toClose (.step 0 closingState after after close (.zero after))⟩,?_,?_,rfl,rfl,?_⟩
  · simpa only [after,currentWffSourceBinaryLeft,currentWffSourceBinaryRight,closing] using
      (CurrentWffObjectRun.binary node left right code before.2.2.2.1 leftDone.2.2.2.1 rightDone.2.2.2.1
        a b la lb wire miss shape lo ro)
  · exact controls.1
  · refine ⟨by simp [CurrentWffSourceResult,after],?_⟩
    have rightTail : CurrentWffSourceRun original payloads 2 rightDone after :=
      .step 1 rightDone closingState after fetch (.step 0 closingState after after close (.zero after))
    have leftDuring := current_wff_source_run_append original payloads 2 rn leftDone _ rightDone rp rrun
    have leftTail := current_wff_source_run_append original payloads (2+rn) 2 leftDone rightDone after leftDuring rightTail
    obtain ⟨lav,lin,_⟩ := current_wff_source_run_available original payloads (2+ln) before leftDone first available hi
    obtain ⟨rav,rin,_⟩ := current_wff_source_run_available original payloads (2+ln+2+rn) before rightDone third available hi
    have lc := current_wff_source_cache_run_mono original payloads leftDone after
      (current_wff_source_run_cache_frame original payloads (2+rn+2) leftDone after leftTail lav lin)
      _ _ _ _ leftCertificate
    have rc := current_wff_source_cache_run_mono original payloads rightDone after
      (current_wff_source_run_cache_frame original payloads 2 rightDone after rightTail rav rin)
      _ _ _ _ rightCertificate
    obtain ⟨outputs,cached,selected⟩ := current_wff_source_apply_gate_cached_output
      (.inl (.binary code lw rw)) 0 closingState gateState wire gate
    exact .binary node left right code before.2.2.2.1 leftDone.2.2.2.1 rightDone.2.2.2.1 lw rw wire
      shape lc rc ⟨outputs,cached,selected⟩

end CryptoQUBO
