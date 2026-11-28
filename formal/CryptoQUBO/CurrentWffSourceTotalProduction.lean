module
public import CryptoQUBO.CurrentWffSourceMarkerProduction
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Precisely the logical subset implemented by the current partial source
-- machine. Other source recipes remain separate manuscript obligations.
def CurrentWffSourceLogicalHeap {N : Nat} (original : Fin N → CurrentWffHeapShape N) : Prop :=
  ∀ node code index payload children, original node = .marker code index payload children →
    index = 0 ∧ ∃ kind, currentWffSourceLogicalKind code = some kind

-- Discharges every recursive actual-child contract using the original DAG rank.
-- No successful run, wire provider or semantic correctness is a premise.
theorem current_wff_source_node_production_total {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (original node) → rank child < rank node)
    (safe : CurrentWffHeapNoDoubleNot original) (supported : CurrentWffSourceLogicalHeap original)
    (node : Fin N) (rest : List (CurrentWffTokenTask N)) (before : CurrentWffSourceState N Payload)
    (held : before.2.1 = none) (tasks : before.1 = .expression node::rest)
    (available : CurrentWffSourceAvailable original before)
    (hi : CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
      currentWffScalarLogicalRegisteredDeps before.2.2.2.2.1) :
    ∃ after tree wire log, CurrentWffSourceProduced original payloads node rest before after tree wire log := by
  suffices total : ∀ k, ∀ node, rank node = k → ∀ rest before,
      before.2.1 = none → before.1 = .expression node::rest →
      CurrentWffSourceAvailable original before →
      CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
        currentWffScalarLogicalRegisteredDeps before.2.2.2.2.1 →
      ∃ after tree wire log, CurrentWffSourceProduced original payloads node rest before after tree wire log
    from total _ node rfl rest before held tasks available hi
  intro k
  refine Nat.strongRecOn k ?_
  intro k ih node hn rest before held tasks available hi
  cases hit : before.2.2.2.1 node with
  | some wire =>
    obtain ⟨after,produced⟩ := current_wff_source_produce_variable original payloads node rest before wire held tasks
      (by simp [currentWffReadHeap,hit])
    exact ⟨after,.variable wire,wire,[],produced⟩
  | none =>
    have read : currentWffReadHeap original before.2.2.2.1 node = original node := by
      simp [currentWffReadHeap,hit]
    cases shape : original node with
    | «variable» wire =>
      obtain ⟨after,produced⟩ := current_wff_source_produce_variable original payloads node rest before wire held tasks (read.trans shape)
      exact ⟨after,.variable wire,wire,[],produced⟩
    | constant value =>
      obtain ⟨after,wire,produced⟩ := current_wff_source_produce_constant original payloads node rest before value held tasks (read.trans shape) available hi
      exact ⟨after,.constant value,wire,[],produced⟩
    | negative child =>
      have edge : rank child < k := by
        rw [← hn]; exact acyclic node child (by simp [shape,currentWffHeapChildren])
      have enterRun := current_wff_source_negative_prefix original payloads node child rest before held tasks (read.trans shape)
      obtain ⟨ca,ci,_⟩ := current_wff_source_run_available original payloads 2 before _ enterRun available hi
      obtain ⟨during,tree,input,log,childRun⟩ := ih (rank child) edge child rfl rest
        (currentWffSourceNegativeChild before node child rest) rfl rfl ca ci
      obtain ⟨_,after,wire,produced⟩ := current_wff_source_produce_negative_of_child original payloads rank acyclic safe
        node child rest before during tree input log held tasks (read.trans shape) available hi childRun
      exact ⟨after,.negative node tree,wire,log++[(node,none)],produced⟩
    | binary code left right =>
      have el : rank left < k := by
        rw [← hn]; exact acyclic node left (by simp [shape,currentWffHeapChildren])
      have er : rank right < k := by
        rw [← hn]; exact acyclic node right (by simp [shape,currentWffHeapChildren])
      let leftStart := currentWffSourceBinaryLeft before node code left right rest
      have enterRun := current_wff_source_binary_left_prefix original payloads node code left right rest before held tasks (read.trans shape)
      obtain ⟨sa,si,_⟩ := current_wff_source_run_available original payloads 2 before leftStart enterRun available hi
      obtain ⟨leftProduced,a,lw,la,lp⟩ := ih (rank left) el left rfl
        (.emit (.binary code)::.expression right::.emit (.rightParen node)::rest) leftStart rfl rfl sa si
      obtain ⟨leftDone,lc⟩ := current_wff_source_produced_complete original payloads left _ leftStart leftProduced a lw la lp rfl
      have leftCompleted := lc
      obtain ⟨⟨ln,lr⟩,_,lt,lh,_,_⟩ := lc
      obtain ⟨ma,mi,_⟩ := current_wff_source_run_available original payloads ln leftStart leftDone lr sa si
      let rightStart := currentWffSourceBinaryRight leftDone node code right rest
      have opcodeRun := current_wff_source_binary_right_prefix original payloads node code right rest leftDone lh lt
      obtain ⟨ra,ri,_⟩ := current_wff_source_run_available original payloads 2 leftDone rightStart opcodeRun ma mi
      obtain ⟨rightProduced,b,rw,lb,rp⟩ := ih (rank right) er right rfl
        (.emit (.rightParen node)::rest) rightStart rfl rfl ra ri
      obtain ⟨rightDone,rc⟩ := current_wff_source_produced_complete original payloads right _ rightStart rightProduced b rw lb rp rfl
      obtain ⟨_,after,wire,produced⟩ := current_wff_source_produce_binary_of_children original payloads rank acyclic
        node code left right rest before leftDone rightDone a b lw rw la lb held tasks (read.trans shape) available hi leftCompleted rc
      exact ⟨after,.binary node code a b,wire,la++lb++[(node,none)],produced⟩
    | marker code index payload children =>
      obtain ⟨indexZero,kind,tag⟩ := supported node code index payload children shape
      subst index
      let childStart := currentWffSourceMarkerChildren before node children rest
      have enterRun := current_wff_source_marker_children_prefix original payloads node code 0 payload children rest before held tasks (read.trans shape)
      obtain ⟨sa,si,_⟩ := current_wff_source_run_available original payloads 2 before childStart enterRun available hi
      obtain ⟨during,trees,wires,log,n,run,objects,dt,dh,ds,_tl,wl,_observed,certificate⟩ :=
        current_wff_source_produce_children original payloads children
          (fun child hc suffix state sh st av inv => ih (rank child)
            (by rw [← hn]; exact acyclic node child (by simpa [shape,currentWffHeapChildren] using hc))
            child rfl suffix state sh st av inv)
          (.emit (.marker node)::rest) childStart rfl rfl rfl sa si
      obtain ⟨_,after,wire,produced⟩ := current_wff_source_produce_marker_of_children original payloads rank acyclic
        node code payload kind children rest before during trees wires log n held tasks (read.trans shape) tag
        available hi run objects dt dh ds wl certificate
      exact ⟨after,.marker node trees,wire,log++[(node,none)],produced⟩

theorem current_wff_source_node_completion_total {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (original node) → rank child < rank node)
    (safe : CurrentWffHeapNoDoubleNot original) (supported : CurrentWffSourceLogicalHeap original)
    (node : Fin N) (rest : List (CurrentWffTokenTask N)) (before : CurrentWffSourceState N Payload)
    (held : before.2.1 = none) (tasks : before.1 = .expression node::rest)
    (plain : currentWffStackTopNot before.2.2.1 = false)
    (available : CurrentWffSourceAvailable original before)
    (hi : CurrentWffRegisteredCacheInvariant (currentWffScalarLogicalRecipe Payload)
      currentWffScalarLogicalRegisteredDeps before.2.2.2.2.1) :
    ∃ after tree wire log, CurrentWffSourceCompleted original payloads node rest before after tree wire log := by
  obtain ⟨during,tree,wire,log,produced⟩ := current_wff_source_node_production_total original payloads rank acyclic
    safe supported node rest before held tasks available hi
  obtain ⟨after,completed⟩ := current_wff_source_produced_complete original payloads node rest before during tree wire log produced plain
  exact ⟨after,tree,wire,log,completed⟩

-- A finite terminal source execution is now constructed, rather than assumed.
-- This supplies the accepted program/numeric theorem's previously conditional
-- run premise. Expression denotation and the caller's root unit are separate.
theorem current_wff_source_initial_terminal_numeric {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (original node) → rank child < rank node)
    (safe : CurrentWffHeapNoDoubleNot original) (supported : CurrentWffSourceLogicalHeap original)
    (node : Fin N) (reserved : Finset String)
    (covered : ∀ id wire, original id = .variable wire → wire ∈ reserved) :
    ∃ after tree wire log n,
      CurrentWffSourceRun original payloads n (currentWffSourceInitial Payload node reserved) after ∧
      CurrentWffObjectRun original (.node node) (fun _ => none) [tree] after.2.2.2.1 log ∧
      after.1 = [] ∧ after.2.1 = none ∧ after.2.2.1 = [.variable wire] ∧
      CurrentWffSourceResult after node tree wire ∧
      CurrentWffSourceCacheRun original payloads after (.node node) (fun _ => none) [wire] after.2.2.2.1 ∧
      CurrentWffSourceTerminal after ∧
      ∀ assignment : String → Bool, ∃ extended : String → Bool, ∃ numeric : Nat → Bool,
        (∀ name ∈ reserved, extended name = assignment name) ∧
        numeric = currentWffNumericAssignment after.2.2.2.2.1.2.1 extended ∧
        CurrentWffProgramNumericModel after.2.2.2.2.1 numeric ∧
        CurrentWffBlockCacheSatisfied (currentWffScalarLogicalRecipe Payload) extended after.2.2.2.2.1.1 ∧
        ∀ key outputs, after.2.2.2.2.1.1.2.1 key = some outputs →
          outputs.map extended = (currentWffScalarLogicalRecipe Payload).2.2 extended key := by
  obtain ⟨after,tree,wire,log,completed⟩ := current_wff_source_node_completion_total original payloads rank acyclic
    safe supported node [] (currentWffSourceInitial Payload node reserved) rfl rfl rfl
    (current_wff_source_initial_available original node reserved covered)
    (current_wff_registered_cache_initial _ _ reserved)
  obtain ⟨⟨n,run⟩,objects,tasks,held,stack,result,certificate⟩ := completed
  have finalStack : after.2.2.1 = [.variable wire] := stack
  exact ⟨after,tree,wire,log,n,run,objects,tasks,held,finalStack,result,certificate,
    ⟨tasks,held,wire,finalStack⟩,
    current_wff_source_initial_run_numeric_witness original payloads node reserved covered n after run⟩

end CryptoQUBO
