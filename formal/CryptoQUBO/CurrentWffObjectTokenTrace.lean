module
public import CryptoQUBO.CurrentWffObjectOwnership
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Generator resumption executes EXACTLY the accepted source TokenPlan against
-- its current heap. Between resumptions a compiler close can clear an object.
-- This relation alone permits arbitrary clears; the theorem below constructs
-- only the ordered own-object clears of ObjectRun, not a guessed token stream.
inductive CurrentWffObjectTokenTrace {N : Nat} (original : Fin N → CurrentWffHeapShape N) :
    List (CurrentWffTokenTask N) → (Fin N → Option String) → List (CurrentWffToken N) →
      List (CurrentWffTokenTask N) → (Fin N → Option String) → Prop where
  | done : ∀ (tasks : List (CurrentWffTokenTask N)) (state : Fin N → Option String),
      CurrentWffObjectTokenTrace original tasks state [] tasks state
  | yield : ∀ (task : CurrentWffTokenTask N) (rest final : List (CurrentWffTokenTask N))
      (before after : Fin N → Option String) (tokens : List (CurrentWffToken N))
      (_tail : CurrentWffObjectTokenTrace original
        ((currentWffTokenPlan (currentWffReadHeap original before) task).2 ++ rest)
        before tokens final after),
      CurrentWffObjectTokenTrace original (task::rest) before
        ((currentWffTokenPlan (currentWffReadHeap original before) task).1::tokens) final after
  | clear : ∀ (node : Fin N) (wire : String) (tasks final : List (CurrentWffTokenTask N))
      (before after : Fin N → Option String) (tokens : List (CurrentWffToken N))
      (_tail : CurrentWffObjectTokenTrace original tasks (Function.update before node (some wire))
        tokens final after),
      CurrentWffObjectTokenTrace original tasks before tokens final after

theorem current_wff_object_token_trace_append {N : Nat}
    (original : Fin N → CurrentWffHeapShape N)
    (tasks middle final : List (CurrentWffTokenTask N))
    (before during after : Fin N → Option String)
    (first second : List (CurrentWffToken N))
    (a : CurrentWffObjectTokenTrace original tasks before first middle during)
    (b : CurrentWffObjectTokenTrace original middle during second final after) :
    CurrentWffObjectTokenTrace original tasks before (first++second) final after := by
  induction a with
  | done => exact b
  | yield task rest final before after tokens tail ih =>
    exact .yield task rest _ before _ _ (ih b)
  | clear node wire tasks final before after tokens tail ih =>
    exact .clear node wire tasks _ before _ _ (ih b)

def currentWffInstructionToken {N : Nat} : CurrentWffStackInstruction N → CurrentWffToken N
  | .token token => token
  | .marker node _ => .marker node

def currentWffStackTreeTokens {N : Nat} (tree : CurrentWffStackTree N) : List (CurrentWffToken N) :=
  (currentWffStackTreeCode tree).map currentWffInstructionToken

-- The full stack suffix is arbitrary: this is an exact interval of the shared
-- pending generator stack, not just a root-only or fresh-tree traversal result.
theorem current_wff_object_run_token_trace {N : Nat}
    (original : Fin N → CurrentWffHeapShape N)
    (job : CurrentWffObjectJob N) (before after : Fin N → Option String)
    (trees : List (CurrentWffStackTree N)) (log : List (Fin N × Option String))
    (run : CurrentWffObjectRun original job before trees after log)
    (rest : List (CurrentWffTokenTask N)) :
    CurrentWffObjectTokenTrace original
      ((currentWffObjectJobRoots job).map .expression ++ rest) before
      (trees.flatMap currentWffStackTreeTokens) rest after := by
  induction run generalizing rest with
  | cached node state wire hit =>
    simpa [currentWffObjectJobRoots,currentWffStackTreeTokens,currentWffStackTreeCode,
      currentWffInstructionToken,currentWffTokenPlan,currentWffReadHeap,hit] using
      (CurrentWffObjectTokenTrace.yield (original:=original) (.expression node) rest rest state state []
        (by simpa [currentWffTokenPlan,currentWffReadHeap,hit] using
          CurrentWffObjectTokenTrace.done (original:=original) rest state))
  | «variable» node state wire miss shape =>
    simpa [currentWffObjectJobRoots,currentWffStackTreeTokens,currentWffStackTreeCode,
      currentWffInstructionToken,currentWffTokenPlan,currentWffReadHeap,miss,shape] using
      (CurrentWffObjectTokenTrace.yield (original:=original) (.expression node) rest rest state state []
        (by simpa [currentWffTokenPlan,currentWffReadHeap,miss,shape] using
          CurrentWffObjectTokenTrace.done (original:=original) rest state))
  | constant node state value miss shape =>
    simpa [currentWffObjectJobRoots,currentWffStackTreeTokens,currentWffStackTreeCode,
      currentWffInstructionToken,currentWffTokenPlan,currentWffReadHeap,miss,shape] using
      (CurrentWffObjectTokenTrace.yield (original:=original) (.expression node) rest rest state state []
        (by simpa [currentWffTokenPlan,currentWffReadHeap,miss,shape] using
          CurrentWffObjectTokenTrace.done (original:=original) rest state))
  | negative node child before middle tree log wire miss shape childRun ih =>
    have childTrace := ih rest
    have clearTrace := CurrentWffObjectTokenTrace.clear (original:=original) node wire rest rest middle
      (Function.update middle node (some wire)) [] (.done _ _)
    have body := current_wff_object_token_trace_append original _ _ _ _ _ _ _ _ childTrace clearTrace
    have head := CurrentWffObjectTokenTrace.yield (original:=original) (.expression node) rest rest before
      (Function.update middle node (some wire)) (currentWffStackTreeTokens tree)
      (by simpa [currentWffTokenPlan,currentWffReadHeap,miss,shape,
          currentWffObjectJobRoots] using body)
    simpa [currentWffObjectJobRoots,currentWffStackTreeTokens,currentWffStackTreeCode,
      currentWffInstructionToken,currentWffTokenPlan,currentWffReadHeap,miss,shape] using head
  | binary node left right code before middle after a b la lb wire miss shape leftRun rightRun ihl ihr =>
    let finalState := Function.update after node (some wire)
    have clearTrace : CurrentWffObjectTokenTrace original rest after [] rest finalState :=
      .clear node wire _ _ _ _ _ (.done _ _)
    have closeTrace : CurrentWffObjectTokenTrace original (.emit (.rightParen node)::rest)
        after [.rightParen node] rest finalState :=
      .yield _ _ _ _ _ _ clearTrace
    have rightTrace := current_wff_object_token_trace_append original _ _ _ _ _ _ _ _
      (ihr (.emit (.rightParen node)::rest)) closeTrace
    have operatorTrace := CurrentWffObjectTokenTrace.yield (original:=original) (.emit (.binary code))
      (.expression right::.emit (.rightParen node)::rest) rest middle finalState _
      (by simpa [currentWffTokenPlan,currentWffObjectJobRoots] using rightTrace)
    have leftTrace := current_wff_object_token_trace_append original _ _ _ _ _ _ _ _
      (ihl (.emit (.binary code)::.expression right::.emit (.rightParen node)::rest)) operatorTrace
    have head := CurrentWffObjectTokenTrace.yield (original:=original) (.expression node) rest rest before finalState _
      (by simpa [currentWffTokenPlan,currentWffReadHeap,miss,shape,currentWffObjectJobRoots] using leftTrace)
    simpa [currentWffObjectJobRoots,currentWffStackTreeTokens,currentWffStackTreeCode,
      currentWffInstructionToken,currentWffTokenPlan,currentWffReadHeap,miss,shape,
      List.map_append,List.append_assoc,finalState] using head
  | marker node code index payload children before after trees log wire miss shape childRun ih =>
    let finalState := Function.update after node (some wire)
    have clearTrace : CurrentWffObjectTokenTrace original rest after [] rest finalState :=
      .clear node wire _ _ _ _ _ (.done _ _)
    have closeTrace : CurrentWffObjectTokenTrace original (.emit (.marker node)::rest)
        after [.marker node] rest finalState := .yield _ _ _ _ _ _ clearTrace
    have childrenTrace := current_wff_object_token_trace_append original _ _ _ _ _ _ _ _
      (ih (.emit (.marker node)::rest)) closeTrace
    have head := CurrentWffObjectTokenTrace.yield (original:=original) (.expression node) rest rest before finalState _
      (by simpa [currentWffTokenPlan,currentWffReadHeap,miss,shape,currentWffObjectJobRoots,
          List.append_assoc] using childrenTrace)
    simpa [currentWffObjectJobRoots,currentWffStackTreeTokens,currentWffStackTreeCode,
      currentWffInstructionToken,currentWffTokenPlan,currentWffReadHeap,miss,shape,
      List.map_append,List.map_flatMap,List.append_assoc,Function.comp_def,finalState,
      show currentWffStackTreeTokens = (fun t : CurrentWffStackTree N =>
        (currentWffStackTreeCode t).map currentWffInstructionToken) from rfl] using head
  | nil state => simpa [currentWffObjectJobRoots] using CurrentWffObjectTokenTrace.done (original:=original) rest state
  | cons node nodes before middle after tree trees headLog tailLog headRun tailRun ihh iht =>
    have trace := current_wff_object_token_trace_append original _ _ _ _ _ _ _ _
      (ihh (nodes.map .expression ++ rest)) (iht rest)
    simpa [currentWffObjectJobRoots,List.append_assoc] using trace

-- Unfused source phases. A close removes its delimiter and holds a variable;
-- the generator is NOT resumed until that variable has been fed. Constant
-- rewriting likewise holds its cached variable. Marker instructions carry the
-- actual live arity, justified by ObjectOwnership rather than guessed here.
def currentWffHeldStep {N : Nat} (names : Fin N → String) (constants : Bool → String) :
    CurrentWffStackInstruction N → List (CurrentWffToken N) →
      Option (Option (CurrentWffStackInstruction N) × List (CurrentWffToken N))
  | .token token,stack => match token with
    | .constant value => some (some (.token (.variable (constants value))),stack)
    | .variable wire => match stack with
      | .negative node::rest => some (none,.variable (names node)::rest)
      | _ => some (none,.variable wire::stack)
    | .rightParen node => match stack with
      | .variable _::.binary _::.variable _::.leftParen::rest =>
        some (some (.token (.variable (names node))),rest)
      | _ => none
    | .marker _ => none
    | _ => some (none,token::stack)
  | .marker node arity,stack => do
      let inputs ← currentWffStackPop arity stack
      match inputs.2 with
      | .leftParen::rest => pure (some (.token (.variable (names node))),rest)
      | _ => none

-- Two is a derived bound on micro-phases PER yielded token; it is not a bound
-- on expression size, traversal length, legal output counts or cache lifetime.
def currentWffHeldDrain {N : Nat} (names : Fin N → String) (constants : Bool → String) :
    Nat → Option (CurrentWffStackInstruction N) → List (CurrentWffToken N) →
      Option (List (CurrentWffToken N))
  | _,none,stack => some stack
  | 0,some _,_ => none
  | n+1,some instruction,stack => do
      let next ← currentWffHeldStep names constants instruction stack
      currentWffHeldDrain names constants n next.1 next.2

theorem current_wff_held_variable_drain {N : Nat}
    (names : Fin N → String) (constants : Bool → String) (wire : String)
    (stack : List (CurrentWffToken N)) :
    currentWffHeldDrain names constants 1 (some (.token (.variable wire))) stack =
      some (currentWffStackFeed names wire stack) := by
  cases stack with
  | nil => rfl
  | cons token rest => cases token <;> rfl

theorem current_wff_held_step_single_not {N : Nat}
    (names : Fin N → String) (constants : Bool → String) (wire : String)
    (inner outer : Fin N) (stack : List (CurrentWffToken N)) :
    currentWffHeldStep names constants (.token (.variable wire))
      (.negative inner::.negative outer::stack) =
      some (none,.variable (names inner)::.negative outer::stack) := rfl

theorem current_wff_held_drain_stack_step {N : Nat}
    (names : Fin N → String) (constants : Bool → String)
    (instruction : CurrentWffStackInstruction N) (stack : List (CurrentWffToken N)) :
    currentWffHeldDrain names constants 2 (some instruction) stack =
      currentWffStackStep names constants instruction stack := by
  cases instruction with
  | token token =>
    cases token with
    | «variable» wire =>
      cases stack with
      | nil => rfl
      | cons token rest => cases token <;> rfl
    | constant value =>
      change currentWffHeldDrain names constants 1 (some (.token (.variable (constants value)))) stack =
        some (currentWffStackFeed names (constants value) stack)
      exact current_wff_held_variable_drain names constants (constants value) stack
    | negative node => rfl
    | leftParen => rfl
    | binary code => rfl
    | marker node => rfl
    | rightParen node =>
      simp only [currentWffHeldDrain,currentWffHeldStep]
      split <;> simp_all [currentWffStackStep,current_wff_held_variable_drain]
  | marker node arity =>
    cases hp : currentWffStackPop arity stack with
    | none => simp [currentWffHeldDrain,currentWffHeldStep,currentWffStackStep,hp]
    | some inputs =>
      rcases inputs with ⟨wires,remaining⟩
      cases remaining with
      | nil => simp [currentWffHeldDrain,currentWffHeldStep,currentWffStackStep,hp]
      | cons token rest =>
        cases token <;> simp [currentWffHeldDrain,currentWffHeldStep,currentWffStackStep,hp]
        cases rest with
        | nil => rfl
        | cons head tail => cases head <;> rfl

def currentWffHeldRun {N : Nat} (names : Fin N → String) (constants : Bool → String) :
    List (CurrentWffStackInstruction N) → List (CurrentWffToken N) → Option (List (CurrentWffToken N))
  | [],stack => some stack
  | instruction::rest,stack => do
      let next ← currentWffHeldDrain names constants 2 (some instruction) stack
      currentWffHeldRun names constants rest next

theorem current_wff_held_run_stack_run {N : Nat}
    (names : Fin N → String) (constants : Bool → String)
    (code : List (CurrentWffStackInstruction N)) (stack : List (CurrentWffToken N)) :
    currentWffHeldRun names constants code stack = currentWffStackRun names constants code stack := by
  induction code generalizing stack with
  | nil => rfl
  | cons instruction code ih =>
    simp only [currentWffHeldRun,currentWffStackRun,current_wff_held_drain_stack_step]
    cases currentWffStackStep names constants instruction stack with
    | none => rfl
    | some next => exact ih next

-- One derived finite handshake witness, including changing shared heap reads,
-- stable active closing ownership, and the unfused compiler stack. This is a
-- syntactic result: actual gate/cache wire choices and semantic event coupling
-- are intentionally not smuggled in as a successful provider premise.
theorem current_wff_object_handshake_exists {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (original node) → rank child < rank node)
    (safe : CurrentWffHeapNoDoubleNot original)
    (names : Fin N → String) (constants : Bool → String)
    (node : Fin N) (before : Fin N → Option String) :
    ∃ tree after log,
      CurrentWffObjectRun original (.node node) before [tree] after log ∧
      (∀ rest, CurrentWffObjectTokenTrace original (.expression node::rest) before
        (currentWffStackTreeTokens tree) rest after) ∧
      (∀ record ∈ log, record.2 = none) ∧
      currentWffHeldRun names constants (currentWffStackTreeCode tree) [] =
        some [.variable (currentWffStackTreeWire names constants tree)] := by
  obtain ⟨tree,after,log,run⟩ := current_wff_object_node_total original rank acyclic names node before
  refine ⟨tree,after,log,run,?_,?_,?_⟩
  · intro rest
    simpa only [currentWffObjectJobRoots,List.map_cons,List.map_nil,List.cons_append,
      List.nil_append,List.flatMap_cons,List.flatMap_nil,List.append_nil] using
      current_wff_object_run_token_trace original _ _ _ _ _ run rest
  · exact current_wff_object_run_closing_uncompiled original rank acyclic _ _ _ _ _ run
  · rw [current_wff_held_run_stack_run]
    exact current_wff_object_run_stack_root original safe _ _ _ _ _ run names constants

end CryptoQUBO
