module
public import CryptoQUBO.CurrentWffDecimalNames
public import CryptoQUBO.CurrentPesReservationIdentityCodec
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- A finite immutable WFF heap. IDs preserve sharing. Marker code, selected
-- output and payload identity remain present; tokenization does not interpret them.
inductive CurrentWffHeapShape (N : Nat) where
  | variable : String → CurrentWffHeapShape N
  | constant : Bool → CurrentWffHeapShape N
  | negative : Fin N → CurrentWffHeapShape N
  | binary : Fin 16 → Fin N → Fin N → CurrentWffHeapShape N
  | marker : Nat → Nat → Nat → List (Fin N) → CurrentWffHeapShape N

def currentWffHeapChildren {N : Nat} : CurrentWffHeapShape N → List (Fin N)
  | .negative child => [child]
  | .binary _ a b => [a,b]
  | .marker _ _ _ children => children
  | _ => []

inductive CurrentWffToken (N : Nat) where
  | variable : String → CurrentWffToken N
  | constant : Bool → CurrentWffToken N
  | negative : Fin N → CurrentWffToken N
  | leftParen : CurrentWffToken N
  | rightParen : Fin N → CurrentWffToken N
  | binary : Fin 16 → CurrentWffToken N
  | marker : Fin N → CurrentWffToken N

inductive CurrentWffTokenTask (N : Nat) where
  | expression : Fin N → CurrentWffTokenTask N
  | emit : CurrentWffToken N → CurrentWffTokenTask N

def currentWffFrozenTokens {N : Nat} (heap : Fin N → CurrentWffHeapShape N)
    (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (heap node) → rank child < rank node)
    (node : Fin N) : List (CurrentWffToken N) :=
  match _h : heap node with
  | .variable name => [.variable name]
  | .constant b => [.constant b]
  | .negative child => .negative node :: currentWffFrozenTokens heap rank acyclic child
  | .binary code a b => [.leftParen] ++ currentWffFrozenTokens heap rank acyclic a ++
      [.binary code] ++ currentWffFrozenTokens heap rank acyclic b ++ [.rightParen node]
  | .marker _ _ _ children => [.leftParen] ++
      children.attach.flatMap (fun child => currentWffFrozenTokens heap rank acyclic child.1) ++ [.marker node]
termination_by rank node
decreasing_by
  all_goals apply acyclic node
  all_goals simp_all [currentWffHeapChildren]
  all_goals exact Subtype.property _

def currentWffTokenTaskMeaning {N : Nat} (heap : Fin N → CurrentWffHeapShape N)
    (rank : Fin N → Nat) (acyclic : ∀ node child, child ∈ currentWffHeapChildren (heap node) → rank child < rank node) : CurrentWffTokenTask N → List (CurrentWffToken N)
  | .expression node => currentWffFrozenTokens heap rank acyclic node
  | .emit token => [token]

def currentWffTokenPendingMeaning {N : Nat} (heap : Fin N → CurrentWffHeapShape N)
    (rank : Fin N → Nat) (acyclic : ∀ node child, child ∈ currentWffHeapChildren (heap node) → rank child < rank node) (tasks : List (CurrentWffTokenTask N)) : List (CurrentWffToken N) :=
  tasks.flatMap (currentWffTokenTaskMeaning heap rank acyclic)

-- Source S.pop() is at the head here. Binary pushes right delimiter, right child,
-- opcode, left child in Python; reversed marker child pushes preserve input order.
def currentWffTokenPlan {N : Nat} (heap : Fin N → CurrentWffHeapShape N) :
    CurrentWffTokenTask N → CurrentWffToken N × List (CurrentWffTokenTask N)
  | .emit token => (token,[])
  | .expression node => match heap node with
    | .variable name => (.variable name,[])
    | .constant b => (.constant b,[])
    | .negative child => (.negative node,[.expression child])
    | .binary code a b => (.leftParen,[.expression a,.emit (.binary code),.expression b,.emit (.rightParen node)])
    | .marker _ _ _ children => (.leftParen,children.map .expression ++ [.emit (.marker node)])

theorem current_wff_token_plan_exact {N : Nat} (heap : Fin N → CurrentWffHeapShape N)
    (rank : Fin N → Nat) (acyclic : ∀ node child, child ∈ currentWffHeapChildren (heap node) → rank child < rank node) (task : CurrentWffTokenTask N) :
    currentWffTokenTaskMeaning heap rank acyclic task =
      (currentWffTokenPlan heap task).1 ::
        currentWffTokenPendingMeaning heap rank acyclic (currentWffTokenPlan heap task).2 := by
  cases task with
  | emit token => rfl
  | expression node =>
    simp only [currentWffTokenTaskMeaning]
    rw [currentWffFrozenTokens]
    split <;>
      simp_all [currentWffTokenPlan,currentWffTokenPendingMeaning,
        currentWffTokenTaskMeaning,Function.comp_def,
        List.flatMap_def,List.append_assoc]

theorem current_wff_token_plan_decreases {N : Nat} (heap : Fin N → CurrentWffHeapShape N)
    (rank : Fin N → Nat) (acyclic : ∀ node child, child ∈ currentWffHeapChildren (heap node) → rank child < rank node) (task : CurrentWffTokenTask N)
    (rest : List (CurrentWffTokenTask N)) :
    (currentWffTokenPendingMeaning heap rank acyclic ((currentWffTokenPlan heap task).2++rest)).length <
      (currentWffTokenPendingMeaning heap rank acyclic (task::rest)).length := by
  simp only [currentWffTokenPendingMeaning,List.flatMap_append,List.flatMap_cons,
    List.length_append]
  have h := congrArg List.length (current_wff_token_plan_exact heap rank acyclic task)
  simp only [List.length_cons] at h
  change _ < (currentWffTokenTaskMeaning heap rank acyclic task).length + _
  unfold currentWffTokenPendingMeaning at h
  omega

-- Total explicit source stack, not a supplied recursive traversal or bounded trace.
def currentWffFrozenTokenize {N : Nat} (heap : Fin N → CurrentWffHeapShape N)
    (rank : Fin N → Nat) (acyclic : ∀ node child, child ∈ currentWffHeapChildren (heap node) → rank child < rank node) (tasks : List (CurrentWffTokenTask N)) : List (CurrentWffToken N) :=
  match tasks with
  | [] => []
  | task::rest =>
    let plan := currentWffTokenPlan heap task
    plan.1 :: currentWffFrozenTokenize heap rank acyclic (plan.2++rest)
termination_by (currentWffTokenPendingMeaning heap rank acyclic tasks).length
decreasing_by exact current_wff_token_plan_decreases heap rank acyclic task rest

theorem current_wff_frozen_tokenize_exact {N : Nat} (heap : Fin N → CurrentWffHeapShape N)
    (rank : Fin N → Nat) (acyclic : ∀ node child, child ∈ currentWffHeapChildren (heap node) → rank child < rank node) (tasks : List (CurrentWffTokenTask N)) :
    currentWffFrozenTokenize heap rank acyclic tasks = currentWffTokenPendingMeaning heap rank acyclic tasks := by
  suffices h : ∀ n, ∀ pending, (currentWffTokenPendingMeaning heap rank acyclic pending).length = n →
      currentWffFrozenTokenize heap rank acyclic pending = currentWffTokenPendingMeaning heap rank acyclic pending
      from h _ tasks rfl
  intro n
  refine Nat.strongRecOn n ?_
  intro n ih pending hn
  cases pending with
  | nil => rw [currentWffFrozenTokenize]; rfl
  | cons task rest =>
    have hw := current_wff_token_plan_decreases heap rank acyclic task rest
    rw [hn] at hw
    rw [currentWffFrozenTokenize,ih _ hw _ rfl]
    simp only [currentWffTokenPendingMeaning,List.flatMap_append,List.flatMap_cons]
    rw [current_wff_token_plan_exact]
    rfl

theorem current_wff_frozen_tokenize_root {N : Nat} (heap : Fin N → CurrentWffHeapShape N)
    (rank : Fin N → Nat) (acyclic : ∀ node child, child ∈ currentWffHeapChildren (heap node) → rank child < rank node) (node : Fin N) :
    currentWffFrozenTokenize heap rank acyclic [.expression node] = currentWffFrozenTokens heap rank acyclic node := by
  rw [current_wff_frozen_tokenize_exact]
  simp only [currentWffTokenPendingMeaning,List.flatMap_cons,List.flatMap_nil,
    List.append_nil,currentWffTokenTaskMeaning]

theorem current_wff_frozen_empty_marker {N : Nat} (heap : Fin N → CurrentWffHeapShape N)
    (rank : Fin N → Nat) (acyclic : ∀ node child, child ∈ currentWffHeapChildren (heap node) → rank child < rank node) (node : Fin N) (code index payload : Nat)
    (h : heap node = .marker code index payload []) :
    currentWffFrozenTokenize heap rank acyclic [.expression node] = [.leftParen,.marker node] := by
  rw [current_wff_frozen_tokenize_root,currentWffFrozenTokens]
  split <;> simp_all

end CryptoQUBO
