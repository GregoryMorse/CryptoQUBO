module
public import CryptoQUBO.CurrentWffMutableTokenBound
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- The marker token is annotated with the actual live arity read by the compiler.
-- Wires are symbolic here; no semantic property of a cache result is assumed.
inductive CurrentWffStackInstruction (N : Nat) where
  | token : CurrentWffToken N → CurrentWffStackInstruction N
  | marker : Fin N → Nat → CurrentWffStackInstruction N

def currentWffStackTopNot {N : Nat} : List (CurrentWffToken N) → Bool
  | .negative _ :: _ => true
  | _ => false

-- VARLIT's NOT branch replaces the top slot and advances the generator exactly
-- once; it does not repeatedly reduce a chain of adjacent NOTs.
def currentWffStackFeed {N : Nat} (names : Fin N → String) (wire : String) :
    List (CurrentWffToken N) → List (CurrentWffToken N)
  | .negative node :: rest => .variable (names node) :: rest
  | stack => .variable wire :: stack

-- This is source S[-arity:]/del followed by pop(), with a separate zero case.
-- The returned wires are in original input order; the source stack is reversed.
def currentWffStackPop {N : Nat} : Nat → List (CurrentWffToken N) →
    Option (List String × List (CurrentWffToken N))
  | 0,stack => some ([],stack)
  | n+1,.variable wire::rest => do
      let tail ← currentWffStackPop n rest
      pure (tail.1++[wire],tail.2)
  | _+1,_ => none

def currentWffStackStep {N : Nat} (names : Fin N → String) (constants : Bool → String) :
    CurrentWffStackInstruction N → List (CurrentWffToken N) → Option (List (CurrentWffToken N))
  | .token (.variable wire),stack => some (currentWffStackFeed names wire stack)
  | .token (.constant value),stack => some (currentWffStackFeed names (constants value) stack)
  | .token (.rightParen node),.variable _::.binary _::.variable _::.leftParen::rest =>
      some (currentWffStackFeed names (names node) rest)
  | .token (.rightParen _),_ => none
  | .token (.marker _),_ => none -- live arity annotation is required
  | .marker node arity,stack => do
      let inputs ← currentWffStackPop arity stack
      match inputs.2 with
      | .leftParen::rest => pure (currentWffStackFeed names (names node) rest)
      | _ => none
  | .token token,stack => some (token::stack)

def currentWffStackRun {N : Nat} (names : Fin N → String) (constants : Bool → String) :
    List (CurrentWffStackInstruction N) → List (CurrentWffToken N) → Option (List (CurrentWffToken N))
  | [],stack => some stack
  | code::rest,stack => do
      let next ← currentWffStackStep names constants code stack
      currentWffStackRun names constants rest next

theorem current_wff_stack_run_append {N : Nat} (names : Fin N → String) (constants : Bool → String)
    (a b : List (CurrentWffStackInstruction N)) (stack next : List (CurrentWffToken N))
    (ha : currentWffStackRun names constants a stack = some next) :
    currentWffStackRun names constants (a++b) stack = currentWffStackRun names constants b next := by
  induction a generalizing stack with
  | nil => simp only [currentWffStackRun,Option.some.injEq] at ha; subst next; rfl
  | cons x xs ih =>
    cases he : currentWffStackStep names constants x stack with
    | none => simp [currentWffStackRun,he] at ha
    | some mid =>
      simp only [List.cons_append,currentWffStackRun,he] at ha ⊢
      exact ih mid ha

theorem current_wff_stack_feed_plain {N : Nat} (names : Fin N → String) (wire : String)
    (stack : List (CurrentWffToken N)) (h : currentWffStackTopNot stack = false) :
    currentWffStackFeed names wire stack = .variable wire::stack := by
  cases stack with
  | nil => rfl
  | cons token rest => cases token <;> simp_all [currentWffStackTopNot,currentWffStackFeed]

theorem current_wff_stack_pop_values {N : Nat} (wires : List String) (stack : List (CurrentWffToken N)) :
    currentWffStackPop wires.length (wires.reverse.map .variable++stack) = some (wires,stack) := by
  induction wires using List.reverseRecOn with
  | nil => rfl
  | append_singleton wires wire ih =>
    simp only [List.length_append,List.length_singleton,List.reverse_append,List.reverse_singleton,
      List.map_cons,List.cons_append,List.nil_append]
    simp only [currentWffStackPop,ih]
    rfl

theorem current_wff_stack_marker_close {N : Nat} (names : Fin N → String) (constants : Bool → String)
    (node : Fin N) (wires : List String) (stack : List (CurrentWffToken N)) :
    currentWffStackStep names constants (.marker node wires.length)
      (wires.reverse.map .variable++(.leftParen::stack)) =
      some (currentWffStackFeed names (names node) stack) := by
  simp only [currentWffStackStep,current_wff_stack_pop_values]
  rfl

-- For these two actual source tokens the selected branch only appends to S and
-- advances phi. In particular, it neither collapses a node nor changes its children.
theorem current_wff_stack_opening_phase {N : Nat} (names : Fin N → String) (constants : Bool → String)
    (node : Fin N) (stack : List (CurrentWffToken N)) :
    currentWffStackStep names constants (.token .leftParen) stack = some (.leftParen::stack) ∧
    currentWffStackStep names constants (.token (.negative node)) stack = some (.negative node::stack) := by
  exact ⟨rfl,rfl⟩

inductive CurrentWffStackTree (N : Nat) where
  | variable : String → CurrentWffStackTree N
  | constant : Bool → CurrentWffStackTree N
  | negative : Fin N → CurrentWffStackTree N → CurrentWffStackTree N
  | binary : Fin N → Fin 16 → CurrentWffStackTree N → CurrentWffStackTree N → CurrentWffStackTree N
  | marker : Fin N → List (CurrentWffStackTree N) → CurrentWffStackTree N

def currentWffStackTreeNegative {N : Nat} : CurrentWffStackTree N → Bool
  | .negative _ _ => true
  | _ => false

def currentWffStackTreeSafe {N : Nat} : CurrentWffStackTree N → Prop
  | .negative _ child => currentWffStackTreeNegative child = false ∧ currentWffStackTreeSafe child
  | .binary _ _ a b => currentWffStackTreeSafe a ∧ currentWffStackTreeSafe b
  | .marker _ children => ∀ child ∈ children, currentWffStackTreeSafe child
  | _ => True
termination_by tree => sizeOf tree

def currentWffStackTreeWire {N : Nat} (names : Fin N → String) (constants : Bool → String) :
    CurrentWffStackTree N → String
  | .variable name => name
  | .constant value => constants value
  | .negative node _ => names node
  | .binary node _ _ _ => names node
  | .marker node _ => names node

def currentWffStackTreeCode {N : Nat} : CurrentWffStackTree N → List (CurrentWffStackInstruction N)
  | .variable wire => [.token (.variable wire)]
  | .constant value => [.token (.constant value)]
  | .negative node child => .token (.negative node)::currentWffStackTreeCode child
  | .binary node code a b => [.token .leftParen]++currentWffStackTreeCode a++[.token (.binary code)]++
      currentWffStackTreeCode b++[.token (.rightParen node)]
  | .marker node children => [.token .leftParen]++children.flatMap currentWffStackTreeCode++[.marker node children.length]
termination_by tree => sizeOf tree

-- Prefix validity is purely syntactic. No truth-valued provider, cache success
-- callback or assumed per-output theorem occurs in this complete stack contract.
theorem current_wff_stack_tree_complete {N : Nat} (names : Fin N → String) (constants : Bool → String)
    (tree : CurrentWffStackTree N) (safe : currentWffStackTreeSafe tree)
    (stack : List (CurrentWffToken N))
    (context : currentWffStackTreeNegative tree = true → currentWffStackTopNot stack = false) :
    currentWffStackRun names constants (currentWffStackTreeCode tree) stack =
      some (currentWffStackFeed names (currentWffStackTreeWire names constants tree) stack) := by
  cases ht : tree with
  | «variable» wire => rw [currentWffStackTreeCode]; rfl
  | constant value => rw [currentWffStackTreeCode]; rfl
  | negative node child =>
    simp only [ht,currentWffStackTreeSafe] at safe
    rw [ht] at context
    have hs := safe.2
    have hc : currentWffStackTreeNegative child = true →
        currentWffStackTopNot (.negative node::stack) = false := by
      intro h; have := safe.1; simp_all
    have ih := current_wff_stack_tree_complete names constants child hs (.negative node::stack) hc
    simp only [currentWffStackTreeCode,currentWffStackRun,currentWffStackStep,bind,Option.bind_some]
    rw [ih,currentWffStackFeed]
    rw [currentWffStackTreeWire,current_wff_stack_feed_plain names _ stack (context rfl)]
  | binary node code a b =>
    simp only [ht,currentWffStackTreeSafe] at safe
    have ha := current_wff_stack_tree_complete names constants a safe.1 (.leftParen::stack) (by simp [currentWffStackTopNot])
    have hb := current_wff_stack_tree_complete names constants b safe.2
      (.binary code::.variable (currentWffStackTreeWire names constants a)::.leftParen::stack)
      (by simp [currentWffStackTopNot])
    rw [current_wff_stack_feed_plain names _ _ (by rfl)] at ha hb
    simp only [currentWffStackTreeCode,List.cons_append,List.nil_append,List.append_assoc,currentWffStackRun,currentWffStackStep,bind,Option.bind_some]
    rw [current_wff_stack_run_append names constants _ _ _ _ ha]
    simp only [currentWffStackRun,currentWffStackStep,bind,Option.bind_some]
    rw [current_wff_stack_run_append names constants _ _ _ _ hb]
    rfl
  | marker node children =>
    simp only [ht,currentWffStackTreeSafe] at safe
    have hchildren : ∀ todo : List (CurrentWffStackTree N),
        (∀ child ∈ todo, child ∈ children) → ∀ base : List (CurrentWffToken N),
        currentWffStackTopNot base = false →
        currentWffStackRun names constants (todo.flatMap currentWffStackTreeCode) base =
          some ((todo.map (currentWffStackTreeWire names constants)).reverse.map .variable++base) := by
      intro todo hsub
      induction todo with
      | nil => intro base hp; rfl
      | cons child rest ih =>
        intro base hp
        have hm := hsub child (by simp)
        have hi := current_wff_stack_tree_complete names constants child (safe child hm) base (by intro _; exact hp)
        rw [current_wff_stack_feed_plain names _ _ hp] at hi
        simp only [List.flatMap_cons]
        rw [current_wff_stack_run_append names constants _ _ _ _ hi]
        have ht := ih (fun x hx => hsub x (by simp [hx]))
          (.variable (currentWffStackTreeWire names constants child)::base) (by rfl)
        rw [ht]
        simp only [List.map_cons,List.reverse_cons,List.map_append,List.map_cons,List.map_nil,
          List.append_assoc,List.cons_append,List.nil_append]
    have hc := hchildren children (by intro _ h; exact h) (.leftParen::stack) (by rfl)
    simp only [currentWffStackTreeCode,List.cons_append,List.nil_append,currentWffStackRun,currentWffStackStep,bind,Option.bind_some]
    rw [current_wff_stack_run_append names constants _ _ _ _ hc]
    have hm := current_wff_stack_marker_close names constants node
      (children.map (currentWffStackTreeWire names constants)) stack
    simp only [List.length_map] at hm
    simp only [currentWffStackRun,bind]
    rw [hm]
    rfl
termination_by sizeOf tree
decreasing_by
  all_goals subst tree
  all_goals simp_wf
  all_goals first | omega | (have hlt := List.sizeOf_lt_of_mem hm; omega)

theorem current_wff_stack_tree_root {N : Nat} (names : Fin N → String) (constants : Bool → String)
    (tree : CurrentWffStackTree N) (safe : currentWffStackTreeSafe tree) :
    currentWffStackRun names constants (currentWffStackTreeCode tree) [] =
      some [.variable (currentWffStackTreeWire names constants tree)] := by
  have h := current_wff_stack_tree_complete names constants tree safe [] (by intro _; rfl)
  simpa only [currentWffStackFeed] using h

end CryptoQUBO
