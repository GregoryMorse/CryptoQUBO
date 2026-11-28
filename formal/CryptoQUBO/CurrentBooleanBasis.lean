module
public import CryptoQUBO.Basic
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

inductive BooleanBasisExpr (n : Nat) where
  | constant (value : Bool)
  | input (wire : Fin n)
  | negate (input : BooleanBasisExpr n)
  | conjoin (left right : BooleanBasisExpr n)
  | disjoin (left right : BooleanBasisExpr n)

def booleanBasisEval {n : Nat} : BooleanBasisExpr n → Assignment n → Bool
  | .constant value,_ => value
  | .input wire,x => x wire
  | .negate input,x => !booleanBasisEval input x
  | .conjoin left right,x => booleanBasisEval left x && booleanBasisEval right x
  | .disjoin left right,x => booleanBasisEval left x || booleanBasisEval right x

def booleanBasisRename {n m : Nat} (wires : Fin n → Fin m) :
    BooleanBasisExpr n → BooleanBasisExpr m
  | .constant value => .constant value
  | .input wire => .input (wires wire)
  | .negate input => .negate (booleanBasisRename wires input)
  | .conjoin left right => .conjoin (booleanBasisRename wires left) (booleanBasisRename wires right)
  | .disjoin left right => .disjoin (booleanBasisRename wires left) (booleanBasisRename wires right)

theorem boolean_basis_rename_eval {n m : Nat} (wires : Fin n → Fin m)
    (e : BooleanBasisExpr n) (x : Assignment m) :
    booleanBasisEval (booleanBasisRename wires e) x=booleanBasisEval e (fun i=>x (wires i)) := by
  induction e with
  | constant value => rfl
  | input wire => rfl
  | negate e ih => simp only [booleanBasisRename,booleanBasisEval,ih]
  | conjoin left right ihleft ihright =>
    simp only [booleanBasisRename,booleanBasisEval,ihleft,ihright]
  | disjoin left right ihleft ihright =>
    simp only [booleanBasisRename,booleanBasisEval,ihleft,ihright]

def booleanBasisFromFunction : (n : Nat) → (Assignment n → Bool) → BooleanBasisExpr n
  | 0,f => .constant (f Fin.elim0)
  | n+1,f =>
    .disjoin
      (.conjoin (.input 0)
        (booleanBasisRename Fin.succ
          (booleanBasisFromFunction n (fun x=>f (Fin.cases true x)))))
      (.conjoin (.negate (.input 0))
        (booleanBasisRename Fin.succ
          (booleanBasisFromFunction n (fun x=>f (Fin.cases false x)))))

theorem boolean_basis_head_tail (n : Nat) (x : Assignment (n+1)) :
    Fin.cases (x 0) (fun i=>x i.succ)=x := by
  funext i
  refine Fin.cases ?_ (fun j=>?_) i <;> rfl

theorem boolean_basis_from_function_eval (n : Nat) (f : Assignment n → Bool)
    (x : Assignment n) : booleanBasisEval (booleanBasisFromFunction n f) x=f x := by
  induction n with
  | zero =>
    have hx : x=Fin.elim0 := by funext i; exact Fin.elim0 i
    rw [hx]
    rfl
  | succ n ih =>
    simp only [booleanBasisFromFunction,booleanBasisEval,boolean_basis_rename_eval,ih]
    have hx := boolean_basis_head_tail n x
    cases hb : x 0 <;> simp only [Bool.false_and,Bool.true_and,Bool.not_false,
      Bool.not_true,Bool.false_or,Bool.or_false] <;>
      simpa only [hb] using congrArg f hx

def booleanBasisHasNoConstants {n : Nat} : BooleanBasisExpr n → Prop
  | .constant _ => False
  | .input _ => True
  | .negate input => booleanBasisHasNoConstants input
  | .conjoin left right => booleanBasisHasNoConstants left ∧ booleanBasisHasNoConstants right
  | .disjoin left right => booleanBasisHasNoConstants left ∧ booleanBasisHasNoConstants right

def booleanBasisRemoveConstants {n : Nat} (wire : Fin n) :
    BooleanBasisExpr n → BooleanBasisExpr n
  | .constant true => .disjoin (.input wire) (.negate (.input wire))
  | .constant false => .conjoin (.input wire) (.negate (.input wire))
  | .input i => .input i
  | .negate input => .negate (booleanBasisRemoveConstants wire input)
  | .conjoin left right =>
    .conjoin (booleanBasisRemoveConstants wire left) (booleanBasisRemoveConstants wire right)
  | .disjoin left right =>
    .disjoin (booleanBasisRemoveConstants wire left) (booleanBasisRemoveConstants wire right)

theorem boolean_basis_remove_constants_eval {n : Nat} (wire : Fin n)
    (e : BooleanBasisExpr n) (x : Assignment n) :
    booleanBasisEval (booleanBasisRemoveConstants wire e) x=booleanBasisEval e x := by
  induction e with
  | constant value =>
    cases value <;> cases hb : x wire <;>
      simp [booleanBasisRemoveConstants,booleanBasisEval,hb]
  | input i => rfl
  | negate e ih => simp only [booleanBasisRemoveConstants,booleanBasisEval,ih]
  | conjoin left right ihleft ihright =>
    simp only [booleanBasisRemoveConstants,booleanBasisEval,ihleft,ihright]
  | disjoin left right ihleft ihright =>
    simp only [booleanBasisRemoveConstants,booleanBasisEval,ihleft,ihright]

theorem boolean_basis_remove_constants_shape {n : Nat} (wire : Fin n)
    (e : BooleanBasisExpr n) :
    booleanBasisHasNoConstants (booleanBasisRemoveConstants wire e) := by
  induction e with
  | constant value => cases value <;> exact ⟨True.intro,True.intro⟩
  | input i => trivial
  | negate e ih => exact ih
  | conjoin left right ihleft ihright => exact ⟨ihleft,ihright⟩
  | disjoin left right ihleft ihright => exact ⟨ihleft,ihright⟩

theorem every_finite_boolean_function_has_and_or_not_basis (n : Nat)
    (f : Assignment n → Bool) :
    ∃ e : BooleanBasisExpr n,∀ x,booleanBasisEval e x=f x :=
  ⟨booleanBasisFromFunction n f,boolean_basis_from_function_eval n f⟩

theorem every_positive_width_boolean_function_has_constant_free_and_or_not_basis
    (n : Nat) (hn : 0<n) (f : Assignment n → Bool) :
    ∃ e : BooleanBasisExpr n,booleanBasisHasNoConstants e ∧
      ∀ x,booleanBasisEval e x=f x := by
  let wire : Fin n := ⟨0,hn⟩
  refine ⟨booleanBasisRemoveConstants wire (booleanBasisFromFunction n f),
    boolean_basis_remove_constants_shape wire _,?_⟩
  intro x
  rw [boolean_basis_remove_constants_eval,boolean_basis_from_function_eval]

def currentElementaryOperation (op : Fin 11) (a b : Bool) : Bool :=
  match op.val with
  | 0 => !a
  | 1 => a && b
  | 2 => a || b
  | 3 => !(a && b)
  | 4 => !(a || b)
  | 5 => a ^^ b
  | 6 => !(a ^^ b)
  | 7 => !a || b
  | 8 => a && !b
  | 9 => a || !b
  | _ => b && !a

def currentElementaryBinaryEquivalent (op : Fin 11) (a b : Bool) : Bool :=
  match op.val with
  | 0 => !a
  | 1 => a && b
  | 2 => a || b
  | 3 => !a || !b
  | 4 => !a && !b
  | 5 => (a || b) && (!a || !b)
  | 6 => (a || !b) && (!a || b)
  | 7 => !a || b
  | 8 => a && !b
  | 9 => a || !b
  | _ => b && !a

theorem current_elementary_binary_equivalents_exact (op : Fin 11) (a b : Bool) :
    currentElementaryOperation op a b=currentElementaryBinaryEquivalent op a b := by
  have h : ∀ op : Fin 11,∀ a b : Bool,
    currentElementaryOperation op a b=currentElementaryBinaryEquivalent op a b := by decide
  exact h op a b

def booleanBasisPushNegations {n : Nat} : Bool → BooleanBasisExpr n → BooleanBasisExpr n
  | negative,.constant value => .constant (value ^^ negative)
  | negative,.input wire => if negative then .negate (.input wire) else .input wire
  | negative,.negate input => booleanBasisPushNegations (!negative) input
  | false,.conjoin left right =>
    .conjoin (booleanBasisPushNegations false left) (booleanBasisPushNegations false right)
  | true,.conjoin left right =>
    .disjoin (booleanBasisPushNegations true left) (booleanBasisPushNegations true right)
  | false,.disjoin left right =>
    .disjoin (booleanBasisPushNegations false left) (booleanBasisPushNegations false right)
  | true,.disjoin left right =>
    .conjoin (booleanBasisPushNegations true left) (booleanBasisPushNegations true right)

def booleanBasisNegationsOnlyAtLiterals {n : Nat} : BooleanBasisExpr n → Prop
  | .constant _ => True
  | .input _ => True
  | .negate (.input _) => True
  | .negate _ => False
  | .conjoin left right =>
    booleanBasisNegationsOnlyAtLiterals left ∧ booleanBasisNegationsOnlyAtLiterals right
  | .disjoin left right =>
    booleanBasisNegationsOnlyAtLiterals left ∧ booleanBasisNegationsOnlyAtLiterals right

theorem boolean_basis_push_negations_eval {n : Nat} (e : BooleanBasisExpr n)
    (negative : Bool) (x : Assignment n) :
    booleanBasisEval (booleanBasisPushNegations negative e) x=
      (if negative then !booleanBasisEval e x else booleanBasisEval e x) := by
  induction e generalizing negative with
  | constant value => cases negative <;> cases value <;> rfl
  | input wire => cases negative <;> rfl
  | negate e ih =>
    cases negative <;> simp [booleanBasisPushNegations,booleanBasisEval,ih]
  | conjoin left right ihleft ihright =>
    cases negative <;> simp [booleanBasisPushNegations,booleanBasisEval,ihleft,ihright]
  | disjoin left right ihleft ihright =>
    cases negative <;> simp [booleanBasisPushNegations,booleanBasisEval,ihleft,ihright]

theorem boolean_basis_push_negations_shape {n : Nat} (e : BooleanBasisExpr n)
    (negative : Bool) :
    booleanBasisNegationsOnlyAtLiterals (booleanBasisPushNegations negative e) := by
  induction e generalizing negative with
  | constant value => trivial
  | input wire => cases negative <;> trivial
  | negate e ih => exact ih (!negative)
  | conjoin left right ihleft ihright =>
    cases negative <;> exact ⟨ihleft _,ihright _⟩
  | disjoin left right ihleft ihright =>
    cases negative <;> exact ⟨ihleft _,ihright _⟩

theorem boolean_basis_remove_constants_preserves_literal_negations {n : Nat}
    (wire : Fin n) (e : BooleanBasisExpr n)
    (h : booleanBasisNegationsOnlyAtLiterals e) :
    booleanBasisNegationsOnlyAtLiterals (booleanBasisRemoveConstants wire e) := by
  induction e with
  | constant value => cases value <;> exact ⟨True.intro,True.intro⟩
  | input i => trivial
  | negate e ih =>
    cases e <;> simp_all [booleanBasisNegationsOnlyAtLiterals,booleanBasisRemoveConstants]
  | conjoin left right ihleft ihright => exact ⟨ihleft h.1,ihright h.2⟩
  | disjoin left right ihleft ihright => exact ⟨ihleft h.1,ihright h.2⟩

theorem every_positive_width_boolean_function_has_and_or_of_signed_literals
    (n : Nat) (hn : 0<n) (f : Assignment n → Bool) :
    ∃ e : BooleanBasisExpr n,booleanBasisHasNoConstants e ∧
      booleanBasisNegationsOnlyAtLiterals e ∧ ∀ x,booleanBasisEval e x=f x := by
  let wire : Fin n := ⟨0,hn⟩
  let normal:=booleanBasisPushNegations false (booleanBasisFromFunction n f)
  refine ⟨booleanBasisRemoveConstants wire normal,
    boolean_basis_remove_constants_shape wire _,?_,?_⟩
  · exact boolean_basis_remove_constants_preserves_literal_negations wire normal
      (boolean_basis_push_negations_shape _ false)
  · intro x
    rw [boolean_basis_remove_constants_eval]
    unfold normal
    rw [boolean_basis_push_negations_eval]
    exact boolean_basis_from_function_eval n f x

theorem current_xnor_xor_true (a b : Bool) :
    currentElementaryOperation 6 a b=((a ^^ b) ^^ true) := by
  cases a <;> cases b <;> rfl

theorem current_two_xnor_constants_cancel (a b c d : Bool) :
    (currentElementaryOperation 6 a b ^^ currentElementaryOperation 6 c d)=
      (((a ^^ b) ^^ c) ^^ d) := by
  cases a <;> cases b <;> cases c <;> cases d <;> rfl

theorem current_conjunction_nimply_flatten (a b c : Bool) :
    (a && currentElementaryOperation 8 b c)=((a && b) && !c) := by
  cases a <;> cases b <;> cases c <;> rfl

end CryptoQUBO
