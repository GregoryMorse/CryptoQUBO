module
public import Std

/-! Complementation and basis conversion preserve signed Boolean tree
evaluation. The depth-budget recurrence bounds visits to every binary tree
prefix. These statements apply to all input widths, trees and assignments. -/

@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

abbrev Assignment (n : Nat) := Fin n → Bool

inductive BooleanGateKind where
  | orGate | andGate | xorGate
  deriving DecidableEq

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

def currentGenericPair (g : BooleanGateKind) (a b : Bool) : Bool :=
  match g with
  | .andGate => a && b
  | .orGate => a || b
  | .xorGate => a ^^ b

inductive CurrentGroupingExpr (n : Nat) where
  | constant (value : Bool)
  | literal (wire : Fin n) (negative : Bool)
  | branch (gate : BooleanGateKind) (left right : CurrentGroupingExpr n)

def currentGroupingEval {n : Nat} : CurrentGroupingExpr n → Assignment n → Bool
  | .constant v,_ => v
  | .literal w s,x => x w ^^ s
  | .branch g l r,x => currentGenericPair g (currentGroupingEval l x)
      (currentGroupingEval r x)

def currentGroupingComplement {n : Nat} : CurrentGroupingExpr n → CurrentGroupingExpr n
  | .constant v => .constant (!v)
  | .literal w s => .literal w (!s)
  | .branch .andGate l r => .branch .orGate
      (currentGroupingComplement l) (currentGroupingComplement r)
  | .branch .orGate l r => .branch .andGate
      (currentGroupingComplement l) (currentGroupingComplement r)
  | .branch .xorGate l r => .branch .xorGate (currentGroupingComplement l) r

theorem current_grouping_complement_eval {n : Nat} (e : CurrentGroupingExpr n)
    (x : Assignment n) : currentGroupingEval (currentGroupingComplement e) x =
      !(currentGroupingEval e x) := by
  induction e with
  | constant v => rfl
  | literal w s =>
    simp only [currentGroupingComplement,currentGroupingEval]
    cases x w <;> cases s <;> rfl
  | branch g l r il ir =>
    cases g <;> simp only [currentGroupingComplement,currentGroupingEval,il,ir]
    all_goals cases currentGroupingEval l x <;> cases currentGroupingEval r x <;> rfl

-- The preceding basis traversal supplies the shared canonical matcher.
inductive CurrentNotFreeExpr (n : Nat) where
  | constant (value : Bool)
  | input (wire : Fin n)
  | operation (op : Fin 5) (left right : CurrentNotFreeExpr n)

def currentNotFreeFromBasis {n : Nat} : BooleanBasisExpr n → CurrentNotFreeExpr n
  | .constant v => .constant v
  | .input w => .input w
  | .negate e => .operation 0 (currentNotFreeFromBasis e) (.constant false)
  | .conjoin l r => .operation 2 (currentNotFreeFromBasis l)
      (.operation 2 (currentNotFreeFromBasis l) (currentNotFreeFromBasis r))
  | .disjoin l r => .operation 0
      (.operation 0 (currentNotFreeFromBasis l) (currentNotFreeFromBasis r))
      (currentNotFreeFromBasis r)

def currentGroupingFromBasis {n : Nat} : BooleanBasisExpr n → CurrentGroupingExpr n
  | .constant v => .constant v
  | .input w => .literal w false
  | .negate e => currentGroupingComplement (currentGroupingFromBasis e)
  | .conjoin l r => .branch .andGate (currentGroupingFromBasis l) (currentGroupingFromBasis r)
  | .disjoin l r => .branch .orGate (currentGroupingFromBasis l) (currentGroupingFromBasis r)

theorem current_grouping_from_basis_eval {n : Nat} (e : BooleanBasisExpr n)
    (x : Assignment n) : currentGroupingEval (currentGroupingFromBasis e) x =
      booleanBasisEval e x := by
  induction e with
  | constant v => rfl
  | input w => simp [currentGroupingFromBasis,currentGroupingEval,booleanBasisEval]
  | negate e ih =>
    simp only [currentGroupingFromBasis,current_grouping_complement_eval,ih,booleanBasisEval]
  | conjoin l r il ir =>
    simp only [currentGroupingFromBasis,currentGroupingEval,currentGenericPair,il,ir,booleanBasisEval]
  | disjoin l r il ir =>
    simp only [currentGroupingFromBasis,currentGroupingEval,currentGenericPair,il,ir,booleanBasisEval]

inductive OlderDepthTree where
  | leaf : OlderDepthTree
  | branch : OlderDepthTree → OlderDepthTree → OlderDepthTree

def olderDepthVisits : Nat → OlderDepthTree → Nat
  | 0, _ => 0
  | _+1, .leaf => 1
  | depth+1, .branch left right => 1 + olderDepthVisits depth left + olderDepthVisits depth right

theorem older_depth_prefix_visit_bound (depth : Nat) (tree : OlderDepthTree) :
    olderDepthVisits depth tree + 1 ≤ 2^depth := by
  induction depth generalizing tree with
  | zero => simp [olderDepthVisits]
  | succ depth ih =>
    cases tree with
    | leaf =>
      have h := ih .leaf
      simp only [olderDepthVisits, Nat.pow_succ]
      omega
    | branch left right =>
      have hl := ih left
      have hr := ih right
      simp only [olderDepthVisits, Nat.pow_succ]
      omega

end CryptoQUBO
