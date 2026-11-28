module
public import CryptoQUBO.OlderSharedClauses
@[expose] public section
namespace CryptoQUBO

def olderSharedSelectedPredicate (tag : Fin 8) (a b c : Bool) : Bool :=
  match tag.val with
  | 0 => olderSharedClause01Predicate a b c
  | 1 => olderSharedClause02Predicate a b c
  | 2 => olderSharedClause03Predicate a b c
  | 3 => olderSharedClause04Predicate a b c
  | 4 => olderSharedClause05Predicate a b c
  | 5 => olderSharedClause06Predicate a b c
  | 6 => olderSharedClause07Predicate a b c
  | _ => olderSharedClause08Predicate a b c

def olderSharedSelectedWitness (tag : Fin 8) (a b c : Bool) : Bool :=
  match tag.val with
  | 0 => olderSharedClause01Witness a b c
  | 1 => olderSharedClause02Witness a b c
  | 2 => olderSharedClause03Witness a b c
  | 3 => olderSharedClause04Witness a b c
  | 4 => olderSharedClause05Witness a b c
  | 5 => olderSharedClause06Witness a b c
  | 6 => olderSharedClause07Witness a b c
  | _ => olderSharedClause08Witness a b c

def olderSharedSelectedTerms (tag : Fin 8) : List (QTerm 4) :=
  match tag.val with
  | 0 => olderSharedClause01Terms
  | 1 => olderSharedClause02Terms
  | 2 => olderSharedClause03Terms
  | 3 => olderSharedClause04Terms
  | 4 => olderSharedClause05Terms
  | 5 => olderSharedClause06Terms
  | 6 => olderSharedClause07Terms
  | _ => olderSharedClause08Terms

def olderSharedSelectedQubo (tag : Fin 8) : Quadratic 4 :=
  termsCompile (olderSharedSelectedTerms tag)

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 8000 in
theorem older_shared_selected_cost (tag : Fin 8) (a b c s : Bool) :
    (if olderSharedSelectedPredicate tag a b c then 0 else 1) ≤
        (olderSharedSelectedQubo tag).eval (ternaryAuxiliaryAssignment a b c s) ∧
    (olderSharedSelectedQubo tag).eval (ternaryAuxiliaryAssignment a b c (a && !b)) =
      (if olderSharedSelectedPredicate tag a b c then 0 else 1) := by
  have h : ∀ tag : Fin 8, ∀ a b c s : Bool,
    (if olderSharedSelectedPredicate tag a b c then 0 else 1) ≤
        (olderSharedSelectedQubo tag).eval (ternaryAuxiliaryAssignment a b c s) ∧
    (olderSharedSelectedQubo tag).eval (ternaryAuxiliaryAssignment a b c (a && !b)) =
      (if olderSharedSelectedPredicate tag a b c then 0 else 1) := by decide
  exact h tag a b c s

theorem older_shared_selected_witness (tag : Fin 8) (a b c : Bool) :
    olderSharedSelectedWitness tag a b c = (a && !b) := by
  have h : ∀ tag : Fin 8, ∀ a b c : Bool,
    olderSharedSelectedWitness tag a b c = (a && !b) := by decide
  exact h tag a b c

end CryptoQUBO
