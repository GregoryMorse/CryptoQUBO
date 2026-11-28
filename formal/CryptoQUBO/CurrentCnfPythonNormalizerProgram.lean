module
public import CryptoQUBO.CurrentCnfPythonFallbackGroupReturn
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Preserve the distinction between a raw integer-clause iterable, a list of
-- existing immutable objects, and the comprehension's outer content set.
inductive CurrentCnfPythonNormValue where
  | integerClauses : List (List Int) → CurrentCnfPythonNormValue
  | frozenList : List CnfPythonFrozenClause → CurrentCnfPythonNormValue
  | frozenSet : List CnfPythonFrozenClause → CurrentCnfPythonNormValue

-- Typed AST constructors for the actual normalizer expression, with a
-- recursive evaluator rather than a supplied successful result.
inductive CurrentCnfPythonNormExpr where
  | argument : CurrentCnfPythonNormExpr
  | frozenComprehension : CurrentCnfPythonNormExpr → CurrentCnfPythonNormExpr
  | sortedByClauseKey : CurrentCnfPythonNormExpr → CurrentCnfPythonNormExpr

def currentCnfPythonFrozenSetTraversal (outerOrder : LinearOrder Nat)
    (objects : List CnfPythonFrozenClause) : List CnfPythonFrozenClause :=
  letI : LinearOrder Nat := outerOrder
  letI : LE Nat := outerOrder.toLE
  letI : LT Nat := outerOrder.toLT
  objects.mergeSort (fun a b => decide (a.identity ≤ b.identity))

def currentCnfPythonNormExprEval (orders : Nat → LinearOrder Int)
    (outerOrder : LinearOrder Nat) (argument : CurrentCnfPythonNormValue) :
    CurrentCnfPythonNormExpr → Option CurrentCnfPythonNormValue
  | .argument => some argument
  | .frozenComprehension iterable => do
      let value ← currentCnfPythonNormExprEval orders outerOrder argument iterable
      match value with
      | .integerClauses rows =>
          pure (.frozenSet (cnfPythonFrozenBuild (cnfPythonFreezeIntegerInput orders rows 0) []))
      | .frozenList objects | .frozenSet objects =>
          -- frozenset(existing_frozenset) retains the SAME immutable object.
          pure (.frozenSet (cnfPythonFrozenBuild objects []))
  | .sortedByClauseKey iterable => do
      let value ← currentCnfPythonNormExprEval orders outerOrder argument iterable
      match value with
      | .frozenSet objects =>
          pure (.frozenList (cnfPythonFrozenSourceSort
            (currentCnfPythonFrozenSetTraversal outerOrder objects)))
      | .frozenList objects => pure (.frozenList (cnfPythonFrozenSourceSort objects))
      | .integerClauses _ => none

-- sorted({frozenset(clause) for clause in cnf}, key=clause_sort_key)
-- Exact source AST-to-this-literal transcription still needs its checked intake.
def currentCnfPythonNormalizerSourceProgram : CurrentCnfPythonNormExpr :=
  .sortedByClauseKey (.frozenComprehension .argument)

theorem current_cnf_python_normalizer_program_integer_input
    (orders : Nat → LinearOrder Int) (outerOrder : LinearOrder Nat) (raw : List (List Int)) :
    currentCnfPythonNormExprEval orders outerOrder (.integerClauses raw)
      currentCnfPythonNormalizerSourceProgram =
        some (.frozenList (cnfPythonNormalizeIntegers orders outerOrder raw)) := by
  rfl

theorem current_cnf_python_normalizer_program_frozen_input
    (orders : Nat → LinearOrder Int) (outerOrder : LinearOrder Nat)
    (objects : List CnfPythonFrozenClause) :
    currentCnfPythonNormExprEval orders outerOrder (.frozenList objects)
      currentCnfPythonNormalizerSourceProgram =
        some (.frozenList (cnfPythonNormalizeFrozen outerOrder objects)) := by
  rfl

theorem current_cnf_python_normalizer_program_repeated
    (orders : Nat → LinearOrder Int) (first second : LinearOrder Nat) (raw : List (List Int)) :
    currentCnfPythonNormExprEval orders second
      (.frozenList (cnfPythonNormalizeIntegers orders first raw))
        currentCnfPythonNormalizerSourceProgram =
          some (.frozenList (cnfPythonNormalizeIntegers orders first raw)) := by
  rw [current_cnf_python_normalizer_program_frozen_input]
  change some (CurrentCnfPythonNormValue.frozenList (cnfPythonNormalizeFrozen second
    (cnfPythonNormalizeFrozen first (cnfPythonFreezeIntegerInput orders raw 0)))) = _
  rw [current_cnf_python_frozen_normalize_idempotent]
  rfl

end CryptoQUBO
