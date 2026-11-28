module
public import CryptoQUBO.CurrentCnfPythonProgramGroupReturn
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Content state of the mutable set bound to `clauses`. Break is distinct from
-- normal completion, so the source for-else arm executes only on exhaustion.
inductive CurrentCnfPythonBucketFlow where
  | next : List CnfPythonFrozenClause → CurrentCnfPythonBucketFlow
  | breakLoop : List CnfPythonFrozenClause → CurrentCnfPythonBucketFlow

inductive CurrentCnfPythonBucketBody where
  | pass : CurrentCnfPythonBucketBody
  | addClause : CurrentCnfPythonBucketBody
  | breakLoop : CurrentCnfPythonBucketBody
  | sequence : CurrentCnfPythonBucketBody → CurrentCnfPythonBucketBody → CurrentCnfPythonBucketBody
  | ifSameKey : CurrentCnfPythonBucketBody → CurrentCnfPythonBucketBody → CurrentCnfPythonBucketBody

inductive CurrentCnfPythonBucketElse where
  | pass : CurrentCnfPythonBucketElse
  | appendSingleton : CurrentCnfPythonBucketElse

def currentCnfPythonBucketBodyEval (object : CnfPythonFrozenClause)
    (storedKey : Finset Nat) : CurrentCnfPythonBucketBody →
      List CnfPythonFrozenClause → CurrentCnfPythonBucketFlow
  | .pass, clauses => .next clauses
  | .addClause, clauses => .next (cnfPythonFrozenInsert object clauses)
  | .breakLoop, clauses => .breakLoop clauses
  | .sequence first second, clauses =>
      match currentCnfPythonBucketBodyEval object storedKey first clauses with
      | .next updated => currentCnfPythonBucketBodyEval object storedKey second updated
      | .breakLoop updated => .breakLoop updated
  | .ifSameKey yes no, clauses =>
      if storedKey = cnfFormmapClauseKey object.iteration then
        currentCnfPythonBucketBodyEval object storedKey yes clauses
      else currentCnfPythonBucketBodyEval object storedKey no clauses

def currentCnfPythonBucketForEval (body : CurrentCnfPythonBucketBody)
    (exhausted : CurrentCnfPythonBucketElse) (object : CnfPythonFrozenClause) :
    List CnfPythonFrozenBucket → List CnfPythonFrozenBucket
  | [] => match exhausted with
      | .pass => []
      | .appendSingleton => [(cnfFormmapClauseKey object.iteration, [object])]
  | (key, clauses) :: rest =>
      match currentCnfPythonBucketBodyEval object key body clauses with
      | .next updated => (key, updated) :: currentCnfPythonBucketForEval body exhausted object rest
      | .breakLoop updated => (key, updated) :: rest

def currentCnfPythonBucketInsertSourceBody : CurrentCnfPythonBucketBody :=
  .ifSameKey (.sequence .addClause .breakLoop) .pass

def currentCnfPythonBucketInsertSourceElse : CurrentCnfPythonBucketElse := .appendSingleton

theorem current_cnf_python_bucket_insert_body (object : CnfPythonFrozenClause)
    (key : Finset Nat) (clauses : List CnfPythonFrozenClause) :
    currentCnfPythonBucketBodyEval object key currentCnfPythonBucketInsertSourceBody clauses =
      if key = cnfFormmapClauseKey object.iteration then
        .breakLoop (cnfPythonFrozenInsert object clauses) else .next clauses := by
  unfold currentCnfPythonBucketInsertSourceBody currentCnfPythonBucketBodyEval
  split <;> rfl

theorem current_cnf_python_bucket_insert_program (object : CnfPythonFrozenClause)
    (buckets : List CnfPythonFrozenBucket) :
    currentCnfPythonBucketForEval currentCnfPythonBucketInsertSourceBody
      currentCnfPythonBucketInsertSourceElse object buckets = cnfPythonFrozenBucketInsert object buckets := by
  induction buckets with
  | nil => rfl
  | cons bucket rest ih =>
      rcases bucket with ⟨key, clauses⟩
      change (match currentCnfPythonBucketBodyEval object key
          currentCnfPythonBucketInsertSourceBody clauses with
        | .next updated => (key, updated) :: currentCnfPythonBucketForEval
            currentCnfPythonBucketInsertSourceBody currentCnfPythonBucketInsertSourceElse object rest
        | .breakLoop updated => (key, updated) :: rest) = _
      rw [current_cnf_python_bucket_insert_body]
      by_cases same : key = cnfFormmapClauseKey object.iteration
      · rw [ite_eq_left same]
        change (key, cnfPythonFrozenInsert object clauses) :: rest = _
        change _ = if key = cnfFormmapClauseKey object.iteration then _ else _
        exact (ite_eq_left same).symm
      · rw [ite_eq_right same]
        change (key, clauses) :: currentCnfPythonBucketForEval
          currentCnfPythonBucketInsertSourceBody currentCnfPythonBucketInsertSourceElse object rest = _
        change _ = if key = cnfFormmapClauseKey object.iteration then _ else _
        exact (congrArg (List.cons (α := CnfPythonFrozenBucket) (key, clauses)) ih).trans
          (ite_eq_right same).symm

def currentCnfPythonBucketBuildProgram : List CnfPythonFrozenClause →
    List CnfPythonFrozenBucket → List CnfPythonFrozenBucket
  | [], buckets => buckets
  | object :: rest, buckets => currentCnfPythonBucketBuildProgram rest
      (currentCnfPythonBucketForEval currentCnfPythonBucketInsertSourceBody
        currentCnfPythonBucketInsertSourceElse object buckets)

theorem current_cnf_python_bucket_build_program (objects : List CnfPythonFrozenClause)
    (buckets : List CnfPythonFrozenBucket) :
    currentCnfPythonBucketBuildProgram objects buckets = cnfPythonFrozenBucketBuild objects buckets := by
  induction objects generalizing buckets with
  | nil => rfl
  | cons object rest ih =>
      rw [currentCnfPythonBucketBuildProgram, current_cnf_python_bucket_insert_program,
        ih, cnfPythonFrozenBucketBuild]

end CryptoQUBO
