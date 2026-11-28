module
public import CryptoQUBO.CurrentCnfPythonBucketInsertProgram
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

inductive CurrentCnfPythonScanBody where
  | pass : CurrentCnfPythonScanBody
  | extendSorted : CurrentCnfPythonScanBody
  | keepBucket : CurrentCnfPythonScanBody
  | sequence : CurrentCnfPythonScanBody → CurrentCnfPythonScanBody → CurrentCnfPythonScanBody
  | ifSubset : CurrentCnfPythonScanBody → CurrentCnfPythonScanBody → CurrentCnfPythonScanBody

def currentCnfPythonScanBodyEval (formmap key : Finset Nat)
    (clauses : List CnfPythonFrozenClause) : CurrentCnfPythonScanBody →
    List CnfPythonFrozenClause → List CnfPythonFrozenBucket →
      List CnfPythonFrozenClause × List CnfPythonFrozenBucket
  | .pass, group, kept => (group, kept)
  | .extendSorted, group, kept => (group ++ cnfPythonFrozenSourceSort clauses, kept)
  | .keepBucket, group, kept =>
      (group, List.append (α := CnfPythonFrozenBucket) kept [(key, clauses)])
  | .sequence first second, group, kept =>
      let updated := currentCnfPythonScanBodyEval formmap key clauses first group kept
      currentCnfPythonScanBodyEval formmap key clauses second updated.1 updated.2
  | .ifSubset yes no, group, kept =>
      if key ⊆ formmap then currentCnfPythonScanBodyEval formmap key clauses yes group kept
      else currentCnfPythonScanBodyEval formmap key clauses no group kept

def currentCnfPythonScanForEval (body : CurrentCnfPythonScanBody) (formmap : Finset Nat) :
    List CnfPythonFrozenBucket → List CnfPythonFrozenClause → List CnfPythonFrozenBucket →
      List CnfPythonFrozenClause × List CnfPythonFrozenBucket
  | [], group, kept => (group, kept)
  | (key, clauses) :: rest, group, kept =>
      let updated := currentCnfPythonScanBodyEval formmap key clauses body group kept
      currentCnfPythonScanForEval body formmap rest updated.1 updated.2

def currentCnfPythonScanSourceBody : CurrentCnfPythonScanBody :=
  .ifSubset .extendSorted .keepBucket

theorem current_cnf_python_scan_source_body (formmap key : Finset Nat)
    (clauses group : List CnfPythonFrozenClause) (kept : List CnfPythonFrozenBucket) :
    currentCnfPythonScanBodyEval formmap key clauses currentCnfPythonScanSourceBody group kept =
      if key ⊆ formmap then (group ++ cnfPythonFrozenSourceSort clauses, kept)
      else (group, List.append (α := CnfPythonFrozenBucket) kept [(key, clauses)]) := by
  rfl

theorem current_cnf_python_scan_program (formmap : Finset Nat)
    (buckets : List CnfPythonFrozenBucket) (group : List CnfPythonFrozenClause)
    (kept : List CnfPythonFrozenBucket) :
    currentCnfPythonScanForEval currentCnfPythonScanSourceBody formmap buckets group kept =
      cnfPythonFrozenBucketScan formmap buckets group kept := by
  induction buckets generalizing group kept with
  | nil => rfl
  | cons bucket rest ih =>
      rcases bucket with ⟨key, clauses⟩
      change currentCnfPythonScanForEval currentCnfPythonScanSourceBody formmap rest
          (currentCnfPythonScanBodyEval formmap key clauses currentCnfPythonScanSourceBody group kept).1
          (currentCnfPythonScanBodyEval formmap key clauses currentCnfPythonScanSourceBody group kept).2 = _
      rw [current_cnf_python_scan_source_body]
      by_cases selected : key ⊆ formmap
      · rw [ite_eq_left selected]
        have step : cnfPythonFrozenBucketScan formmap ((key, clauses) :: rest) group kept =
            cnfPythonFrozenBucketScan formmap rest (group ++ cnfPythonFrozenSourceSort clauses) kept := by
          change (if key ⊆ formmap then _ else _) = _
          exact ite_eq_left selected
        exact (ih (group ++ cnfPythonFrozenSourceSort clauses) kept).trans step.symm
      · rw [ite_eq_right selected]
        have step : cnfPythonFrozenBucketScan formmap ((key, clauses) :: rest) group kept =
            cnfPythonFrozenBucketScan formmap rest group
              (List.append (α := CnfPythonFrozenBucket) kept [(key, clauses)]) := by
          change (if key ⊆ formmap then _ else _) = _
          exact ite_eq_right selected
        exact (ih group (List.append (α := CnfPythonFrozenBucket) kept [(key, clauses)])).trans step.symm

-- Each source formmap iteration starts empty group/kept, assigns remaining=kept,
-- and appends the completed group before the next iteration.
def currentCnfPythonFinderProgram : List (Finset Nat) → List CnfPythonFrozenBucket →
    List (List CnfPythonFrozenClause) × List CnfPythonFrozenBucket
  | [], buckets => ([], buckets)
  | formmap :: formmaps, buckets =>
      let scanned := currentCnfPythonScanForEval currentCnfPythonScanSourceBody formmap buckets [] []
      let later := currentCnfPythonFinderProgram formmaps scanned.2
      (scanned.1 :: later.1, later.2)

theorem current_cnf_python_finder_program (formmaps : List (Finset Nat))
    (buckets : List CnfPythonFrozenBucket) :
    currentCnfPythonFinderProgram formmaps buckets = cnfPythonFrozenBucketFind formmaps buckets := by
  induction formmaps generalizing buckets with
  | nil => rfl
  | cons formmap rest ih =>
      rw [currentCnfPythonFinderProgram, current_cnf_python_scan_program, ih,
        cnfPythonFrozenBucketFind]

end CryptoQUBO
