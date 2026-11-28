module
public import CryptoQUBO.CurrentCnfPythonFrozenBucketBuild
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_python_frozen_source_sort_decode (objects : List CnfPythonFrozenClause) :
    (cnfPythonFrozenSourceSort objects).map CnfPythonFrozenClause.iteration =
      cnfSourceClauseSort (objects.map CnfPythonFrozenClause.iteration) := by
  exact List.map_mergeSort (fun _ _ _ _ => rfl)

-- Exact fallback loop state: extend group for a subset key, otherwise append
-- the SAME bucket to kept. Both accumulators retain their source order.
def cnfPythonFrozenBucketScan (formmap : Finset Nat) : List CnfPythonFrozenBucket →
    List CnfPythonFrozenClause → List CnfPythonFrozenBucket →
      List CnfPythonFrozenClause × List CnfPythonFrozenBucket
  | [], group, kept => (group, kept)
  | bucket :: rest, group, kept =>
      if bucket.1 ⊆ formmap then
        cnfPythonFrozenBucketScan formmap rest
          (group ++ cnfPythonFrozenSourceSort bucket.2) kept
      else cnfPythonFrozenBucketScan formmap rest group (kept ++ [bucket])

theorem current_cnf_python_frozen_bucket_scan_decode (formmap : Finset Nat)
    (buckets : List CnfPythonFrozenBucket) (group : List CnfPythonFrozenClause)
    (kept : List CnfPythonFrozenBucket) :
    let scanned := cnfPythonFrozenBucketScan formmap buckets group kept
    scanned.1.map CnfPythonFrozenClause.iteration =
      group.map CnfPythonFrozenClause.iteration ++
        ((cnfPythonFrozenBucketDecode buckets).filter (cnfFormmapBucketSelected formmap)).flatMap
          (fun bucket => cnfSourceClauseSort bucket.2) ∧
    cnfPythonFrozenBucketDecode scanned.2 = cnfPythonFrozenBucketDecode kept ++
      (cnfPythonFrozenBucketDecode buckets).filter (fun bucket => !cnfFormmapBucketSelected formmap bucket) := by
  induction buckets generalizing group kept with
  | nil =>
      change group.map CnfPythonFrozenClause.iteration = _ ∧
        cnfPythonFrozenBucketDecode kept = _
      simp only [cnfPythonFrozenBucketDecode, List.map_nil, List.filter_nil,
        List.flatMap_nil, List.append_nil, and_self]
  | cons bucket rest ih =>
      rcases bucket with ⟨key, clauses⟩
      have decodeCons : cnfPythonFrozenBucketDecode ((key, clauses) :: rest) =
          (key, clauses.map CnfPythonFrozenClause.iteration) :: cnfPythonFrozenBucketDecode rest := rfl
      by_cases selected : key ⊆ formmap
      · have step : cnfPythonFrozenBucketScan formmap ((key, clauses) :: rest) group kept =
            cnfPythonFrozenBucketScan formmap rest (group ++ cnfPythonFrozenSourceSort clauses) kept := by
          change (if key ⊆ formmap then _ else _) = _
          exact ite_eq_left selected
        dsimp only
        rw [step]
        have next := ih (group ++ cnfPythonFrozenSourceSort clauses) kept
        simpa only [decodeCons, List.map_append,
          List.filter_cons, cnfFormmapBucketSelected, selected, decide_true, Bool.not_true,
          Bool.true_eq, ite_true, Bool.false_eq_true, ite_false, List.flatMap_cons,
          current_cnf_python_frozen_source_sort_decode, List.append_assoc] using next
      · have step : cnfPythonFrozenBucketScan formmap ((key, clauses) :: rest) group kept =
            cnfPythonFrozenBucketScan formmap rest group
              (List.append (α := CnfPythonFrozenBucket) kept [⟨key, clauses⟩]) := by
          change (if key ⊆ formmap then _ else _) = _
          exact ite_eq_right selected
        dsimp only
        rw [step]
        have next := ih group (List.append (α := CnfPythonFrozenBucket) kept [⟨key, clauses⟩])
        have decodeKept : cnfPythonFrozenBucketDecode
              (List.append (α := CnfPythonFrozenBucket) kept [⟨key, clauses⟩]) =
            cnfPythonFrozenBucketDecode kept ++ [(key, clauses.map CnfPythonFrozenClause.iteration)] :=
          List.map_append
        simpa only [decodeCons, decodeKept,
          List.filter_cons, cnfFormmapBucketSelected, selected, decide_false, Bool.not_false,
          Bool.true_eq, ite_true, Bool.false_eq_true, ite_false, List.append_assoc,
          List.singleton_append] using next

def cnfPythonFrozenBucketFind : List (Finset Nat) → List CnfPythonFrozenBucket →
    List (List CnfPythonFrozenClause) × List CnfPythonFrozenBucket
  | [], buckets => ([], buckets)
  | formmap :: formmaps, buckets =>
      let scanned := cnfPythonFrozenBucketScan formmap buckets [] []
      let later := cnfPythonFrozenBucketFind formmaps scanned.2
      (scanned.1 :: later.1, later.2)

theorem current_cnf_python_frozen_bucket_find_decode (formmaps : List (Finset Nat))
    (buckets : List CnfPythonFrozenBucket) :
    let found := cnfPythonFrozenBucketFind formmaps buckets
    (found.1.map (List.map CnfPythonFrozenClause.iteration), cnfPythonFrozenBucketDecode found.2) =
      cnfFormmapBucketFind (cnfSourceBucketOrder false) cnfSourceClauseSort formmaps
        (cnfPythonFrozenBucketDecode buckets) := by
  induction formmaps generalizing buckets with
  | nil => rfl
  | cons formmap rest ih =>
      have scan := current_cnf_python_frozen_bucket_scan_decode formmap buckets [] []
      change _ = [] ++ _ ∧ _ = [] ++ _ at scan
      simp only [List.nil_append] at scan
      have later := ih (cnfPythonFrozenBucketScan formmap buckets [] []).2
      have first := congrArg Prod.fst later
      have second := congrArg Prod.snd later
      dsimp only at first second
      rw [scan.2] at first second
      simp only [cnfPythonFrozenBucketFind, List.map_cons, cnfFormmapBucketFind,
        cnfSourceBucketOrder, Bool.false_eq_true, ite_false]
      rw [scan.1, first, second]

theorem current_cnf_python_normalized_fallback_finder (orders : Nat → LinearOrder Int)
    (outerOrder : LinearOrder Nat) (formmaps : List (Finset Nat)) (raw : List (List Int)) :
    let found := cnfPythonFrozenBucketFind formmaps
      (cnfPythonFrozenBucketBuild (cnfPythonNormalizeIntegers orders outerOrder raw) [])
    (found.1.map (List.map CnfPythonFrozenClause.iteration), cnfPythonFrozenBucketDecode found.2) =
      cnfFormmapFindRows (cnfSourceBucketOrder false) cnfSourceClauseSort formmaps
        ((cnfPythonNormalizeIntegers orders outerOrder raw).map CnfPythonFrozenClause.iteration) := by
  have decoded := current_cnf_python_frozen_bucket_find_decode formmaps
    (cnfPythonFrozenBucketBuild (cnfPythonNormalizeIntegers orders outerOrder raw) [])
  rw [current_cnf_python_normalized_bucket_build] at decoded
  exact decoded

end CryptoQUBO
