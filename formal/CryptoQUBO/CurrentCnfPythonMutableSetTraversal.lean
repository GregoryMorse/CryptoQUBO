module
public import CryptoQUBO.CurrentCnfPythonFinderSourceReturn
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Every mutable clause set stores at most one immutable object per content key.
-- This is derived from content insertion; it is not an input-clause restriction.
def CurrentCnfPythonBucketSetsValid (buckets : List CnfPythonFrozenBucket) : Prop :=
  ∀ bucket ∈ buckets, (cnfPythonFrozenKeys bucket.2).Nodup

theorem current_cnf_python_bucket_insert_sets_valid (object : CnfPythonFrozenClause)
    (buckets : List CnfPythonFrozenBucket) (valid : CurrentCnfPythonBucketSetsValid buckets) :
    CurrentCnfPythonBucketSetsValid (cnfPythonFrozenBucketInsert object buckets) := by
  induction buckets with
  | nil =>
      intro bucket member
      have same : bucket = (cnfFormmapClauseKey object.iteration, [object]) :=
        List.mem_singleton.mp member
      subst bucket
      exact List.nodup_singleton _
  | cons bucket rest ih =>
      rcases bucket with ⟨key, clauses⟩
      have head := valid (key, clauses) (List.mem_cons_self (α := CnfPythonFrozenBucket))
      have tail : CurrentCnfPythonBucketSetsValid rest :=
        fun other member => valid other (List.mem_cons_of_mem _ member)
      by_cases same : key = cnfFormmapClauseKey object.iteration
      · intro other member
        change other ∈ (if key = cnfFormmapClauseKey object.iteration then
          (key, cnfPythonFrozenInsert object clauses) :: rest
          else (key, clauses) :: cnfPythonFrozenBucketInsert object rest) at member
        rw [ite_eq_left same] at member
        rcases List.mem_cons.mp member with equal | later
        · subst other
          exact current_cnf_python_frozen_insert_nodup object clauses head
        · exact tail other later
      · intro other member
        change other ∈ (if key = cnfFormmapClauseKey object.iteration then
          (key, cnfPythonFrozenInsert object clauses) :: rest
          else (key, clauses) :: cnfPythonFrozenBucketInsert object rest) at member
        rw [ite_eq_right same] at member
        rcases List.mem_cons.mp member with equal | later
        · subst other
          exact head
        · exact ih tail other later

theorem current_cnf_python_bucket_build_sets_valid (objects : List CnfPythonFrozenClause)
    (buckets : List CnfPythonFrozenBucket) (valid : CurrentCnfPythonBucketSetsValid buckets) :
    CurrentCnfPythonBucketSetsValid (cnfPythonFrozenBucketBuild objects buckets) := by
  induction objects generalizing buckets with
  | nil => exact valid
  | cons object rest ih =>
      exact ih _ (current_cnf_python_bucket_insert_sets_valid object buckets valid)

-- The physical traversal may change with the set layout. Sorting preserves the
-- exact same immutable objects, including their own literal iteration orders.
theorem current_cnf_python_mutable_set_sorted (order : LinearOrder Nat)
    (objects : List CnfPythonFrozenClause) (distinct : (cnfPythonFrozenKeys objects).Nodup) :
    cnfPythonFrozenSourceSort (currentCnfPythonFrozenSetTraversal order objects) =
      cnfPythonFrozenSourceSort objects := by
  apply current_cnf_python_frozen_source_sort_unique
  · exact List.mergeSort_perm _ _
  · exact ((List.mergeSort_perm _ _).map cnfPythonFrozenKey).nodup_iff.mpr distinct

-- Source sorted(clauses, key=clause_sort_key) first enumerates the mutable set.
def currentCnfPythonPhysicalBucketScan (order : LinearOrder Nat) (formmap : Finset Nat) :
    List CnfPythonFrozenBucket → List CnfPythonFrozenClause → List CnfPythonFrozenBucket →
      List CnfPythonFrozenClause × List CnfPythonFrozenBucket
  | [], group, kept => (group, kept)
  | (key, clauses) :: rest, group, kept =>
      if key ⊆ formmap then currentCnfPythonPhysicalBucketScan order formmap rest
        (group ++ cnfPythonFrozenSourceSort (currentCnfPythonFrozenSetTraversal order clauses)) kept
      else currentCnfPythonPhysicalBucketScan order formmap rest group
        (List.append (α := CnfPythonFrozenBucket) kept [(key, clauses)])

-- Equality and the residual-set invariant are proved together. The latter
-- justifies every subsequent formmap's actual mutable-set traversal.
theorem current_cnf_python_physical_bucket_scan (order : LinearOrder Nat)
    (formmap : Finset Nat) (buckets : List CnfPythonFrozenBucket)
    (group : List CnfPythonFrozenClause) (kept : List CnfPythonFrozenBucket)
    (valid : CurrentCnfPythonBucketSetsValid buckets)
    (keptValid : CurrentCnfPythonBucketSetsValid kept) :
    currentCnfPythonPhysicalBucketScan order formmap buckets group kept =
        currentCnfPythonScanForEval currentCnfPythonScanSourceBody formmap buckets group kept ∧
      CurrentCnfPythonBucketSetsValid
        (currentCnfPythonPhysicalBucketScan order formmap buckets group kept).2 := by
  rw [current_cnf_python_scan_program]
  induction buckets generalizing group kept with
  | nil => exact ⟨rfl, keptValid⟩
  | cons bucket rest ih =>
      rcases bucket with ⟨key, clauses⟩
      have head := valid (key, clauses) (List.mem_cons_self (α := CnfPythonFrozenBucket))
      have tail : CurrentCnfPythonBucketSetsValid rest :=
        fun other member => valid other (List.mem_cons_of_mem _ member)
      by_cases selected : key ⊆ formmap
      · have physicalStep : currentCnfPythonPhysicalBucketScan order formmap
            ((key, clauses) :: rest) group kept =
          currentCnfPythonPhysicalBucketScan order formmap rest
            (group ++ cnfPythonFrozenSourceSort clauses) kept := by
          change (if key ⊆ formmap then _ else _) = _
          rw [ite_eq_left selected, current_cnf_python_mutable_set_sorted order clauses head]
        have abstractStep : cnfPythonFrozenBucketScan formmap ((key, clauses) :: rest) group kept =
            cnfPythonFrozenBucketScan formmap rest (group ++ cnfPythonFrozenSourceSort clauses) kept := by
          change (if key ⊆ formmap then _ else _) = _
          exact ite_eq_left selected
        rw [physicalStep, abstractStep]
        exact ih _ _ tail keptValid
      · have nextKept : CurrentCnfPythonBucketSetsValid
            (List.append (α := CnfPythonFrozenBucket) kept [(key, clauses)]) := by
          intro other member
          rcases List.mem_append.mp member with old | added
          · exact keptValid other old
          · have equal := List.mem_singleton.mp added
            subst other
            exact head
        have physicalStep : currentCnfPythonPhysicalBucketScan order formmap
            ((key, clauses) :: rest) group kept =
          currentCnfPythonPhysicalBucketScan order formmap rest group
            (List.append (α := CnfPythonFrozenBucket) kept [(key, clauses)]) := by
          change (if key ⊆ formmap then _ else _) = _
          exact ite_eq_right selected
        have abstractStep : cnfPythonFrozenBucketScan formmap ((key, clauses) :: rest) group kept =
            cnfPythonFrozenBucketScan formmap rest group
              (List.append (α := CnfPythonFrozenBucket) kept [(key, clauses)]) := by
          change (if key ⊆ formmap then _ else _) = _
          exact ite_eq_right selected
        rw [physicalStep, abstractStep]
        exact ih _ _ tail nextKept

def currentCnfPythonPhysicalFinder (order : LinearOrder Nat) : List (Finset Nat) →
    List CnfPythonFrozenBucket → List (List CnfPythonFrozenClause) × List CnfPythonFrozenBucket
  | [], buckets => ([], buckets)
  | formmap :: rest, buckets =>
      let scanned := currentCnfPythonPhysicalBucketScan order formmap buckets [] []
      let later := currentCnfPythonPhysicalFinder order rest scanned.2
      (scanned.1 :: later.1, later.2)

theorem current_cnf_python_physical_finder (order : LinearOrder Nat)
    (formmaps : List (Finset Nat)) (buckets : List CnfPythonFrozenBucket)
    (valid : CurrentCnfPythonBucketSetsValid buckets) :
    currentCnfPythonPhysicalFinder order formmaps buckets =
      currentCnfPythonFinderProgram formmaps buckets := by
  induction formmaps generalizing buckets with
  | nil => rfl
  | cons formmap rest ih =>
      have scan := current_cnf_python_physical_bucket_scan order formmap buckets [] [] valid
        (by intro bucket member; exact (List.not_mem_nil member).elim)
      change _ =
        let scanned := currentCnfPythonScanForEval currentCnfPythonScanSourceBody formmap buckets [] []
        let later := currentCnfPythonFinderProgram rest scanned.2
        (scanned.1 :: later.1, later.2)
      rw [currentCnfPythonPhysicalFinder, ih _ scan.2, scan.1]

theorem current_cnf_python_computed_physical_finder (order : LinearOrder Nat)
    (formmaps : List (Finset Nat)) (objects : List CnfPythonFrozenClause) :
    currentCnfPythonPhysicalFinder order formmaps (currentCnfPythonBucketBuildProgram objects []) =
      currentCnfPythonFinderProgram formmaps (currentCnfPythonBucketBuildProgram objects []) := by
  apply current_cnf_python_physical_finder
  rw [current_cnf_python_bucket_build_program]
  exact current_cnf_python_bucket_build_sets_valid objects []
    (by intro bucket member; exact (List.not_mem_nil member).elim)

def currentCnfPythonPhysicalSourceGroups (orders : Nat → LinearOrder Int)
    (first second setOrder : LinearOrder Nat) (formmaps : List (Finset Nat)) (raw : List (List Int)) :
    Option (List (List (List Int))) := do
  let callerRows ← currentCnfPythonNormExprEval orders first (.integerClauses raw)
    currentCnfPythonNormalizerSourceProgram
  match callerRows with
  | .frozenList objects => do
      let finderRows ← currentCnfPythonNormExprEval orders second (.frozenList objects)
        currentCnfPythonNormalizerSourceProgram
      match finderRows with
      | .frozenList normalized =>
          pure ((currentCnfPythonPhysicalFinder setOrder formmaps
            (currentCnfPythonBucketBuildProgram normalized [])).1.map (List.map CnfPythonFrozenClause.iteration))
      | _ => none
  | _ => none


theorem current_cnf_python_physical_source_groups (orders : Nat → LinearOrder Int)
    (first second setOrder : LinearOrder Nat) (formmaps : List (Finset Nat)) (raw : List (List Int)) :
    currentCnfPythonPhysicalSourceGroups orders first second setOrder formmaps raw =
      currentCnfPythonFinderSourceGroups orders first second formmaps raw := by
  unfold currentCnfPythonPhysicalSourceGroups currentCnfPythonFinderSourceGroups
  simp only [current_cnf_python_computed_physical_finder]
  rfl

theorem current_cnf_python_physical_source_raw_return_total
    (limit : Option Nat) (hl : ∀ bound,limit=some bound → 3≤bound)
    (incoming : List String) (bindings : List (Nat × String))
    (preMaps : List MixedSourceMap)
    (hpreProviders : ∀ map∈preMaps,MixedSourceProvider map)
    (orders : Nat → LinearOrder Int) (first second setOrder : LinearOrder Nat)
    (formmaps : List (Finset Nat)) (raw : List (List Int))
    (hn : ∀ row∈raw,∀ lit∈row,lit≠0)
    (hbound : ∀ row∈raw,∀ lit∈row,lit.natAbs∈bindings.map Prod.fst)
    (offer : (group : List (List Int)) →
      Option (CnfCheckedCachePacket (cnfFormmapGroupOrder group).length))
    (results : List CnfCheckedCacheGroupResult) (last : CnfCheckedCacheHeap)
    (hcache : (currentCnfPythonPhysicalSourceGroups orders first second setOrder formmaps raw).bind
      (cnfCheckedCacheRun offer cnfCheckedCacheEmpty) = some (results,last)) :
    let used := cnfSourceBindingUsed incoming bindings preMaps
    let vm := cnfSourceBindingMap bindings
    let oldKeys := bindings.map Prod.fst
    let rows := (cnfPythonNormalizeIntegers orders first raw).map CnfPythonFrozenClause.iteration
    let groups := (currentCnfPythonPhysicalSourceGroups orders first second setOrder formmaps raw).getD []
    let maps := preMaps++results.map (cnfCheckedCacheResultMap vm)
    let residual := cnfFormmapRemoveGroup rows groups.flatten
    let base := cnfCallerSourceBase residual oldKeys
    let longRows := cnfSourceResidualLongRows residual
    let shortRows := cnfSourceResidualShortRows residual
    ∃ operations : List MixedPreludeOperation,
      mixedSourceOperations limit (cnfPreludeEmptyState used) maps=some operations ∧
      ∃ variableKeys : List Nat,variableKeys.Nodup ∧
        (∀ key,(mixedSourceCnfNumericRun base limit hl used vm operations longRows).2 key≠none ↔ key∈variableKeys) ∧
        ∃ (N : Nat) (names : Fin N ↪o String),
          (∀ name∈mixedSourceCnfFullUsed base limit hl used vm operations longRows shortRows variableKeys,
            ∃ i,names i=name) ∧
          CnfSourceResidualReturnCorrect names used vm preMaps raw
            (mixedSourceCnfFullReturn base limit hl used vm operations longRows shortRows variableKeys) := by
  have interpreted := current_cnf_python_physical_source_groups orders first second setOrder formmaps raw
  have cache : (currentCnfPythonFinderSourceGroups orders first second formmaps raw).bind
      (cnfCheckedCacheRun offer cnfCheckedCacheEmpty) = some (results,last) := by
    simpa only [interpreted] using hcache
  simpa only [interpreted] using
    current_cnf_python_finder_source_raw_return_total limit hl incoming bindings preMaps
      hpreProviders orders first second formmaps raw hn hbound offer results last cache

end CryptoQUBO
