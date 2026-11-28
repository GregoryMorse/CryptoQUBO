module
public import CryptoQUBO.CurrentMaxSatHostValidation
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
noncomputable section
namespace CryptoQUBO

/-- Construction of `frozenset(clause)` after the caller has validated every
literal as an exact Python integer. No Boolean or arbitrary-object equality is
identified with integer equality at this cut. -/
def cnfMaxSatSourceFrozen (clause : List Int) : Finset Int :=
  clause.foldl (fun key literal => insert literal key) ∅

/-- The source's `enumerate(result)` loop, including its first-match break.
The selected tuple retains the actual previous representative and weight. -/
def cnfMaxSatSourceScan (key : Finset Int) :
    List (List Int × Int) → Option (Nat × (List Int × Int))
  | [] => none
  | previous::rest =>
      if cnfMaxSatSourceFrozen previous.1 = key then some (0,previous)
      else (cnfMaxSatSourceScan key rest).map (fun found => (found.1+1,found.2))

/-- The actual indexed replacement, or the source's loop-else append.
Replacement keeps `previous`, rather than substituting the incoming clause. -/
def cnfMaxSatSourceMerge (clause : List Int) (weight : Int)
    (result : List (List Int × Int)) : List (List Int × Int) :=
  match cnfMaxSatSourceScan (cnfMaxSatSourceFrozen clause) result with
  | none => result ++ [(clause,weight)]
  | some (index,previous) => result.set index (previous.1,previous.2+weight)

def cnfMaxSatSourceNormalizeLoop :
    List (List Int × Int) → List (List Int × Int) → List (List Int × Int)
  | [],result => result
  | (clause,weight)::rest,result =>
      cnfMaxSatSourceNormalizeLoop rest (cnfMaxSatSourceMerge clause weight result)

def cnfMaxSatSourceNormalize (rows : List (List Int × Int)) : List (List Int × Int) :=
  cnfMaxSatSourceNormalizeLoop rows []

/-- Actual caller order: primary validation, all raw weight/literal checks,
normalization, then reserved-name construction/validation. Boundary production
is still explicit; this does not claim a Python object/iterator refinement. -/
def cnfMaxSatSourceValidatedNormalize
    (primary : Except CnfMaxSatHostError (List (CnfMaxSatHostScalar × CnfMaxSatHostScalar)))
    (rows : List CnfMaxSatHostRow)
    (reserved : Except CnfMaxSatHostError (List CnfMaxSatHostScalar)) :
    Except CnfMaxSatHostError (List (Nat × String) × List (List Int × Int) × List String) := do
  let items ← primary
  let decoded ← cnfMaxSatHostPrimary items
  let clauses ← cnfMaxSatHostRows decoded rows
  let normalized := cnfMaxSatSourceNormalize clauses
  let names ← reserved
  let used ← cnfMaxSatHostReserved names
  pure (decoded,normalized,used)

theorem current_cnf_maxsat_source_frozen_fold (clause : List Int) (key : Finset Int) :
    clause.foldl (fun output literal => insert literal output) key = key ∪ clause.toFinset := by
  induction clause generalizing key with
  | nil => simp
  | cons literal rest ih =>
      rw [List.foldl_cons,ih]
      ext value
      simp only [Finset.mem_union,Finset.mem_insert,List.toFinset_cons]
      tauto

theorem current_cnf_maxsat_source_frozen (clause : List Int) :
    cnfMaxSatSourceFrozen clause = clause.toFinset := by
  simpa [cnfMaxSatSourceFrozen] using current_cnf_maxsat_source_frozen_fold clause ∅

theorem current_cnf_maxsat_source_scan_absent (key : Finset Int)
    (result : List (List Int × Int)) :
    cnfMaxSatSourceScan key result = none ↔
      ∀ previous ∈ result,previous.1.toFinset ≠ key := by
  induction result with
  | nil => simp [cnfMaxSatSourceScan]
  | cons previous rest ih =>
      by_cases equal : previous.1.toFinset = key
      · simp [cnfMaxSatSourceScan,current_cnf_maxsat_source_frozen,equal]
      · simp [cnfMaxSatSourceScan,current_cnf_maxsat_source_frozen,equal,ih]

theorem current_cnf_maxsat_source_scan_first (key : Finset Int)
    («prefix» tail : List (List Int × Int)) (previous : List Int × Int)
    (unmatched : ∀ earlier ∈ «prefix»,earlier.1.toFinset ≠ key)
    (matched : previous.1.toFinset = key) :
    cnfMaxSatSourceScan key («prefix» ++ previous::tail) = some («prefix».length,previous) := by
  induction «prefix» with
  | nil => simp [cnfMaxSatSourceScan,current_cnf_maxsat_source_frozen,matched]
  | cons earlier «prefix» ih =>
      have different := unmatched earlier (by simp)
      have rest := ih (fun entry member => unmatched entry (List.mem_cons_of_mem _ member))
      simp [cnfMaxSatSourceScan,current_cnf_maxsat_source_frozen,different,rest]

theorem current_cnf_maxsat_source_indexed_merge (clause : List Int) (weight : Int)
    (result : List (List Int × Int)) :
    cnfMaxSatSourceMerge clause weight result = cnfMaxSatMergeWeight clause weight result := by
  induction result with
  | nil => rfl
  | cons previous rest ih =>
      by_cases equal : previous.1.toFinset = clause.toFinset
      · simp [cnfMaxSatSourceMerge,cnfMaxSatSourceScan,
          current_cnf_maxsat_source_frozen,cnfMaxSatMergeWeight,equal]
      · cases found : cnfMaxSatSourceScan clause.toFinset rest with
        | none =>
            simpa [cnfMaxSatSourceMerge,cnfMaxSatSourceScan,
              current_cnf_maxsat_source_frozen,cnfMaxSatMergeWeight,equal,found] using
              congrArg (List.cons previous) ih
        | some selected =>
            rcases selected with ⟨index,entry⟩
            simpa [cnfMaxSatSourceMerge,cnfMaxSatSourceScan,
              current_cnf_maxsat_source_frozen,cnfMaxSatMergeWeight,equal,found] using
              congrArg (List.cons previous) ih

theorem current_cnf_maxsat_source_normalize_loop
    (rows result : List (List Int × Int)) :
    cnfMaxSatSourceNormalizeLoop rows result =
      rows.foldl (fun accumulated row => cnfMaxSatMergeWeight row.1 row.2 accumulated) result := by
  induction rows generalizing result with
  | nil => rfl
  | cons row rows ih =>
      rcases row with ⟨clause,weight⟩
      simp only [cnfMaxSatSourceNormalizeLoop,List.foldl_cons,
        current_cnf_maxsat_source_indexed_merge,ih]

theorem current_cnf_maxsat_source_normalize (rows : List (List Int × Int)) :
    cnfMaxSatSourceNormalize rows = cnfMaxSatNormalizeWeighted rows := by
  exact current_cnf_maxsat_source_normalize_loop rows []

theorem current_cnf_maxsat_source_normalize_cost (rows : List (List Int × Int))
    (assignment : Nat → Bool) :
    cnfWeightedViolationCost (cnfMaxSatSourceNormalize rows) assignment =
      cnfWeightedViolationCost rows assignment := by
  rw [current_cnf_maxsat_source_normalize]
  exact current_cnf_maxsat_normalize_exact_cost rows assignment

theorem current_cnf_maxsat_source_validated_normalize
    (primary : Except CnfMaxSatHostError (List (CnfMaxSatHostScalar × CnfMaxSatHostScalar)))
    (rows : List CnfMaxSatHostRow)
    (reserved : Except CnfMaxSatHostError (List CnfMaxSatHostScalar)) :
    cnfMaxSatSourceValidatedNormalize primary rows reserved = (do
      let validated ← cnfMaxSatHostValidate primary rows reserved
      pure (validated.1,cnfMaxSatNormalizeWeighted validated.2.1,validated.2.2)) := by
  cases primary with
  | error error => rfl
  | ok items =>
      cases decoded : cnfMaxSatHostPrimary items with
      | error error =>
          simp only [cnfMaxSatSourceValidatedNormalize,cnfMaxSatHostValidate,
            Bind.bind,Except.bind,decoded]
      | ok names =>
          cases clauses : cnfMaxSatHostRows names rows with
          | error error =>
              simp only [cnfMaxSatSourceValidatedNormalize,cnfMaxSatHostValidate,
                Bind.bind,Except.bind,decoded,clauses]
          | ok raw =>
              cases reserved with
              | error error =>
                  simp only [cnfMaxSatSourceValidatedNormalize,cnfMaxSatHostValidate,
                    Bind.bind,Except.bind,decoded,clauses]
              | ok labels =>
                  cases used : cnfMaxSatHostReserved labels <;>
                    simp only [cnfMaxSatSourceValidatedNormalize,cnfMaxSatHostValidate,
                      Bind.bind,Except.bind,decoded,clauses,used,
                      current_cnf_maxsat_source_normalize,pure,Except.pure]

end CryptoQUBO
