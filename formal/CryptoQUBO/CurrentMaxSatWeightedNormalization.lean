module
public import CryptoQUBO.CurrentCnfNormalizationTruth
public import CryptoQUBO.CurrentCnfSignedCostAccounting
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfWeightedViolationCost (rows : List (List Int × Int)) (x : Nat → Bool) : Int :=
  (rows.map (fun row => row.2 * if cnfSignedTruth row.1 x then 0 else 1)).sum

def cnfMaxSatMergeWeight (row : List Int) (weight : Int) :
    List (List Int × Int) → List (List Int × Int)
  | [] => [(row,weight)]
  | (previous,value)::rest =>
    if previous.toFinset=row.toFinset then (previous,value+weight)::rest
    else (previous,value)::cnfMaxSatMergeWeight row weight rest

def cnfMaxSatNormalizeWeighted (rows : List (List Int × Int)) : List (List Int × Int) :=
  rows.foldl (fun accumulated row => cnfMaxSatMergeWeight row.1 row.2 accumulated) []

theorem current_cnf_maxsat_merge_exact_cost (row : List Int) (weight : Int)
    (accumulated : List (List Int × Int)) (x : Nat → Bool) :
    cnfWeightedViolationCost (cnfMaxSatMergeWeight row weight accumulated) x=
      cnfWeightedViolationCost accumulated x+weight*(if cnfSignedTruth row x then 0 else 1) := by
  induction accumulated with
  | nil => simp [cnfMaxSatMergeWeight,cnfWeightedViolationCost]
  | cons previous rest ih =>
    rcases previous with ⟨previous,value⟩
    by_cases he : previous.toFinset=row.toFinset
    · have ht := current_cnf_signed_truth_set_eq previous row he x
      cases h : cnfSignedTruth row x <;>
        simp [cnfMaxSatMergeWeight,he,cnfWeightedViolationCost,ht,h] <;> omega
    · simp only [cnfMaxSatMergeWeight,he,ite_false]
      simp only [cnfWeightedViolationCost,List.map_cons,List.sum_cons] at ih ⊢
      rw [ih]
      ring

theorem current_cnf_maxsat_fold_exact_cost (rows accumulated : List (List Int × Int))
    (x : Nat → Bool) :
    cnfWeightedViolationCost
      (rows.foldl (fun output row => cnfMaxSatMergeWeight row.1 row.2 output) accumulated) x=
      cnfWeightedViolationCost accumulated x+cnfWeightedViolationCost rows x := by
  induction rows generalizing accumulated with
  | nil => simp [cnfWeightedViolationCost]
  | cons row rows ih =>
    rcases row with ⟨row,weight⟩
    rw [List.foldl_cons,ih,current_cnf_maxsat_merge_exact_cost]
    simp only [cnfWeightedViolationCost,List.map_cons,List.sum_cons]
    ring

theorem current_cnf_maxsat_normalize_exact_cost (rows : List (List Int × Int))
    (x : Nat → Bool) :
    cnfWeightedViolationCost (cnfMaxSatNormalizeWeighted rows) x=cnfWeightedViolationCost rows x := by
  simpa [cnfMaxSatNormalizeWeighted,cnfWeightedViolationCost] using
    current_cnf_maxsat_fold_exact_cost rows [] x

theorem current_cnf_maxsat_merge_nonnegative_weights (row : List Int) (weight : Int)
    (accumulated : List (List Int × Int)) (hw : 0≤weight)
    (ha : ∀ entry∈accumulated,0≤entry.2) :
    ∀ entry∈cnfMaxSatMergeWeight row weight accumulated,0≤entry.2 := by
  induction accumulated with
  | nil => simpa [cnfMaxSatMergeWeight] using hw
  | cons previous rest ih =>
    rcases previous with ⟨previous,value⟩
    have hv := ha (previous,value) (by simp)
    have hr : ∀ entry∈rest,0≤entry.2 := fun entry h => ha entry (List.mem_cons_of_mem _ h)
    by_cases he : previous.toFinset=row.toFinset
    · simpa [cnfMaxSatMergeWeight,he] using And.intro (add_nonneg hv hw) hr
    · simpa [cnfMaxSatMergeWeight,he] using And.intro hv (ih hr)

theorem current_cnf_maxsat_fold_nonnegative_weights (rows accumulated : List (List Int × Int))
    (hw : ∀ entry∈rows,0≤entry.2) (ha : ∀ entry∈accumulated,0≤entry.2) :
    ∀ entry∈rows.foldl (fun output row => cnfMaxSatMergeWeight row.1 row.2 output) accumulated,
      0≤entry.2 := by
  induction rows generalizing accumulated with
  | nil => exact ha
  | cons row rows ih =>
    rw [List.foldl_cons]
    exact ih (cnfMaxSatMergeWeight row.1 row.2 accumulated)
      (fun entry h => hw entry (List.mem_cons_of_mem _ h))
      (current_cnf_maxsat_merge_nonnegative_weights row.1 row.2 accumulated
        (hw row (by simp)) ha)

theorem current_cnf_maxsat_normalize_nonnegative_weights (rows : List (List Int × Int))
    (hw : ∀ entry∈rows,0≤entry.2) :
    ∀ entry∈cnfMaxSatNormalizeWeighted rows,0≤entry.2 :=
  current_cnf_maxsat_fold_nonnegative_weights rows [] hw (by simp)

theorem current_cnf_sat_deduplication_changes_maxsat_cost :
    cnfNormalizationKeys [[1],[1],[-1]]=cnfNormalizationKeys [[1],[-1]] ∧
    cnfSignedViolationCost [[1],[1],[-1]] (fun _ => false)=2 ∧
    cnfSignedViolationCost [[1],[1],[-1]] (fun _ => true)=1 ∧
    cnfSignedViolationCost [[1],[-1]] (fun _ => false)=1 ∧
    cnfSignedViolationCost [[1],[-1]] (fun _ => true)=1 := by
  decide

end CryptoQUBO
