module
public import CryptoQUBO.CurrentCnfCommonPartition
public import CryptoQUBO.CurrentCnfWholeResidualEnergy
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfSignedViolationCost (rows : List (List Int)) (x : Nat → Bool) : Int :=
  (rows.map (fun row => if cnfSignedTruth row x then 0 else 1)).sum

theorem current_cnf_signed_tautology_cost (rows : List (List Int)) (x : Nat → Bool) :
    cnfSignedViolationCost (cnfRemoveTautologies rows) x=cnfSignedViolationCost rows x := by
  induction rows with
  | nil => rfl
  | cons row rows ih =>
    cases ht : cnfSignedTautology row with
    | false => simpa [cnfSignedViolationCost,cnfRemoveTautologies,ht] using
        (congrArg (fun cost : Int => (if cnfSignedTruth row x then 0 else 1)+cost) ih)
    | true =>
      have hs := current_cnf_signed_tautology_truth row x ht
      simpa [cnfSignedViolationCost,cnfRemoveTautologies,ht,hs] using ih

theorem current_cnf_signed_residual_cost (varmap : Nat → String) (rows : List (List Int))
    (original : String → Bool) :
    cnfShortFamilyPenalty (cnfSignedPhysicalRows varmap rows (fun _ => false)) original=
      cnfSignedViolationCost (rows.filter (fun row => decide (row.length≤2)))
        (fun v => original (varmap v)) := by
  induction rows with
  | nil => rfl
  | cons row rows ih =>
    by_cases h : row.length≤2 <;>
      simp_all [cnfShortFamilyPenalty,cnfSignedPhysicalRows,cnfShortPenalty,
        cnfSignedViolationCost,cnfSignedTruth,List.any_map,Function.comp_def,Nat.not_lt]

theorem current_cnf_signed_cost_width_three_split (rows : List (List Int))
    (hlen : ∀ row∈rows,row.length≤3) (x : Nat → Bool) :
    cnfSignedViolationCost rows x=
      cnfSignedViolationCost (cnfCommonKeptTernaries rows (fun _ => false)) x+
        cnfSignedViolationCost (rows.filter (fun row => decide (row.length≤2))) x := by
  induction rows with
  | nil => rfl
  | cons row rows ih =>
    have hr := hlen row (by simp)
    have ht := ih (fun r hm => hlen r (List.mem_cons_of_mem row hm))
    by_cases h3 : row.length=3
    · have h2 : ¬row.length≤2 := by omega
      simp [cnfSignedViolationCost,cnfCommonKeptTernaries,h3,h2] at *
      omega
    · have h2 : row.length≤2 := by omega
      simp [cnfSignedViolationCost,cnfCommonKeptTernaries,h3,h2] at *
      omega

end CryptoQUBO
