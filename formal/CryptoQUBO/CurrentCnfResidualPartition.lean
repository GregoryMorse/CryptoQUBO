module
public import CryptoQUBO.CurrentMixedSourceCnfFullCorrect
public import CryptoQUBO.CurrentCnfNormalizationRepresentation
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Actual non-Nusslein source uses ordered list comprehensions and `for C in s`.
def cnfSourceResidualShortRows (rows : List (List Int)) :=
  rows.filter (fun row => decide (row.length≤3))
def cnfSourceResidualLongRows (rows : List (List Int)) :=
  rows.filter (fun row => decide (3<row.length))

theorem current_cnf_source_residual_partition_members (rows : List (List Int)) (row : List Int) :
    (row∈cnfSourceResidualShortRows rows ↔ row∈rows ∧ row.length≤3) ∧
    (row∈cnfSourceResidualLongRows rows ↔ row∈rows ∧ 3<row.length) := by
  simp [cnfSourceResidualShortRows,cnfSourceResidualLongRows]

theorem current_cnf_source_residual_partition_truth (rows : List (List Int)) (x : Nat → Bool) :
    ((∀ row∈cnfSourceResidualLongRows rows,cnfSignedTruth row x=true) ∧
      (∀ row∈cnfSourceResidualShortRows rows,cnfSignedTruth row x=true)) ↔
      ∀ row∈rows,cnfSignedTruth row x=true := by
  constructor
  · rintro ⟨hl,hs⟩ row hr
    by_cases h : row.length≤3
    · exact hs row ((current_cnf_source_residual_partition_members rows row).1.mpr ⟨hr,h⟩)
    · exact hl row ((current_cnf_source_residual_partition_members rows row).2.mpr ⟨hr,by omega⟩)
  · intro h
    exact ⟨fun row hr => h row ((current_cnf_source_residual_partition_members rows row).2.mp hr).1,
      fun row hr => h row ((current_cnf_source_residual_partition_members rows row).1.mp hr).1⟩

theorem current_cnf_source_residual_partition_guards (rows : List (List Int))
    (hd : rows.Nodup) (hr : ∀ row∈rows,row.Nodup)
    (hn : ∀ row∈rows,∀ lit∈row,lit≠0) :
    (cnfSourceResidualShortRows rows).Nodup ∧
    (∀ row∈cnfSourceResidualShortRows rows,row.Nodup) ∧
    (∀ row∈cnfSourceResidualShortRows rows,∀ lit∈row,lit≠0) ∧
    (∀ row∈cnfSourceResidualShortRows rows,row.length≤3) ∧
    (∀ row∈cnfSourceResidualLongRows rows,2≤row.length) := by
  refine ⟨hd.filter _,?_,?_,?_,?_⟩
  · intro row hm
    exact hr row ((current_cnf_source_residual_partition_members rows row).1.mp hm).1
  · intro row hm lit hl
    exact hn row ((current_cnf_source_residual_partition_members rows row).1.mp hm).1 lit hl
  · intro row hm
    exact ((current_cnf_source_residual_partition_members rows row).1.mp hm).2
  · intro row hm
    have h := ((current_cnf_source_residual_partition_members rows row).2.mp hm).2
    omega

end CryptoQUBO
