module
public import CryptoQUBO.CurrentCnfNussleinLongFamilyMinimum
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNussleinShortRows (rows : List (List (Bool × Nat))) := rows.filter (fun row => decide (row.length≤3))
def cnfNussleinLongPopRows (rows : List (List (Bool × Nat))) :=
  (rows.filter (fun row => decide (3<row.length))).reverse

def cnfNussleinLongPhase (base : Nat) (rows : List (List (Bool × Nat))) (initial : CnfNussleinLongState) :=
  let result := cnfNussleinLongFamily base (cnfNussleinLongPopRows rows) initial
  (result.1,cnfNussleinShortRows rows++result.2)

theorem current_cnf_nusslein_long_partition_members (rows : List (List (Bool × Nat)))
    (row : List (Bool × Nat)) :
    (row∈cnfNussleinShortRows rows ↔ row∈rows ∧ row.length≤3) ∧
    (row∈cnfNussleinLongPopRows rows ↔ row∈rows ∧ 3<row.length) := by
  simp [cnfNussleinShortRows,cnfNussleinLongPopRows]

theorem current_cnf_nusslein_long_partition_valid (base : Nat) (rows : List (List (Bool × Nat)))
    (initial : CnfNussleinLongState) (hv : cnfNussleinLongRowsValid base initial rows) :
    cnfNussleinLongRowsValid base initial (cnfNussleinShortRows rows) ∧
    cnfNussleinLongRowsValid base initial (cnfNussleinLongPopRows rows) := by
  exact ⟨fun row hr => hv row ((current_cnf_nusslein_long_partition_members rows row).1.mp hr).1,
    fun row hr => hv row ((current_cnf_nusslein_long_partition_members rows row).2.mp hr).1⟩

theorem current_cnf_nusslein_long_partition_cost (rows : List (List (Bool × Nat)))
    (initial : CnfNussleinLongState) (x : String → Bool) :
    cnfNussleinLongRowsCost (cnfNussleinShortRows rows) initial x+
      cnfNussleinLongRowsCost (cnfNussleinLongPopRows rows) initial x=cnfNussleinLongRowsCost rows initial x := by
  have hr : cnfNussleinLongRowsCost (cnfNussleinLongPopRows rows) initial x=
      cnfNussleinLongRowsCost (rows.filter (fun row => decide (3<row.length))) initial x := by
    simp only [cnfNussleinLongPopRows,cnfNussleinLongRowsCost,List.map_reverse,List.sum_reverse]
  rw [hr]
  clear hr
  unfold cnfNussleinShortRows
  induction rows with
  | nil => rfl
  | cons row rows ih =>
    by_cases h : row.length≤3
    · have hn : ¬3<row.length := by omega
      simp [h,hn,cnfNussleinLongRowsCost] at ih ⊢
      omega
    · have hn : 3<row.length := by omega
      simp [h,hn,cnfNussleinLongRowsCost] at ih ⊢
      omega

theorem current_cnf_nusslein_long_rows_cost_append (a b : List (List (Bool × Nat)))
    (state : CnfNussleinLongState) (x : String → Bool) :
    cnfNussleinLongRowsCost (a++b) state x=cnfNussleinLongRowsCost a state x+cnfNussleinLongRowsCost b state x := by
  simp only [cnfNussleinLongRowsCost,List.map_append,List.sum_append]

end CryptoQUBO
