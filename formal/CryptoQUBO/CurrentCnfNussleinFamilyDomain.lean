module
public import CryptoQUBO.CurrentCnfNussleinRecursiveDomain
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_long_family_counter_mono (base : Nat) (rows : List (List (Bool × Nat)))
    (initial : CnfNussleinLongState) : initial.1≤(cnfNussleinLongFamily base rows initial).1.1 := by
  induction rows generalizing initial with
  | nil => exact Nat.le_refl _
  | cons row rest ih =>
    have h : initial.1≤(cnfNussleinLongRowRun base row initial).1.1 := current_cnf_nusslein_long_recursive_counter base row.length row.length _ _ initial
    change initial.1≤(cnfNussleinLongRowRun base row initial).1.1 at h
    exact h.trans (ih (cnfNussleinLongRowRun base row initial).1)

theorem current_cnf_nusslein_long_family_domain (base : Nat) (rows : List (List (Bool × Nat)))
    (initial : CnfNussleinLongState) (key : Nat) :
    (cnfNussleinLongFamily base rows initial).1.2.2.1 key≠none ↔
      initial.2.2.1 key≠none ∨ (base+initial.1<key ∧ key≤base+(cnfNussleinLongFamily base rows initial).1.1) := by
  induction rows generalizing initial with
  | nil =>
    simp only [cnfNussleinLongFamily]
    by_cases hv : initial.2.2.1 key≠none <;> simp [hv] <;> omega
  | cons row rest ih =>
    change (cnfNussleinLongFamily base rest (cnfNussleinLongRowRun base row initial).1).1.2.2.1 key≠none ↔ _
    rw [ih,current_cnf_nusslein_long_row_domain]
    have hrow : initial.1≤(cnfNussleinLongRowRun base row initial).1.1 := current_cnf_nusslein_long_recursive_counter base row.length row.length _ _ initial
    have hrest := current_cnf_nusslein_long_family_counter_mono base rest (cnfNussleinLongRowRun base row initial).1
    change initial.1≤(cnfNussleinLongRowRun base row initial).1.1 at hrow
    change (cnfNussleinLongRowRun base row initial).1.1≤
      (cnfNussleinLongFamily base rest (cnfNussleinLongRowRun base row initial).1).1.1 at hrest
    change _ ↔ initial.2.2.1 key≠none ∨
      (base+initial.1<key ∧ key≤base+(cnfNussleinLongFamily base rest (cnfNussleinLongRowRun base row initial).1).1.1)
    exact current_cnf_numeric_domain_interval_union base initial.1 _ _ key (initial.2.2.1 key≠none) hrow hrest

theorem current_cnf_nusslein_long_phase_domain (base : Nat) (rows : List (List (Bool × Nat)))
    (initial : CnfNussleinLongState) (key : Nat) :
    (cnfNussleinLongPhase base rows initial).1.2.2.1 key≠none ↔
      initial.2.2.1 key≠none ∨ (base+initial.1<key ∧ key≤base+(cnfNussleinLongPhase base rows initial).1.1) :=
  current_cnf_nusslein_long_family_domain base (cnfNussleinLongPopRows rows) initial key

end CryptoQUBO
