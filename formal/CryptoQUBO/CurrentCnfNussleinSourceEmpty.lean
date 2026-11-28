module
public import CryptoQUBO.CurrentCnfNussleinSourceNormalized
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_long_family_output_length (base : Nat)
    (rows : List (List (Bool × Nat))) (initial : CnfNussleinLongState) :
    (cnfNussleinLongFamily base rows initial).2.length=rows.length := by
  induction rows generalizing initial with
  | nil => rfl
  | cons row rest ih =>
    change (cnfNussleinLongFamily base rest (cnfNussleinLongRowRun base row initial).1).2.length+1=rest.length+1
    rw [ih]

theorem current_cnf_nusslein_long_phase_output_length (base : Nat)
    (rows : List (List (Bool × Nat))) (initial : CnfNussleinLongState) :
    (cnfNussleinLongPhase base rows initial).2.length=rows.length := by
  simp only [cnfNussleinLongPhase,List.length_append,current_cnf_nusslein_long_family_output_length,
    cnfNussleinShortRows,cnfNussleinLongPopRows,List.length_reverse]
  induction rows with
  | nil => rfl
  | cons row rest ih =>
    by_cases h : row.length≤3
    · have hn : ¬3<row.length := by omega
      simp [h,hn] at *
      omega
    · have hn : 3<row.length := by omega
      simp [h,hn] at *
      omega

theorem current_cnf_nusslein_long_phase_empty_iff (base : Nat)
    (rows : List (List (Bool × Nat))) (initial : CnfNussleinLongState) :
    (cnfNussleinLongPhase base rows initial).2=[] ↔ rows=[] := by
  rw [←List.length_eq_zero_iff, current_cnf_nusslein_long_phase_output_length,List.length_eq_zero_iff]

theorem current_cnf_nusslein_long_phase_skip_empty (base : Nat)
    (rows : List (List (Bool × Nat))) (initial : CnfNussleinLongState)
    (he : (cnfNussleinLongPhase base rows initial).2=[]) :
    cnfNussleinLongPhase base rows initial=(initial,[]) := by
  have hr := (current_cnf_nusslein_long_phase_empty_iff base rows initial).mp he
  subst rows
  rfl

end CryptoQUBO
