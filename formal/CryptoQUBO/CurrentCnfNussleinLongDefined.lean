module
public import CryptoQUBO.CurrentCnfNussleinLongRecursiveMinimum
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_long_recursive_defined (base fuel n : Nat)
    (flags : Assignment n) (keys : Fin n → Nat) (initial : CnfNussleinLongState)
    (hd : ∀ i,∃ name,initial.2.2.1 (keys i)=some name) :
    ∀ lit∈(cnfNussleinLongRecursiveState base fuel n flags keys initial).2,
      ∃ name,(cnfNussleinLongRecursiveState base fuel n flags keys initial).1.2.2.1 lit.2=some name := by
  induction fuel generalizing n initial with
  | zero =>
    intro lit hl
    obtain ⟨i,rfl⟩ := List.mem_ofFn.mp hl
    exact hd i
  | succ fuel ih =>
    by_cases h : n≤3
    · simp only [cnfNussleinLongRecursiveState,h,↓reduceIte]
      intro lit hl
      obtain ⟨i,rfl⟩ := List.mem_ofFn.mp hl
      exact hd i
    · simp only [cnfNussleinLongRecursiveState,h,↓reduceIte]
      apply ih
      intro j
      exact ⟨_,current_cnf_nusslein_long_state_numeric base flags keys initial j⟩

def cnfNussleinLongRowRun (base : Nat) (row : List (Bool × Nat)) (initial : CnfNussleinLongState) :=
  cnfNussleinLongRecursiveState base row.length row.length
    (fun i => (row.get i).1) (fun i => (row.get i).2) initial

def cnfNussleinLongRowsValid (base : Nat) (state : CnfNussleinLongState)
    (rows : List (List (Bool × Nat))) : Prop :=
  ∀ row∈rows,∀ lit∈row,lit.2≤base+state.1 ∧
    ∃ name,state.2.2.1 lit.2=some name ∧ name∈state.2.1

theorem current_cnf_nusslein_long_row_inputs (base : Nat) (row : List (Bool × Nat))
    (initial : CnfNussleinLongState) (hv : cnfNussleinLongRowsValid base initial [row]) :
    (∀ i : Fin row.length,(row.get i).2≤base+initial.1) ∧
    (∀ i : Fin row.length,(initial.2.2.1 (row.get i).2).getD ""∈initial.2.1) ∧
    (∀ i : Fin row.length,∃ name,initial.2.2.1 (row.get i).2=some name) := by
  have h := fun i : Fin row.length => hv row (by simp) (row.get i) (List.get_mem row i)
  refine ⟨fun i => (h i).1,?_,?_⟩
  · intro i
    obtain ⟨name,he,hn⟩ := (h i).2
    simpa only [he,Option.getD_some] using hn
  · intro i
    obtain ⟨name,he,_⟩ := (h i).2
    exact ⟨name,he⟩

theorem current_cnf_nusslein_long_row_terminal (base : Nat) (row : List (Bool × Nat))
    (initial : CnfNussleinLongState) : (cnfNussleinLongRowRun base row initial).2.length≤3 :=
  current_cnf_nusslein_long_recursive_terminal _ _ _ _ _ _ (le_refl _)

theorem current_cnf_nusslein_long_row_terminal_valid (base : Nat) (row : List (Bool × Nat))
    (initial : CnfNussleinLongState) (hv : cnfNussleinLongRowsValid base initial [row]) :
    cnfNussleinLongRowsValid base (cnfNussleinLongRowRun base row initial).1
      [(cnfNussleinLongRowRun base row initial).2] := by
  obtain ⟨hb,hi,hd⟩ := current_cnf_nusslein_long_row_inputs base row initial hv
  intro result hr lit hl
  have he : result=(cnfNussleinLongRowRun base row initial).2 := by simpa only [List.mem_singleton] using hr
  subst result
  have h := current_cnf_nusslein_long_recursive_clause_valid base row.length row.length _ _ initial hb hi lit hl
  obtain ⟨name,hn⟩ := current_cnf_nusslein_long_recursive_defined base row.length row.length _ _ initial hd lit hl
  refine ⟨h.1,name,hn,?_⟩
  change name∈(cnfNussleinLongRecursiveState base row.length row.length _ _ initial).1.2.1
  simpa only [hn,Option.getD_some] using h.2

end CryptoQUBO
