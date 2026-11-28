module
public import CryptoQUBO.CurrentCnfNumericAllocationDomain
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_numeric_domain_interval_union (base start middle stop key : Nat) (P : Prop)
    (hs : start≤middle) (hc : middle≤stop) :
    ((P ∨ base+start<key ∧ key≤base+middle) ∨ base+middle<key ∧ key≤base+stop) ↔
      P ∨ base+start<key ∧ key≤base+stop := by
  constructor
  · intro h
    rcases h with (hp|h)|h
    · exact Or.inl hp
    · exact Or.inr ⟨h.1,by omega⟩
    · exact Or.inr ⟨by omega,h.2⟩
  · intro h
    rcases h with hp|h
    · exact Or.inl (Or.inl hp)
    · by_cases hk : key≤base+middle
      · exact Or.inl (Or.inr ⟨h.1,hk⟩)
      · exact Or.inr ⟨by omega,h.2⟩

theorem current_cnf_nusslein_long_recursive_domain (base fuel n : Nat)
    (flags : Assignment n) (keys : Fin n → Nat) (initial : CnfNussleinLongState) (key : Nat) :
    (cnfNussleinLongRecursiveState base fuel n flags keys initial).1.2.2.1 key≠none ↔
      initial.2.2.1 key≠none ∨
        (base+initial.1<key ∧ key≤base+(cnfNussleinLongRecursiveState base fuel n flags keys initial).1.1) := by
  induction fuel generalizing n initial with
  | zero =>
    simp only [cnfNussleinLongRecursiveState]
    by_cases hv : initial.2.2.1 key≠none <;> simp [hv] <;> omega
  | succ fuel ih =>
    by_cases h : n≤3
    · simp only [cnfNussleinLongRecursiveState,h,↓reduceIte]
      by_cases hv : initial.2.2.1 key≠none <;> simp [hv] <;> omega
    · simp only [cnfNussleinLongRecursiveState,h,↓reduceIte]
      rw [ih,current_cnf_nusslein_long_step_domain]
      have hc := current_cnf_nusslein_long_recursive_counter base fuel (cnfNussleinLongWidth n) (fun _ => false)
        (cnfNussleinLongReplacementKeys base initial.1 n) (cnfNussleinLongStateStep base flags keys initial)
      have hs : initial.1≤(cnfNussleinLongStateStep base flags keys initial).1 := by
        change initial.1≤initial.1+cnfNussleinLongWidth n
        omega
      exact current_cnf_numeric_domain_interval_union base initial.1 _ _ key (initial.2.2.1 key≠none) hs hc

theorem current_cnf_nusslein_long_row_domain (base : Nat) (row : List (Bool × Nat))
    (initial : CnfNussleinLongState) (key : Nat) :
    (cnfNussleinLongRowRun base row initial).1.2.2.1 key≠none ↔
      initial.2.2.1 key≠none ∨ (base+initial.1<key ∧ key≤base+(cnfNussleinLongRowRun base row initial).1.1) :=
  current_cnf_nusslein_long_recursive_domain base row.length row.length _ _ initial key

end CryptoQUBO
