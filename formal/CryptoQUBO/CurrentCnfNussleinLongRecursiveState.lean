module
public import CryptoQUBO.CurrentCnfNussleinLongWellFormed
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- A single source stack chain. Fuel n is enough for a width-at-most-three terminal clause.
-- The fuel-zero branch retains the unreduced clause; it grants no termination credit.
def cnfNussleinLongRecursiveState (base : Nat) : (fuel n : Nat) → Assignment n →
    (Fin n → Nat) → CnfNussleinLongState → CnfNussleinLongState × List (Bool × Nat)
  | 0,n,flags,keys,initial => (initial,List.ofFn (fun i : Fin n => (flags i,keys i)))
  | fuel+1,n,flags,keys,initial =>
    if n≤3 then (initial,List.ofFn (fun i : Fin n => (flags i,keys i)))
    else cnfNussleinLongRecursiveState base fuel (cnfNussleinLongWidth n) (fun _ => false)
      (cnfNussleinLongReplacementKeys base initial.1 n) (cnfNussleinLongStateStep base flags keys initial)

theorem current_cnf_nusslein_long_recursive_well_formed (base fuel n : Nat)
    (flags : Assignment n) (keys : Fin n → Nat) (initial : CnfNussleinLongState)
    (hw : cnfNussleinLongWellFormed base initial)
    (hb : ∀ i,keys i≤base+initial.1)
    (hi : ∀ i,(initial.2.2.1 (keys i)).getD ""∈initial.2.1) :
    cnfNussleinLongWellFormed base (cnfNussleinLongRecursiveState base fuel n flags keys initial).1 := by
  induction fuel generalizing n initial with
  | zero => exact hw
  | succ fuel ih =>
    by_cases h : n≤3
    · simpa only [cnfNussleinLongRecursiveState,h,↓reduceIte] using hw
    · simp only [cnfNussleinLongRecursiveState,h,↓reduceIte]
      exact ih _ _ _ _ (current_cnf_nusslein_long_step_well_formed base flags keys initial hw hb hi)
        (current_cnf_nusslein_long_replacement_bound base flags keys initial)
        (current_cnf_nusslein_long_replacement_reserved base flags keys initial)

theorem current_cnf_nusslein_long_recursive_terminal (base fuel n : Nat)
    (flags : Assignment n) (keys : Fin n → Nat) (initial : CnfNussleinLongState) (hf : n≤fuel) :
    (cnfNussleinLongRecursiveState base fuel n flags keys initial).2.length≤3 := by
  induction fuel generalizing n initial with
  | zero => simp only [cnfNussleinLongRecursiveState,List.length_ofFn];omega
  | succ fuel ih =>
    by_cases h : n≤3
    · simp only [cnfNussleinLongRecursiveState,h,↓reduceIte,List.length_ofFn]
    · simp only [cnfNussleinLongRecursiveState,h,↓reduceIte]
      have hw := current_cnf_nusslein_long_width_decreases n (by omega)
      exact ih _ _ _ _ (by omega)

theorem current_cnf_nusslein_long_recursive_used (base fuel n : Nat)
    (flags : Assignment n) (keys : Fin n → Nat) (initial : CnfNussleinLongState)
    (name : String) (hn : name∈initial.2.1) :
    name∈(cnfNussleinLongRecursiveState base fuel n flags keys initial).1.2.1 := by
  induction fuel generalizing n initial with
  | zero => exact hn
  | succ fuel ih =>
    by_cases h : n≤3
    · simpa only [cnfNussleinLongRecursiveState,h,↓reduceIte] using hn
    · simp only [cnfNussleinLongRecursiveState,h,↓reduceIte]
      exact ih _ _ _ _ (current_cnf_nusslein_long_used_mono base flags keys initial name hn)

theorem current_cnf_nusslein_long_recursive_counter (base fuel n : Nat)
    (flags : Assignment n) (keys : Fin n → Nat) (initial : CnfNussleinLongState) :
    initial.1≤(cnfNussleinLongRecursiveState base fuel n flags keys initial).1.1 := by
  induction fuel generalizing n initial with
  | zero => exact le_refl _
  | succ fuel ih =>
    by_cases h : n≤3
    · simp only [cnfNussleinLongRecursiveState,h,↓reduceIte];exact le_refl _
    · simp only [cnfNussleinLongRecursiveState,h,↓reduceIte]
      have ht := ih (cnfNussleinLongWidth n) (fun _ => false)
        (cnfNussleinLongReplacementKeys base initial.1 n) (cnfNussleinLongStateStep base flags keys initial)
      change initial.1+cnfNussleinLongWidth n≤_ at ht
      omega

theorem current_cnf_nusslein_long_recursive_old_numeric (base fuel n : Nat)
    (flags : Assignment n) (keys : Fin n → Nat) (initial : CnfNussleinLongState)
    (key : Nat) (hk : key≤base+initial.1) :
    (cnfNussleinLongRecursiveState base fuel n flags keys initial).1.2.2.1 key=initial.2.2.1 key := by
  induction fuel generalizing n initial with
  | zero => rfl
  | succ fuel ih =>
    by_cases h : n≤3
    · simp only [cnfNussleinLongRecursiveState,h,↓reduceIte]
    · simp only [cnfNussleinLongRecursiveState,h,↓reduceIte]
      have hk' : key≤base+(cnfNussleinLongStateStep base flags keys initial).1 := by
        change key≤base+(initial.1+cnfNussleinLongWidth n)
        omega
      rw [ih _ _ _ _ hk',current_cnf_nusslein_long_state_old_numeric base flags keys initial key hk]

theorem current_cnf_nusslein_long_recursive_old_metadata (base fuel n : Nat)
    (flags : Assignment n) (keys : Fin n → Nat) (initial : CnfNussleinLongState)
    (hb : ∀ i,keys i≤base+initial.1) (name : String) (hn : name∈initial.2.1) :
    (cnfNussleinLongRecursiveState base fuel n flags keys initial).1.2.2.2.1 name=initial.2.2.2.1 name := by
  induction fuel generalizing n initial with
  | zero => rfl
  | succ fuel ih =>
    by_cases h : n≤3
    · simp only [cnfNussleinLongRecursiveState,h,↓reduceIte]
    · simp only [cnfNussleinLongRecursiveState,h,↓reduceIte]
      rw [ih _ _ _ _ (current_cnf_nusslein_long_replacement_bound base flags keys initial)
        (current_cnf_nusslein_long_used_mono base flags keys initial name hn),
        current_cnf_nusslein_long_state_old_metadata base flags keys initial hb name hn]

theorem current_cnf_nusslein_long_recursive_clause_valid (base fuel n : Nat)
    (flags : Assignment n) (keys : Fin n → Nat) (initial : CnfNussleinLongState)
    (hb : ∀ i,keys i≤base+initial.1)
    (hi : ∀ i,(initial.2.2.1 (keys i)).getD ""∈initial.2.1) :
    ∀ lit∈(cnfNussleinLongRecursiveState base fuel n flags keys initial).2,
      lit.2≤base+(cnfNussleinLongRecursiveState base fuel n flags keys initial).1.1 ∧
      (((cnfNussleinLongRecursiveState base fuel n flags keys initial).1.2.2.1) lit.2).getD ""∈
        (cnfNussleinLongRecursiveState base fuel n flags keys initial).1.2.1 := by
  induction fuel generalizing n initial with
  | zero =>
    intro lit hl
    obtain ⟨i,rfl⟩ := List.mem_ofFn.mp hl
    exact ⟨hb i,hi i⟩
  | succ fuel ih =>
    by_cases h : n≤3
    · simp only [cnfNussleinLongRecursiveState,h,↓reduceIte]
      intro lit hl
      obtain ⟨i,rfl⟩ := List.mem_ofFn.mp hl
      exact ⟨hb i,hi i⟩
    · simp only [cnfNussleinLongRecursiveState,h,↓reduceIte]
      exact ih _ _ _ _ (current_cnf_nusslein_long_replacement_bound base flags keys initial)
        (current_cnf_nusslein_long_replacement_reserved base flags keys initial)

end CryptoQUBO
