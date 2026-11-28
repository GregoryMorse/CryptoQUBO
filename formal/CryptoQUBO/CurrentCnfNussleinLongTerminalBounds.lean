module
public import CryptoQUBO.CurrentCnfNussleinLongSignedRows
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_long_recursive_above (base fuel n lower : Nat)
    (flags : Assignment n) (keys : Fin n → Nat) (initial : CnfNussleinLongState)
    (hb : lower≤base+initial.1) (hk : ∀ i,lower<keys i) :
    ∀ lit∈(cnfNussleinLongRecursiveState base fuel n flags keys initial).2,lower<lit.2 := by
  induction fuel generalizing n initial with
  | zero =>
    intro lit hl
    obtain ⟨i,rfl⟩ := List.mem_ofFn.mp hl
    exact hk i
  | succ fuel ih =>
    by_cases h : n≤3
    · simp only [cnfNussleinLongRecursiveState,h,↓reduceIte]
      intro lit hl
      obtain ⟨i,rfl⟩ := List.mem_ofFn.mp hl
      exact hk i
    · simp only [cnfNussleinLongRecursiveState,h,↓reduceIte]
      apply ih
      · change lower≤base+(initial.1+cnfNussleinLongWidth n)
        omega
      · intro j
        unfold cnfNussleinLongReplacementKeys
        omega

theorem current_cnf_nusslein_long_recursive_nonempty (base fuel n : Nat)
    (flags : Assignment n) (keys : Fin n → Nat) (initial : CnfNussleinLongState) (hn : 0<n) :
    (cnfNussleinLongRecursiveState base fuel n flags keys initial).2≠[] := by
  induction fuel generalizing n initial with
  | zero =>
    change List.ofFn (fun i => (flags i,keys i))≠[]
    intro he
    have hh := congrArg List.length he
    simp only [List.length_ofFn,List.length_nil] at hh
    omega
  | succ fuel ih =>
    by_cases h : n≤3
    · simp only [cnfNussleinLongRecursiveState,h,↓reduceIte]
      intro he
      have hh := congrArg List.length he
      simp only [List.length_ofFn,List.length_nil] at hh
      omega
    · simp only [cnfNussleinLongRecursiveState,h,↓reduceIte]
      exact ih _ _ _ _ (current_cnf_nusslein_long_width_positive n)

theorem current_cnf_nusslein_long_recursive_nodup (base fuel n : Nat)
    (flags : Assignment n) (keys : Fin n → Nat) (initial : CnfNussleinLongState)
    (hn : Function.Injective (fun i => (flags i,keys i))) :
    (cnfNussleinLongRecursiveState base fuel n flags keys initial).2.Nodup := by
  induction fuel generalizing n initial with
  | zero => exact List.nodup_ofFn.mpr hn
  | succ fuel ih =>
    by_cases h : n≤3
    · simpa only [cnfNussleinLongRecursiveState,h,↓reduceIte] using List.nodup_ofFn.mpr hn
    · simp only [cnfNussleinLongRecursiveState,h,↓reduceIte]
      apply ih
      intro i j he
      have hkey := congrArg Prod.snd he
      change base+initial.1+1+i.val=base+initial.1+1+j.val at hkey
      exact Fin.ext (by omega)

theorem current_cnf_nusslein_long_row_new_terminal (base : Nat) (row : List (Bool × Nat))
    (initial : CnfNussleinLongState) (hl : 3<row.length) :
    (cnfNussleinLongRowRun base row initial).2≠[] ∧
    (cnfNussleinLongRowRun base row initial).2.Nodup ∧
    (∀ lit∈(cnfNussleinLongRowRun base row initial).2,base+initial.1<lit.2) := by
  cases row with
  | nil => simp at hl
  | cons head tail =>
    have hstop : ¬tail.length+1≤3 := by simpa only [List.length_cons] using (not_le.mpr hl)
    unfold cnfNussleinLongRowRun
    simp only [List.length_cons,cnfNussleinLongRecursiveState,hstop,↓reduceIte]
    refine ⟨current_cnf_nusslein_long_recursive_nonempty _ _ _ _ _ _
      (current_cnf_nusslein_long_width_positive _),?_,?_⟩
    · apply current_cnf_nusslein_long_recursive_nodup
      intro i j hh
      have hkey := congrArg Prod.snd hh
      change base+initial.1+1+i.val=base+initial.1+1+j.val at hkey
      exact Fin.ext (by omega)
    · apply current_cnf_nusslein_long_recursive_above
      · change base+initial.1≤base+(initial.1+cnfNussleinLongWidth (tail.length+1))
        omega
      · intro j
        unfold cnfNussleinLongReplacementKeys
        omega

end CryptoQUBO
