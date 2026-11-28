module
public import CryptoQUBO.CurrentCnfNussleinDoubleNormalizedMinimum
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_numeric_allocation_above (base start : Nat) (vm : Nat → Option String)
    (labels : List String) (key : Nat) (hk : base+start+labels.length<key) :
    cnfCommonAllocationVarMap base start vm labels key=vm key := by
  induction labels generalizing start vm with
  | nil => rfl
  | cons name rest ih =>
    change cnfCommonAllocationVarMap base (start+1)
      (Function.update vm (cnfCommonAllocationKey base start 0) (some name)) rest key=vm key
    rw [ih _ _ (by simp only [List.length_cons] at hk;omega)]
    exact Function.update_of_ne (by unfold cnfCommonAllocationKey;simp only [List.length_cons] at hk;omega) _ _

theorem current_cnf_numeric_allocation_domain (base start : Nat) (vm : Nat → Option String)
    (labels : List String) (key : Nat) :
    cnfCommonAllocationVarMap base start vm labels key≠none ↔
      vm key≠none ∨ (base+start<key ∧ key≤base+start+labels.length) := by
  by_cases hi : base+start<key ∧ key≤base+start+labels.length
  · let j : Fin labels.length := ⟨key-(base+start+1),by omega⟩
    have hj : cnfCommonAllocationKey base start j.val=key := by
      dsimp only [j];unfold cnfCommonAllocationKey;omega
    have he := current_cnf_common_allocation_varmap_lookup base start vm labels j
    rw [hj] at he
    simp [he,hi]
  · have hf : cnfCommonAllocationVarMap base start vm labels key=vm key := by
      by_cases hl : key≤base+start
      · exact current_cnf_common_allocation_varmap_below base start vm labels key (by unfold cnfCommonAllocationKey;omega)
      · exact current_cnf_numeric_allocation_above base start vm labels key (by omega)
    simp only [hf,hi,or_false]

theorem current_cnf_nusslein_long_step_domain {n : Nat} (base : Nat)
    (flags : Assignment n) (keys : Fin n → Nat) (initial : CnfNussleinLongState) (key : Nat) :
    (cnfNussleinLongStateStep base flags keys initial).2.2.1 key≠none ↔
      initial.2.2.1 key≠none ∨ (base+initial.1<key ∧ key≤base+(cnfNussleinLongStateStep base flags keys initial).1) := by
  change cnfCommonAllocationVarMap base initial.1 initial.2.2.1
      (cnfNussleinLongLabels initial.2.1 initial.1 (cnfNussleinLongWidth n)) key≠none ↔ _
  rw [current_cnf_numeric_allocation_domain,current_cnf_nusslein_long_labels_length]
  simp only [cnfNussleinLongStateStep,add_assoc]

end CryptoQUBO
