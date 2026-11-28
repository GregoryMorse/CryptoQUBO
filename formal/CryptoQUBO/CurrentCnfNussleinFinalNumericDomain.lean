module
public import CryptoQUBO.CurrentCnfNussleinFamilyDomain
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNussleinFinalNumericDomain (base start stop : Nat) (initialKeys : List Nat) : List Nat :=
  initialKeys ++ List.range' (base+start+1) (stop-start)

theorem current_cnf_nusslein_phase_numeric_domain_exact (base : Nat) (rows : List (List (Bool × Nat)))
    (initial : CnfNussleinLongState) (initialKeys : List Nat)
    (hi : ∀ key,initial.2.2.1 key≠none ↔ key∈initialKeys) (key : Nat) :
    (cnfNussleinLongPhase base rows initial).1.2.2.1 key≠none ↔
      key∈cnfNussleinFinalNumericDomain base initial.1 (cnfNussleinLongPhase base rows initial).1.1 initialKeys := by
  rw [current_cnf_nusslein_long_phase_domain,hi]
  simp only [cnfNussleinFinalNumericDomain,List.mem_append,List.mem_range'_1]
  have hc := current_cnf_nusslein_long_family_counter_mono base (cnfNussleinLongPopRows rows) initial
  change initial.1≤(cnfNussleinLongPhase base rows initial).1.1 at hc
  by_cases hk : key∈initialKeys
  · simp [hk]
  · simp only [hk,false_or]
    constructor <;> intro h <;> omega

theorem current_cnf_nusslein_phase_actual_domain (base : Nat) (rows : List (List (Bool × Nat)))
    (initial : CnfNussleinLongState) (initialKeys actualKeys : List Nat)
    (hi : ∀ key,initial.2.2.1 key≠none ↔ key∈initialKeys)
    (hp : actualKeys.Perm (cnfNussleinFinalNumericDomain base initial.1
      (cnfNussleinLongPhase base rows initial).1.1 initialKeys)) :
    ∀ key,(cnfNussleinLongPhase base rows initial).1.2.2.1 key≠none ↔ key∈actualKeys := by
  intro key
  rw [current_cnf_nusslein_phase_numeric_domain_exact base rows initial initialKeys hi key]
  exact hp.mem_iff.symm

theorem current_cnf_nusslein_final_source_base_bounds (base : Nat) (rows : List (List (Bool × Nat)))
    (terminalRows : List (List Int)) (initial : CnfNussleinLongState) (initialKeys actualKeys : List Nat)
    (hi : ∀ key,initial.2.2.1 key≠none ↔ key∈initialKeys)
    (hp : actualKeys.Perm (cnfNussleinFinalNumericDomain base initial.1
      (cnfNussleinLongPhase base rows initial).1.1 initialKeys)) :
    ∀ key,(cnfNussleinLongPhase base rows initial).1.2.2.1 key≠none →
      key≤cnfCallerSourceBase terminalRows actualKeys := by
  apply current_cnf_caller_source_base_variable
  intro key hk
  exact (current_cnf_nusslein_phase_actual_domain base rows initial initialKeys actualKeys hi hp key).mp hk

theorem current_cnf_nusslein_final_domain_nodup (base start stop : Nat) (initialKeys : List Nat)
    (hd : initialKeys.Nodup) (hb : ∀ key∈initialKeys,key≤base+start) :
    (cnfNussleinFinalNumericDomain base start stop initialKeys).Nodup := by
  apply List.nodup_append'.mpr
  refine ⟨hd,List.nodup_range',List.disjoint_left.mpr ?_⟩
  intro key hk hr
  have h := hb key hk
  have hm := List.mem_range'_1.mp hr
  omega

theorem current_cnf_nusslein_phase_actual_domain_perm (base : Nat) (rows : List (List (Bool × Nat)))
    (initial : CnfNussleinLongState) (initialKeys actualKeys : List Nat)
    (hw : cnfNussleinLongWellFormed base initial)
    (hi : ∀ key,initial.2.2.1 key≠none ↔ key∈initialKeys)
    (hd : initialKeys.Nodup) (ha : actualKeys.Nodup)
    (he : ∀ key,(cnfNussleinLongPhase base rows initial).1.2.2.1 key≠none ↔ key∈actualKeys) :
    actualKeys.Perm (cnfNussleinFinalNumericDomain base initial.1
      (cnfNussleinLongPhase base rows initial).1.1 initialKeys) := by
  apply (List.perm_ext_iff_of_nodup ha (current_cnf_nusslein_final_domain_nodup base initial.1 _ initialKeys hd ?_)).mpr
  · intro key
    exact (he key).symm.trans (current_cnf_nusslein_phase_numeric_domain_exact base rows initial initialKeys hi key)
  · intro key hk
    have hn := (hi key).mpr hk
    cases hm : initial.2.2.1 key with
    | none => exact False.elim (hn hm)
    | some name => exact hw.1 key name hm

end CryptoQUBO
