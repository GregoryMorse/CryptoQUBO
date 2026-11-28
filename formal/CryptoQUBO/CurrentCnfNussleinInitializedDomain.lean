module
public import CryptoQUBO.CurrentCnfNussleinInitializedMinimum
public import CryptoQUBO.CurrentCnfNussleinFinalNumericDomain
public import CryptoQUBO.CurrentCnfNussleinDictionaryDomain
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_initialized_actual_domain (rows : List (List Int))
    (initialKeys actualKeys : List Nat) (used : List String) (vm : Nat → Option String)
    (hi : ∀ key,vm key≠none ↔ key∈initialKeys) (hd : initialKeys.Nodup)
    (hv : ∀ key name,vm key=some name → name∈used) (ha : actualKeys.Nodup) :
    let base := cnfCallerSourceBase rows initialKeys
    let result := cnfNussleinLongPhase base (rows.map (List.map cnfNussleinNumericLiteral)) (cnfNussleinSourceInitial used vm)
    (∀ key,result.1.2.2.1 key≠none ↔ key∈actualKeys) →
    actualKeys.Perm (cnfNussleinFinalNumericDomain base 0 result.1.1 initialKeys) ∧
      ∀ terminalRows key,result.1.2.2.1 key≠none → key≤cnfCallerSourceBase terminalRows actualKeys := by
  intro base result he
  have hw := current_cnf_nusslein_source_initial_well_formed rows initialKeys used vm (fun k h => (hi k).mp h) hv
  have hp := current_cnf_nusslein_phase_actual_domain_perm base (rows.map (List.map cnfNussleinNumericLiteral))
    (cnfNussleinSourceInitial used vm) initialKeys actualKeys hw hi hd ha he
  exact ⟨hp,fun terminalRows => current_cnf_nusslein_final_source_base_bounds base
    (rows.map (List.map cnfNussleinNumericLiteral)) terminalRows (cnfNussleinSourceInitial used vm)
      initialKeys actualKeys hi hp⟩

theorem current_cnf_nusslein_initialized_store_canonical (rows : List (List Int))
    (initialKeys : List Nat) (used : List String) (vm : Nat → Option String) :
    cnfSparseCanonical (cnfNussleinLongPhase (cnfCallerSourceBase rows initialKeys)
      (rows.map (List.map cnfNussleinNumericLiteral)) (cnfNussleinSourceInitial used vm)).1.2.2.2.2.entries :=
  current_cnf_nusslein_long_phase_canonical _ _ _ (current_cnf_nusslein_source_initial_canonical used vm)

end CryptoQUBO
