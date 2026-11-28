module
public import CryptoQUBO.CurrentCnfNussleinAllMetadataMinimum
public import CryptoQUBO.CurrentCnfNormalizationHelperClosure
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNussleinSourceInitial (used : List String) (vm : Nat → Option String) : CnfNussleinLongState :=
  (0,used,vm,fun _ => none,cnfNussleinEmptyStore)

theorem current_cnf_nusslein_source_initial_well_formed (rows : List (List Int))
    (variableKeys : List Nat) (used : List String) (vm : Nat → Option String)
    (hkeys : ∀ key,vm key≠none → key∈variableKeys)
    (hv : ∀ key name,vm key=some name → name∈used) :
    cnfNussleinLongWellFormed (cnfCallerSourceBase rows variableKeys) (cnfNussleinSourceInitial used vm) := by
  refine ⟨?_,hv,?_,?_⟩
  · intro key name he
    change vm key=some name at he
    exact current_cnf_caller_source_base_variable rows variableKeys vm hkeys key (by rw [he];simp)
  · intro name value he
    cases he
  · intro u v he
    exact False.elim (he rfl)

theorem current_cnf_nusslein_source_initial_rows (rows : List (List Int))
    (variableKeys : List Nat) (used : List String) (vm : Nat → Option String)
    (hv : ∀ key name,vm key=some name → name∈used)
    (hi : ∀ row∈rows,∀ lit∈row,∃ name,vm lit.natAbs=some name) :
    cnfNussleinLongRowsValid (cnfCallerSourceBase rows variableKeys) (cnfNussleinSourceInitial used vm)
      (rows.map (List.map cnfNussleinNumericLiteral)) := by
  intro row hr lit hl
  obtain ⟨r,hr0,rfl⟩ := List.mem_map.mp hr
  obtain ⟨l,hl0,rfl⟩ := List.mem_map.mp hl
  obtain ⟨name,he⟩ := hi r hr0 l hl0
  exact ⟨current_cnf_caller_source_base_literal rows variableKeys r hr0 l hl0,name,he,hv _ name he⟩

theorem current_cnf_nusslein_source_initial_metadata (used : List String) (vm : Nat → Option String)
    (x : String → Bool) : cnfNussleinLongMetadataConsistent (cnfNussleinSourceInitial used vm).2.2.2.1 x := by
  intro name value he
  cases he

theorem current_cnf_nusslein_source_initial_canonical (used : List String) (vm : Nat → Option String) :
    cnfSparseCanonical (cnfNussleinSourceInitial used vm).2.2.2.2.entries := by
  intro key he
  cases he

theorem current_cnf_nusslein_source_initial_energy {N : Nat} (names : Fin N → String)
    (used : List String) (vm : Nat → Option String) (x : String → Bool) :
    pesNamedFiniteEnergy names (cnfNussleinSourceInitial used vm).2.2.2.2 x=0 :=
  current_cnf_nusslein_empty_store_energy names x

end CryptoQUBO
