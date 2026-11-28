module
public import CryptoQUBO.CurrentCnfSparseFiniteKeys
public import CryptoQUBO.CurrentCnfNussleinSeparateCaller
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_named_dictionary_ready {p : Nat} (kind : Fin p → Fin 8)
    (a b c s : Fin p → String) (order : List (Fin p)) (initial : PesNamedSparseState String)
    (h : cnfSparseDictionaryReady initial.entries) :
    cnfSparseDictionaryReady (cnfNussleinNamedRun kind a b c s order initial).entries := by
  induction order generalizing initial with
  | nil => exact h
  | cons j rest ih => exact ih _ (current_cnf_sparse_events_ready initial h _)

theorem current_cnf_nusslein_group_step_dictionary_ready (base : Nat)
    (initial : CnfNussleinGroupState) (rows : List (List Int))
    (h : cnfSparseDictionaryReady initial.2.2.2.2.entries) :
    cnfSparseDictionaryReady (cnfNussleinGroupStep base initial rows).2.2.2.2.entries := by
  exact current_cnf_nusslein_named_dictionary_ready _ _ _ _ _ _ _ h

theorem current_cnf_nusslein_group_run_dictionary_ready (base : Nat)
    (initial : CnfNussleinGroupState) (groups : List (List (List Int)))
    (h : cnfSparseDictionaryReady initial.2.2.2.2.entries) :
    cnfSparseDictionaryReady (cnfNussleinGroupRun base groups initial).2.2.2.2.entries := by
  induction groups generalizing initial with
  | nil => exact h
  | cons rows rest ih => exact ih _ (current_cnf_nusslein_group_step_dictionary_ready base initial rows h)

theorem current_cnf_short_family_dictionary_ready (rows : List (Bool × List (Bool × String)))
    (initial : PesNamedSparseState String) (h : cnfSparseDictionaryReady initial.entries) :
    cnfSparseDictionaryReady (cnfShortFamilyRun rows initial).entries := by
  induction rows generalizing initial with
  | nil => exact h
  | cons row rest ih => exact ih _ (current_cnf_sparse_events_ready initial h _)

theorem current_cnf_nusslein_whole_dictionary_ready (base : Nat)
    (initial : CnfNussleinGroupState) (groups : List (List (List Int))) (rows : List (List Int))
    (h : cnfSparseDictionaryReady initial.2.2.2.2.entries) :
    cnfSparseDictionaryReady (cnfNussleinWholeRun base groups rows initial).2.2.2.2.entries := by
  apply current_cnf_short_family_dictionary_ready
  exact current_cnf_nusslein_group_run_dictionary_ready base initial groups h

theorem current_cnf_nusslein_caller_dictionary_ready (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option (List String × Nat × Nat))
    (initial : PesNamedSparseState String) (rows : List (List Int))
    (normalizeGroup : List (List Int) → List (List Int))
    (h : cnfSparseDictionaryReady initial.entries) :
    cnfSparseDictionaryReady
      (cnfNussleinFilteredCaller variableKeys used vm metadata rows normalizeGroup initial).2.2.2.2.entries :=
  current_cnf_nusslein_whole_dictionary_ready _ _ _ _ h

theorem current_cnf_nusslein_delta_dictionary_ready (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (rows : List (List Int))
    (normalizeGroup : List (List Int) → List (List Int)) :
    cnfSparseDictionaryReady (cnfNussleinFilteredCaller variableKeys used vm (fun _ => none)
      rows normalizeGroup cnfNussleinEmptyStore).2.2.2.2.entries :=
  current_cnf_nusslein_caller_dictionary_ready variableKeys used vm (fun _ => none)
    cnfNussleinEmptyStore rows normalizeGroup current_cnf_sparse_empty_ready

end CryptoQUBO
