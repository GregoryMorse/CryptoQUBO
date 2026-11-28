module
public import CryptoQUBO.CurrentCnfNussleinInitializedEmpty
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNussleinReturnedState (state : CnfNussleinGroupState) :=
  (state.2.1,state.2.2.1,state.2.2.2.1,state.2.2.2.2)

def cnfNussleinSourceFinal (variableKeys : List Nat) (initial : CnfNussleinGroupState)
    (rows : List (List Int)) (normalizeGroup : List (List Int) → List (List Int))
    (dictionaryKeys : List (String × String)) : CnfNussleinGroupState :=
  if rows=[] then initial else cnfNussleinSeparateCaller variableKeys initial.2.1 initial.2.2.1
    initial.2.2.2.1 initial.2.2.2.2 rows normalizeGroup dictionaryKeys

theorem current_cnf_nusslein_empty_returned_state (variableKeys : List Nat)
    (initial : CnfNussleinGroupState) (normalizeGroup : List (List Int) → List (List Int)) :
    cnfNussleinReturnedState (cnfNussleinFilteredCaller variableKeys initial.2.1 initial.2.2.1
      initial.2.2.2.1 [] normalizeGroup initial.2.2.2.2)=cnfNussleinReturnedState initial := by
  rfl

theorem current_cnf_nusslein_source_final_returned (variableKeys : List Nat)
    (initial : CnfNussleinGroupState) (hc : cnfSparseCanonical initial.2.2.2.2.entries)
    (rows : List (List Int)) (normalizeGroup : List (List Int) → List (List Int))
    (dictionaryKeys : List (String × String)) (hd : dictionaryKeys.Nodup)
    (he : ∀ key,key∈dictionaryKeys ↔ (cnfNussleinFilteredCaller variableKeys initial.2.1 initial.2.2.1
      (fun _ => none) rows normalizeGroup cnfNussleinEmptyStore).2.2.2.2.entries key≠none) :
    cnfNussleinReturnedState (cnfNussleinSourceFinal variableKeys initial rows normalizeGroup dictionaryKeys)=
      cnfNussleinReturnedState (cnfNussleinFilteredCaller variableKeys initial.2.1 initial.2.2.1
        initial.2.2.2.1 rows normalizeGroup initial.2.2.2.2) := by
  by_cases hr : rows=[]
  · subst rows
    simp only [cnfNussleinSourceFinal,↓reduceIte]
    exact (current_cnf_nusslein_empty_returned_state variableKeys initial normalizeGroup).symm
  · simp only [cnfNussleinSourceFinal,hr,↓reduceIte]
    rw [current_cnf_nusslein_separate_actual_dictionary variableKeys initial.2.1 initial.2.2.1
      initial.2.2.2.1 initial.2.2.2.2 hc rows normalizeGroup dictionaryKeys hd he]

theorem current_cnf_nusslein_source_final_empty_counter (variableKeys : List Nat)
    (initial : CnfNussleinGroupState) (normalizeGroup : List (List Int) → List (List Int))
    (dictionaryKeys : List (String × String)) :
    (cnfNussleinSourceFinal variableKeys initial [] normalizeGroup dictionaryKeys).1=initial.1 := by
  rfl

end CryptoQUBO
