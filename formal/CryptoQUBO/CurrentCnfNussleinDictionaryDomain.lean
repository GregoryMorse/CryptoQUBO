module
public import CryptoQUBO.CurrentCnfNussleinDictionaryReady
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_delta_finite_domain (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (rows : List (List Int))
    (normalizeGroup : List (List Int) → List (List Int)) :
    ∃ keys : List (String × String),keys.Nodup ∧ ∀ key,key∈keys ↔
      (cnfNussleinFilteredCaller variableKeys used vm (fun _ => none)
        rows normalizeGroup cnfNussleinEmptyStore).2.2.2.2.entries key≠none :=
  current_cnf_sparse_finite_exact_domain _
    (current_cnf_nusslein_delta_dictionary_ready variableKeys used vm rows normalizeGroup).2

theorem current_cnf_nusslein_separate_actual_dictionary (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option (List String × Nat × Nat))
    (store : PesNamedSparseState String) (hc : cnfSparseCanonical store.entries)
    (rows : List (List Int)) (normalizeGroup : List (List Int) → List (List Int))
    (keys : List (String × String)) (hn : keys.Nodup)
    (he : ∀ key,key∈keys ↔ (cnfNussleinFilteredCaller variableKeys used vm (fun _ => none)
      rows normalizeGroup cnfNussleinEmptyStore).2.2.2.2.entries key≠none) :
    cnfNussleinSeparateCaller variableKeys used vm metadata store rows normalizeGroup keys=
      cnfNussleinFilteredCaller variableKeys used vm metadata rows normalizeGroup store := by
  apply current_cnf_nusslein_separate_caller_exact variableKeys used vm metadata store hc rows normalizeGroup keys hn
  · intro key hk
    exact (current_cnf_nusslein_delta_dictionary_ready variableKeys used vm rows normalizeGroup).1 key ((he key).mp hk)
  · intro key hk
    have hd : (cnfNussleinFilteredCaller variableKeys used vm (fun _ => none)
        rows normalizeGroup cnfNussleinEmptyStore).2.2.2.2.entries key=none := by
      by_contra h
      exact hk ((he key).mpr h)
    rw [hd]
    rfl

theorem current_cnf_nusslein_separate_domain_exists (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option (List String × Nat × Nat))
    (store : PesNamedSparseState String) (hc : cnfSparseCanonical store.entries)
    (rows : List (List Int)) (normalizeGroup : List (List Int) → List (List Int)) :
    ∃ keys : List (String × String),keys.Nodup ∧
      (∀ key,key∈keys ↔ (cnfNussleinFilteredCaller variableKeys used vm (fun _ => none)
        rows normalizeGroup cnfNussleinEmptyStore).2.2.2.2.entries key≠none) ∧
      cnfNussleinSeparateCaller variableKeys used vm metadata store rows normalizeGroup keys=
        cnfNussleinFilteredCaller variableKeys used vm metadata rows normalizeGroup store := by
  obtain ⟨keys,hn,he⟩ := current_cnf_nusslein_delta_finite_domain variableKeys used vm rows normalizeGroup
  exact ⟨keys,hn,he,current_cnf_nusslein_separate_actual_dictionary variableKeys used vm metadata store hc rows normalizeGroup keys hn he⟩

end CryptoQUBO
