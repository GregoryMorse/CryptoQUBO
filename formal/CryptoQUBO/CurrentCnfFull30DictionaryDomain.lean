module
public import CryptoQUBO.CurrentCnfCommonFull30DictionaryReady
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_whole_full30_dictionary_ready {p : Nat} (base start : Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option ((String × String) × Nat))
    (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int) (order : List (Fin p))
    (groups : List ((Nat × Nat) × List (List Int))) (rows : List (List Int))
    (excluded : List Int → Bool) (initial : PesNamedSparseState String)
    (h : cnfSparseDictionaryReady initial.entries) :
    cnfSparseDictionaryReady
      (cnfWholeFull30Run base start used vm metadata ids coeff order groups rows excluded initial).2.2.2.2.entries := by
  apply current_cnf_short_family_dictionary_ready
  exact current_cnf_common_full30_dynamic_dictionary_ready base groups (List.finRange groups.length) _
    (current_cnf_first_dictionary_ready vm ids coeff order initial h)

theorem current_cnf_filtered_full30_dictionary_ready (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option ((String × String) × Nat))
    (rows : List (List Int)) (initial : PesNamedSparseState String)
    (h : cnfSparseDictionaryReady initial.entries) :
    cnfSparseDictionaryReady (cnfFilteredFull30Caller variableKeys used vm metadata rows initial).2.2.2.2.entries :=
  current_cnf_whole_full30_dictionary_ready _ _ _ _ _ _ _ _ _ _ _ _ h

theorem current_cnf_filtered_full30_exact_dictionary (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option ((String × String) × Nat))
    (rows : List (List Int)) :
    let store := (cnfFilteredFull30Caller variableKeys used vm metadata rows cnfNussleinEmptyStore).2.2.2.2
    ∃ keys : List (String × String),keys.Nodup ∧
      (∀ key∈keys,pesNamedSparseKey key.1 key.2=key) ∧
      (∀ key,key∈keys ↔ store.entries key≠none) ∧
      (∀ key,key∉keys → (store.entries key).getD 0=0) := by
  intro store
  have hr := current_cnf_filtered_full30_dictionary_ready variableKeys used vm metadata rows
    cnfNussleinEmptyStore current_cnf_sparse_empty_ready
  obtain ⟨keys,hd,hk⟩ := current_cnf_sparse_finite_exact_domain store.entries hr.2
  refine ⟨keys,hd,fun key hm => hr.1 key ((hk key).mp hm),hk,?_⟩
  intro key hn
  have he : store.entries key=none := by
    by_contra he
    exact hn ((hk key).mpr he)
  simp [he]

end CryptoQUBO
