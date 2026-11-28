module
public import CryptoQUBO.CurrentPesNamedEmissionEvents
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfSparsePairKeys (store : (String × String) → Option Int) : Prop :=
  ∀ key,store key≠none → pesNamedSparseKey key.1 key.2=key

theorem current_cnf_sparse_key_idempotent (a b : String) :
    pesNamedSparseKey (pesNamedSparseKey a b).1 (pesNamedSparseKey a b).2=pesNamedSparseKey a b := by
  by_cases h : a≤b
  · simp [pesNamedSparseKey,h]
  · have hb : b≤a := le_of_not_ge h
    simp [pesNamedSparseKey,h,hb]

theorem current_cnf_sparse_empty_pair_keys : cnfSparsePairKeys (fun _ => none) := by
  intro key h
  exact False.elim (h rfl)

theorem current_cnf_sparse_add_pair_keys (store : (String × String) → Option Int)
    (h : cnfSparsePairKeys store) (a b : String) (v : Int) :
    cnfSparsePairKeys (pesNamedSparseAdd store a b v) := by
  intro key hk
  by_cases he : key=pesNamedSparseKey a b
  · subst key
    exact current_cnf_sparse_key_idempotent a b
  · apply h key
    simpa [pesNamedSparseAdd,Function.update_apply,he] using hk

theorem current_cnf_sparse_event_pair_keys (state : PesNamedSparseState String)
    (h : cnfSparsePairKeys state.entries) (event : PesNamedEmissionEvent String) :
    cnfSparsePairKeys (pesNamedEmissionEventStep state event).entries := by
  cases event with
  | inl v => exact h
  | inr p => exact current_cnf_sparse_add_pair_keys state.entries h p.2.1 p.2.2 p.1

theorem current_cnf_sparse_events_pair_keys (state : PesNamedSparseState String)
    (h : cnfSparsePairKeys state.entries) (events : List (PesNamedEmissionEvent String)) :
    cnfSparsePairKeys (pesNamedEmissionEventRun state events).entries := by
  induction events generalizing state with
  | nil => exact h
  | cons e rest ih => exact ih _ (current_cnf_sparse_event_pair_keys state h e)

end CryptoQUBO
