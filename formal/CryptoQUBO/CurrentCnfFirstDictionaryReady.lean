module
public import CryptoQUBO.CurrentCnfWholeFull30Caller
public import CryptoQUBO.CurrentCnfNussleinDictionaryReady
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_first_dictionary_ready {p : Nat} (vm : Nat → Option String)
    (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int) (order : List (Fin p))
    (initial : PesNamedSparseState String) (h : cnfSparseDictionaryReady initial.entries) :
    cnfSparseDictionaryReady (cnfFirstDictionaryRun vm ids coeff order initial).entries := by
  induction order generalizing initial with
  | nil => exact h
  | cons j rest ih => exact ih _ (current_cnf_sparse_events_ready initial h _)

end CryptoQUBO
