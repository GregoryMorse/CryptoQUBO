module
public import CryptoQUBO.CurrentCnfPreludeSourceFamily
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_prelude_events_canonical (store : PesNamedSparseState String)
    (hc : cnfSparseCanonical store.entries) (events : List (PesNamedEmissionEvent String)) :
    cnfSparseCanonical (pesNamedEmissionEventRun store events).entries := by
  induction events generalizing store with
  | nil => exact hc
  | cons event rest ih =>
    apply ih
    cases event with
    | inl v => exact hc
    | inr p => exact current_cnf_sparse_add_canonical store.entries hc p.2.1 p.2.2 p.1

theorem current_cnf_prelude_sparse_canonical (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) (store : PesNamedSparseState String)
    (hc : cnfSparseCanonical store.entries) :
    cnfSparseCanonical (pesLiteralNamedSparseRun state operations store).entries := by
  induction operations generalizing state store with
  | nil => exact hc
  | cons op rest ih =>
    cases op with
    | equality C limit candidate => exact ih _ _ hc
    | nf call => exact ih _ _ (current_cnf_prelude_events_canonical store hc (pesLiteralNfNamedEvents (state,call)))

theorem current_cnf_prelude_sparse_dictionary_ready (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) (store : PesNamedSparseState String)
    (hc : cnfSparseDictionaryReady store.entries) :
    cnfSparseDictionaryReady (pesLiteralNamedSparseRun state operations store).entries := by
  induction operations generalizing state store with
  | nil => exact hc
  | cons op rest ih =>
    cases op with
    | equality C limit candidate => exact ih _ _ hc
    | nf call => exact ih _ _ (current_cnf_sparse_events_ready store hc (pesLiteralNfNamedEvents (state,call)))

theorem current_cnf_prelude_sparse_exact_dictionary (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) (store : PesNamedSparseState String)
    (hc : cnfSparseDictionaryReady store.entries) :
    ∃ keys : List (String × String),keys.Nodup ∧ ∀ key,key∈keys ↔
      (pesLiteralNamedSparseRun state operations store).entries key≠none :=
  current_cnf_sparse_finite_exact_domain _ (current_cnf_prelude_sparse_dictionary_ready state operations store hc).2

theorem current_cnf_prelude_named_canonical (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) (store : PesNamedSparseState String)
    (hc : cnfSparseCanonical store.entries) :
    cnfSparseCanonical (pesLiteralNamedCallerRun state operations store).2.entries := by
  rw [current_pes_literal_named_caller_run]
  exact current_cnf_prelude_sparse_canonical state operations store hc

theorem current_cnf_prelude_named_exact_dictionary (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) (store : PesNamedSparseState String)
    (hc : cnfSparseDictionaryReady store.entries) :
    ∃ keys : List (String × String),keys.Nodup ∧ ∀ key,key∈keys ↔
      (pesLiteralNamedCallerRun state operations store).2.entries key≠none := by
  rw [current_pes_literal_named_caller_run]
  exact current_cnf_prelude_sparse_exact_dictionary state operations store hc

end CryptoQUBO
