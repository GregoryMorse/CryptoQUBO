module
public import CryptoQUBO.CurrentMixedPreludeSparse
public import CryptoQUBO.CurrentCnfPreludeSparseState
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_mixed_prelude_step_dictionary_ready (state : PesTaggedCallerState)
    (op : MixedPreludeOperation) (initial : PesNamedSparseState String)
    (hc : cnfSparseDictionaryReady initial.entries) :
    cnfSparseDictionaryReady (mixedPreludeSparseStep state initial op).entries := by
  rcases op with op | ⟨n,m,inputs,codes,candidates,q⟩
  · cases op with
    | equality C limit candidate => exact hc
    | nf call => exact current_cnf_sparse_events_ready initial hc _
  · exact current_cnf_sparse_events_ready initial hc _

theorem current_mixed_prelude_run_dictionary_ready (state : PesTaggedCallerState)
    (operations : List MixedPreludeOperation) (initial : PesNamedSparseState String)
    (hc : cnfSparseDictionaryReady initial.entries) :
    cnfSparseDictionaryReady (mixedPreludeSparseRun state operations initial).entries := by
  induction operations generalizing state initial with
  | nil => exact hc
  | cons op rest ih => exact ih _ _ (current_mixed_prelude_step_dictionary_ready state op initial hc)

end CryptoQUBO
