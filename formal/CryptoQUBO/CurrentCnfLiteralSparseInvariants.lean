module
public import CryptoQUBO.CurrentCnfFamilyOptionalLimit
public import CryptoQUBO.CurrentCnfPreludeSparseState
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_literal_nf_sparse_canonical (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (hc : cnfSparseCanonical cursor.2.entries) :
    cnfSparseCanonical (cnfLiteralNfStep cursor C nfCandidate).2.entries := by
  exact current_cnf_prelude_events_canonical cursor.2 hc _

theorem current_cnf_literal_head_sparse_canonical
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (hc : cnfSparseCanonical cursor.2.entries) :
    cnfSparseCanonical (cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate).2.entries := by
  apply current_cnf_literal_nf_sparse_canonical
  have loop : ∀ (ps : List (Bool × String)) (store : PesNamedSparseState String),
      cnfSparseCanonical store.entries →
      cnfSparseCanonical (ps.foldl (fun acc p => pesNamedEmissionEventRun acc
        (cnfSourceImplicationEvents (pesFreshName cursor.1.used (eqCandidate cursor.1.counter)) p.2 p.1)) store).entries := by
    intro ps
    induction ps with
    | nil => intro store hs;exact hs
    | cons p rest ih => intro store hs;exact ih _ (current_cnf_prelude_events_canonical store hs _)
  exact loop _ _ hc

theorem current_cnf_literal_execution_sparse_canonical
    (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (hc : cnfSparseCanonical cursor.2.entries) :
    cnfSparseCanonical (cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C).2.entries := by
  rw [cnfLiteralExecute]
  split_ifs with hloop
  · exact current_cnf_literal_execution_sparse_canonical limit hl eqCandidate nfCandidate
      (cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate)
      (cnfSourceSplitResidual cursor.1.used cursor.1.counter C limit eqCandidate)
      (current_cnf_literal_head_sparse_canonical cursor C limit eqCandidate nfCandidate hc)
  · exact current_cnf_literal_nf_sparse_canonical cursor C nfCandidate hc
termination_by C.length
decreasing_by
  simp only [cnfSourceSplitResidual,List.length_append,List.length_drop,List.length_singleton]
  omega

theorem current_cnf_literal_nf_sparse_dictionary_ready (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (hc : cnfSparseDictionaryReady cursor.2.entries) :
    cnfSparseDictionaryReady (cnfLiteralNfStep cursor C nfCandidate).2.entries := by
  exact current_cnf_sparse_events_ready cursor.2 hc _

theorem current_cnf_literal_head_sparse_dictionary_ready
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (hc : cnfSparseDictionaryReady cursor.2.entries) :
    cnfSparseDictionaryReady (cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate).2.entries := by
  apply current_cnf_literal_nf_sparse_dictionary_ready
  have loop : ∀ (ps : List (Bool × String)) (store : PesNamedSparseState String),
      cnfSparseDictionaryReady store.entries →
      cnfSparseDictionaryReady (ps.foldl (fun acc p => pesNamedEmissionEventRun acc
        (cnfSourceImplicationEvents (pesFreshName cursor.1.used (eqCandidate cursor.1.counter)) p.2 p.1)) store).entries := by
    intro ps
    induction ps with
    | nil => intro store hs;exact hs
    | cons p rest ih => intro store hs;exact ih _ (current_cnf_sparse_events_ready store hs _)
  exact loop _ _ hc

theorem current_cnf_literal_execution_sparse_dictionary_ready
    (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (hc : cnfSparseDictionaryReady cursor.2.entries) :
    cnfSparseDictionaryReady (cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C).2.entries := by
  rw [cnfLiteralExecute]
  split_ifs with hloop
  · exact current_cnf_literal_execution_sparse_dictionary_ready limit hl eqCandidate nfCandidate
      (cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate)
      (cnfSourceSplitResidual cursor.1.used cursor.1.counter C limit eqCandidate)
      (current_cnf_literal_head_sparse_dictionary_ready cursor C limit eqCandidate nfCandidate hc)
  · exact current_cnf_literal_nf_sparse_dictionary_ready cursor C nfCandidate hc
termination_by C.length
decreasing_by
  simp only [cnfSourceSplitResidual,List.length_append,List.length_drop,List.length_singleton]
  omega

end CryptoQUBO
