module
public import CryptoQUBO.CurrentCnfLiteralSparseInvariants
public import CryptoQUBO.CurrentCnfPreludeSparseState
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_family_sparse_canonical
    (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String)))
    (hc : cnfSparseCanonical cursor.2.entries) :
    cnfSparseCanonical (cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows).2.entries := by
  induction rows generalizing cursor with
  | nil => exact hc
  | cons C rest ih => exact ih _ (current_cnf_literal_execution_sparse_canonical limit hl eqCandidate nfCandidate cursor C hc)

theorem current_cnf_family_optional_sparse_canonical
    (limit : Option Nat) (hl : ∀ bound,limit=some bound → 3≤bound)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String)))
    (hc : cnfSparseCanonical cursor.2.entries) :
    cnfSparseCanonical (cnfFamilyOptionalExecute limit hl cursor rows).2.entries :=
  current_cnf_family_sparse_canonical _ _ _ _ cursor rows hc

theorem current_cnf_family_sparse_dictionary_ready
    (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String)))
    (hc : cnfSparseDictionaryReady cursor.2.entries) :
    cnfSparseDictionaryReady (cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows).2.entries := by
  induction rows generalizing cursor with
  | nil => exact hc
  | cons C rest ih => exact ih _ (current_cnf_literal_execution_sparse_dictionary_ready limit hl eqCandidate nfCandidate cursor C hc)

theorem current_cnf_family_optional_sparse_dictionary_ready
    (limit : Option Nat) (hl : ∀ bound,limit=some bound → 3≤bound)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String)))
    (hc : cnfSparseDictionaryReady cursor.2.entries) :
    cnfSparseDictionaryReady (cnfFamilyOptionalExecute limit hl cursor rows).2.entries :=
  current_cnf_family_sparse_dictionary_ready _ _ _ _ cursor rows hc

end CryptoQUBO
