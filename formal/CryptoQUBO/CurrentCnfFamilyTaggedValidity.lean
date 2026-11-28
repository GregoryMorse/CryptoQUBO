module
public import CryptoQUBO.CurrentMixedSourceCnfRawEntry
public import CryptoQUBO.CurrentCnfFamilyFiniteEnergy
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_literal_nf_dictionary_valid
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (hv : cnfPreludeDictionaryValid cursor.1.dictionary) :
    cnfPreludeDictionaryValid (cnfLiteralNfStep cursor C nfCandidate).1.dictionary := by
  apply current_cnf_prelude_dictionary_insert_many cursor.1.dictionary hv
  intro p hp
  obtain ⟨j,rfl⟩ := List.mem_ofFn.mp hp
  exact Or.inr rfl

theorem current_cnf_literal_head_dictionary_valid
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (hv : cnfPreludeDictionaryValid cursor.1.dictionary) :
    cnfPreludeDictionaryValid (cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate).1.dictionary := by
  apply current_cnf_literal_nf_dictionary_valid
  exact current_cnf_prelude_dictionary_insert cursor.1.dictionary hv _ _ (Or.inr rfl)

theorem current_cnf_literal_execution_dictionary_valid
    (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (hv : cnfPreludeDictionaryValid cursor.1.dictionary) :
    cnfPreludeDictionaryValid (cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C).1.dictionary := by
  rw [cnfLiteralExecute]
  split_ifs with hloop
  · exact current_cnf_literal_execution_dictionary_valid limit hl eqCandidate nfCandidate
      (cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate)
      (cnfSourceSplitResidual cursor.1.used cursor.1.counter C limit eqCandidate)
      (current_cnf_literal_head_dictionary_valid cursor C limit eqCandidate nfCandidate hv)
  · exact current_cnf_literal_nf_dictionary_valid cursor C nfCandidate hv
termination_by C.length
decreasing_by
  simp only [cnfSourceSplitResidual,List.length_append,List.length_drop,List.length_singleton]
  omega

theorem current_cnf_family_dictionary_valid
    (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String)))
    (hv : cnfPreludeDictionaryValid cursor.1.dictionary) :
    cnfPreludeDictionaryValid (cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows).1.dictionary := by
  induction rows generalizing cursor with
  | nil => exact hv
  | cons C rest ih => exact ih _ (current_cnf_literal_execution_dictionary_valid limit hl eqCandidate nfCandidate cursor C hv)

end CryptoQUBO
