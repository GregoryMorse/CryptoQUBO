module
public import CryptoQUBO.CurrentCnfFamilyIncomingFrame
public import CryptoQUBO.CurrentCnfFamilyOptionalLimit
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_family_tagged_reserved
    (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String)))
    (seeds : List String) (h : PesTaggedReady cursor.1.dictionary seeds cursor.1.used)
    (hv : cnfPreludeDictionaryValid cursor.1.dictionary)
    (ha : ∀ C∈rows,∀ p∈C,p.2∈pesTaggedAvailableNames cursor.1.dictionary.values cursor.1.dictionary.keys seeds) :
    cnfPreludeTaggedReserved (cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows).1.used
      (cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows).1.dictionary.values :=
  current_cnf_prelude_ready_reserved _ seeds
    (current_cnf_family_ready limit hl eqCandidate nfCandidate cursor rows seeds h ha)
    (current_cnf_family_dictionary_valid limit hl eqCandidate nfCandidate cursor rows hv)

theorem current_cnf_family_optional_tagged_reserved
    (limit : Option Nat) (hl : ∀ bound,limit=some bound → 3≤bound)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String)))
    (seeds : List String) (h : PesTaggedReady cursor.1.dictionary seeds cursor.1.used)
    (hv : cnfPreludeDictionaryValid cursor.1.dictionary)
    (ha : ∀ C∈rows,∀ p∈C,p.2∈pesTaggedAvailableNames cursor.1.dictionary.values cursor.1.dictionary.keys seeds) :
    cnfPreludeTaggedReserved (cnfFamilyOptionalExecute limit hl cursor rows).1.used
      (cnfFamilyOptionalExecute limit hl cursor rows).1.dictionary.values :=
  current_cnf_family_tagged_reserved _ _ _ _ cursor rows seeds h hv ha

end CryptoQUBO
