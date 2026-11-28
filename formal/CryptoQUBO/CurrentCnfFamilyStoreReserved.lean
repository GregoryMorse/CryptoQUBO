module
public import CryptoQUBO.CurrentCnfLiteralStoreReserved
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_family_store_reserved
    (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String)))
    (hi : ∀ C∈rows,∀ p∈C,p.2∈cursor.1.used) (hs : cnfCommonStoreReserved cursor.1.used cursor.2) :
    cnfCommonStoreReserved (cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows).1.used
      (cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows).2 := by
  induction rows generalizing cursor with
  | nil => exact hs
  | cons C rest ih =>
    apply ih (cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C)
    · intro row hr p hp
      exact current_cnf_literal_execution_used_mono limit hl eqCandidate nfCandidate cursor C p.2
        (hi row (List.mem_cons_of_mem C hr) p hp)
    · exact current_cnf_literal_execution_store_reserved limit hl eqCandidate nfCandidate cursor C
        (hi C List.mem_cons_self) hs

theorem current_cnf_family_optional_store_reserved
    (limit : Option Nat) (hl : ∀ bound,limit=some bound → 3≤bound)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String)))
    (hi : ∀ C∈rows,∀ p∈C,p.2∈cursor.1.used) (hs : cnfCommonStoreReserved cursor.1.used cursor.2) :
    cnfCommonStoreReserved (cnfFamilyOptionalExecute limit hl cursor rows).1.used
      (cnfFamilyOptionalExecute limit hl cursor rows).2 :=
  current_cnf_family_store_reserved _ _ _ _ cursor rows hi hs

end CryptoQUBO
