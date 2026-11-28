module
public import CryptoQUBO.CurrentCnfFirstDictionaryReady
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] cnfCommonFull30Row cnfCommonFull30Packet

theorem current_cnf_common_full30_group_dictionary_ready
    (a b aux : String) (rows : List (Fin 8 × String)) (column : Fin 10)
    (initial : PesNamedSparseState String) (h : cnfSparseDictionaryReady initial.entries) :
    cnfSparseDictionaryReady (cnfCommonFull30GroupRun a b aux rows column initial).entries := by
  induction rows generalizing initial with
  | nil => exact h
  | cons row rest ih => exact ih _ (current_cnf_sparse_events_ready initial h _)

theorem current_cnf_common_full30_step_dictionary_ready (base : Nat)
    (initial : CnfCommonCoupledState) (event : CnfCommonCoupledEvent)
    (h : cnfSparseDictionaryReady initial.2.2.2.2.entries) :
    cnfSparseDictionaryReady (cnfCommonFull30Step base initial event).2.2.2.2.entries :=
  current_cnf_common_full30_group_dictionary_ready _ _ _ _ _ _ h

theorem current_cnf_common_full30_dynamic_dictionary_ready (base : Nat)
    (groups : List ((Nat × Nat) × List (List Int))) (order : List (Fin groups.length))
    (initial : CnfCommonCoupledState) (h : cnfSparseDictionaryReady initial.2.2.2.2.entries) :
    cnfSparseDictionaryReady (cnfCommonFull30DynamicRun base groups order initial).2.2.2.2.entries := by
  induction order generalizing initial with
  | nil => exact h
  | cons j rest ih => exact ih _ (current_cnf_common_full30_step_dictionary_ready base initial _ h)

end CryptoQUBO
