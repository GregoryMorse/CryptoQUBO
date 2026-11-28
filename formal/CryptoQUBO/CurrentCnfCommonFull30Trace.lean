module
public import CryptoQUBO.CurrentCnfCommonFull30Provider
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] cnfCommonFull30Row cnfCommonFull30Packet
set_option maxHeartbeats 40000

def cnfCommonFull30GroupRun (a b aux : String) (rows : List (Fin 8 × String))
    (column : Fin 10) (initial : PesNamedSparseState String) : PesNamedSparseState String :=
  rows.foldl (fun store row => pesNamedEmissionEventRun store
    (cnfCommonAuxEvents (cnfCommonFull30Packet row.1 column) a b row.2 aux)) initial

theorem current_cnf_common_full30_group_run (a b aux : String) (rows : List (Fin 8 × String))
    (column : Fin 10) (initial : PesNamedSparseState String) :
    cnfCommonFull30GroupRun a b aux rows column initial=cnfCommonNamedGroupRun a b aux rows column initial := by
  simp only [cnfCommonFull30GroupRun,cnfCommonNamedGroupRun,current_cnf_common_full30_packet]

def cnfCommonFull30Step (base : Nat) (state : CnfCommonCoupledState)
    (event : CnfCommonCoupledEvent) : CnfCommonCoupledState :=
  let column := (cnfCommonRawChoice (event.1.2.map Prod.fst) cnfCommonFull30Row).getD 0
  let name := pesFreshName state.2.1 ("s" ++ toString state.1)
  (state.1+1,name::state.2.1,
    Function.update state.2.2.1 (cnfCommonAllocationKey base state.1 0) (some name),
    cnfCommonSubmapUpdate state.2.2.2.1 name event.1.1.1 event.1.1.2 column,
    cnfCommonFull30GroupRun event.1.1.1 event.1.1.2 name event.1.2 column state.2.2.2.2)

theorem current_cnf_common_full30_step (base : Nat) (state : CnfCommonCoupledState)
    (event : CnfCommonCoupledEvent) (hc : cnfCommonAuxChoice (event.1.2.map Prod.fst)=some event.2) :
    cnfCommonFull30Step base state event=cnfCommonCoupledStep base state event := by
  simp only [cnfCommonFull30Step,current_cnf_common_full30_choice,hc,Option.getD_some,
    current_cnf_common_full30_group_run]
  rfl

def cnfCommonFull30DynamicRun (base : Nat) (groups : List ((Nat × Nat) × List (List Int)))
    (order : List (Fin groups.length)) (initial : CnfCommonCoupledState) : CnfCommonCoupledState :=
  order.foldl (fun state j => cnfCommonFull30Step base state (cnfCommonDictionaryEvent state.2.2.1 groups j)) initial

theorem current_cnf_common_full30_dictionary_choice (vm : Nat → Option String)
    (groups : List ((Nat × Nat) × List (List Int))) (j : Fin groups.length) :
    cnfCommonAuxChoice ((cnfCommonDictionaryEvent vm groups j).1.2.map Prod.fst)=
      some (cnfCommonDictionaryEvent vm groups j).2 := by
  simpa only [cnfCommonDictionaryEvent,List.map_map,Function.comp_def] using
    current_cnf_common_indexed_column_spec groups j

theorem current_cnf_common_full30_dynamic_run (base : Nat)
    (groups : List ((Nat × Nat) × List (List Int))) (order : List (Fin groups.length))
    (initial : CnfCommonCoupledState) :
    cnfCommonFull30DynamicRun base groups order initial=cnfCommonDynamicRun base groups order initial := by
  have hs : (fun (state : CnfCommonCoupledState) (j : Fin groups.length) =>
      cnfCommonFull30Step base state (cnfCommonDictionaryEvent state.2.2.1 groups j))=
      (fun (state : CnfCommonCoupledState) (j : Fin groups.length) =>
        cnfCommonCoupledStep base state (cnfCommonDictionaryEvent state.2.2.1 groups j)) := by
    funext state j
    exact current_cnf_common_full30_step base state _ (current_cnf_common_full30_dictionary_choice _ groups j)
  exact congrArg (fun step => order.foldl step initial) hs

end CryptoQUBO
