module
public import CryptoQUBO.CurrentCnfWholeDictionaryCorrectness
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCommonDynamicRun (base : Nat) (groups : List ((Nat × Nat) × List (List Int)))
    (order : List (Fin groups.length)) (initial : CnfCommonCoupledState) : CnfCommonCoupledState :=
  order.foldl (fun state j => cnfCommonCoupledStep base state (cnfCommonDictionaryEvent state.2.2.1 groups j)) initial

theorem current_cnf_common_dictionary_event_frame (base : Nat)
    (groups : List ((Nat × Nat) × List (List Int))) (j : Fin groups.length)
    (vm original : Nat → Option String) (hframe : ∀ key,key≤base → vm key=original key)
    (ha : (groups.get j).1.1≤base) (hb : (groups.get j).1.2≤base)
    (hc : ∀ code∈cnfCommonIndexedCodes groups j,code.2≤base) :
    cnfCommonDictionaryEvent vm groups j=cnfCommonDictionaryEvent original groups j := by
  unfold cnfCommonDictionaryEvent
  rw [hframe _ ha,hframe _ hb]
  congr 2
  apply List.map_congr_left
  intro code hm
  rw [hframe _ (hc code hm)]

theorem current_cnf_common_coupled_step_below (base : Nat) (state : CnfCommonCoupledState)
    (event : CnfCommonCoupledEvent) (key : Nat) (hk : key≤base) :
    (cnfCommonCoupledStep base state event).2.2.1 key=state.2.2.1 key := by
  change Function.update state.2.2.1 (cnfCommonAllocationKey base state.1 0)
    (some (pesFreshName state.2.1 ("s" ++ toString state.1))) key=state.2.2.1 key
  apply Function.update_of_ne
  have h := current_cnf_common_allocation_key_above base state.1 0
  omega

theorem current_cnf_common_dynamic_run_below (base : Nat)
    (groups : List ((Nat × Nat) × List (List Int))) (order : List (Fin groups.length))
    (initial : CnfCommonCoupledState) (key : Nat) (hk : key≤base) :
    (cnfCommonDynamicRun base groups order initial).2.2.1 key=initial.2.2.1 key := by
  induction order generalizing initial with
  | nil => rfl
  | cons j rest ih =>
    change (cnfCommonDynamicRun base groups rest (cnfCommonCoupledStep base initial
      (cnfCommonDictionaryEvent initial.2.2.1 groups j))).2.2.1 key=initial.2.2.1 key
    exact (ih _).trans (current_cnf_common_coupled_step_below base initial _ key hk)

theorem current_cnf_common_dynamic_run_snapshot (base : Nat)
    (groups : List ((Nat × Nat) × List (List Int))) (order : List (Fin groups.length))
    (initial : CnfCommonCoupledState) (vm : Nat → Option String)
    (hframe : ∀ key,key≤base → initial.2.2.1 key=vm key)
    (hkeys : ∀ j∈order,(groups.get j).1.1≤base ∧ (groups.get j).1.2≤base ∧
      ∀ code∈cnfCommonIndexedCodes groups j,code.2≤base) :
    cnfCommonDynamicRun base groups order initial=
      cnfCommonCoupledRun base initial (order.map (cnfCommonDictionaryEvent vm groups)) := by
  induction order generalizing initial with
  | nil => rfl
  | cons j rest ih =>
    have hj := hkeys j (by simp)
    have he := current_cnf_common_dictionary_event_frame base groups j initial.2.2.1 vm hframe hj.1 hj.2.1 hj.2.2
    change cnfCommonDynamicRun base groups rest (cnfCommonCoupledStep base initial
      (cnfCommonDictionaryEvent initial.2.2.1 groups j))=
      cnfCommonCoupledRun base (cnfCommonCoupledStep base initial (cnfCommonDictionaryEvent vm groups j))
        (rest.map (cnfCommonDictionaryEvent vm groups))
    rw [he]
    apply ih
    · intro key hk
      exact (current_cnf_common_coupled_step_below base initial _ key hk).trans (hframe key hk)
    · intro k hk
      exact hkeys k (List.mem_cons_of_mem j hk)

theorem current_cnf_common_dynamic_dictionary_run (base start : Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option ((String × String) × Nat))
    (store : PesNamedSparseState String) (groups : List ((Nat × Nat) × List (List Int)))
    (hkeys : ∀ j : Fin groups.length,(groups.get j).1.1≤base ∧ (groups.get j).1.2≤base ∧
      ∀ code∈cnfCommonIndexedCodes groups j,code.2≤base) :
    cnfCommonDynamicRun base groups (List.finRange groups.length) (start,used,vm,metadata,store)=
      cnfCommonDictionaryRun base start used vm metadata store groups := by
  have h := current_cnf_common_dynamic_run_snapshot base groups (List.finRange groups.length)
    (start,used,vm,metadata,store) vm (fun _ _ => rfl) (fun j _ => hkeys j)
  simpa only [←List.ofFn_eq_map,cnfCommonDictionaryRun] using h

theorem current_cnf_common_dynamic_prefix_snapshot (base : Nat)
    (groups : List ((Nat × Nat) × List (List Int))) (order : List (Fin groups.length))
    (initial : CnfCommonCoupledState) (count : Nat)
    (hkeys : ∀ j∈order,(groups.get j).1.1≤base ∧ (groups.get j).1.2≤base ∧
      ∀ code∈cnfCommonIndexedCodes groups j,code.2≤base) :
    cnfCommonDynamicRun base groups (order.take count) initial=
      cnfCommonCoupledRun base initial ((order.take count).map (cnfCommonDictionaryEvent initial.2.2.1 groups)) := by
  exact current_cnf_common_dynamic_run_snapshot base groups (order.take count) initial initial.2.2.1
    (fun _ _ => rfl) (fun j hj => hkeys j (List.mem_of_mem_take hj))

end CryptoQUBO
