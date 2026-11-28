module
public import CryptoQUBO.CurrentCnfFull30TaggedWitness
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] cnfCommonFull30Row cnfCommonFull30Packet

theorem current_cnf_full30_dynamic_numeric_frame (base : Nat)
    (groups : List ((Nat × Nat) × List (List Int))) (order : List (Fin groups.length))
    (initial : CnfCommonCoupledState) (key : Nat) (hk : key≤base) :
    (cnfCommonFull30DynamicRun base groups order initial).2.2.1 key=initial.2.2.1 key := by
  induction order generalizing initial with
  | nil => rfl
  | cons j rest ih =>
    change (cnfCommonFull30DynamicRun base groups rest
      (cnfCommonFull30Step base initial (cnfCommonDictionaryEvent initial.2.2.1 groups j))).2.2.1 key=_
    rw [ih]
    exact Function.update_of_ne (by unfold cnfCommonAllocationKey;omega) _ _

theorem current_cnf_full30_dynamic_used_mono (base : Nat)
    (groups : List ((Nat × Nat) × List (List Int))) (order : List (Fin groups.length))
    (initial : CnfCommonCoupledState) :
    ∀ name∈initial.2.1,name∈(cnfCommonFull30DynamicRun base groups order initial).2.1 := by
  induction order generalizing initial with
  | nil => exact fun _ hn => hn
  | cons j rest ih =>
    intro name hn
    exact ih _ name (List.mem_cons_of_mem _ hn)

theorem current_cnf_full30_dynamic_binary_old_frame (base : Nat)
    (groups : List ((Nat × Nat) × List (List Int))) (order : List (Fin groups.length))
    (initial : CnfCommonCoupledState) (name : String) (hn : name∈initial.2.1) :
    (cnfCommonFull30DynamicRun base groups order initial).2.2.2.1 name=initial.2.2.2.1 name := by
  induction order generalizing initial with
  | nil => rfl
  | cons j rest ih =>
    change (cnfCommonFull30DynamicRun base groups rest
      (cnfCommonFull30Step base initial (cnfCommonDictionaryEvent initial.2.2.1 groups j))).2.2.2.1 name=_
    rw [ih _ (List.mem_cons_of_mem _ hn)]
    exact current_cnf_common_submap_frame _ _ _ _ _ _
      (by intro he;exact current_pes_fresh_unused initial.2.1 ("s" ++ toString initial.1) (he ▸ hn))

end CryptoQUBO
