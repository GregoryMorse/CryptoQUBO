module
public import CryptoQUBO.CurrentCnfAllocationBlocks
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_group_used_exact (base : Nat) (groups : List (List (List Int)))
    (initial : CnfNussleinGroupState) :
    (cnfNussleinGroupRun base groups initial).2.1=
      (cnfCommonAllocationLabels initial.2.1 initial.1 (groups.map List.length).sum).reverse++initial.2.1 := by
  induction groups generalizing initial with
  | nil => simp [cnfNussleinGroupRun,cnfCommonAllocationLabels]
  | cons rows rest ih =>
    change (cnfNussleinGroupRun base rest (cnfNussleinGroupStep base initial rows)).2.1=_
    rw [ih]
    simp only [List.map_cons,List.sum_cons,current_cnf_allocation_labels_append,List.reverse_append]
    simp only [cnfNussleinGroupStep,cnfNussleinDynamicHelper,List.append_assoc]

theorem current_cnf_nusslein_group_varmap_exact (base : Nat) (groups : List (List (List Int)))
    (initial : CnfNussleinGroupState) :
    (cnfNussleinGroupRun base groups initial).2.2.1=
      cnfCommonAllocationVarMap base initial.1 initial.2.2.1
        (cnfCommonAllocationLabels initial.2.1 initial.1 (groups.map List.length).sum) := by
  induction groups generalizing initial with
  | nil => simp [cnfNussleinGroupRun,cnfCommonAllocationLabels,cnfCommonAllocationVarMap]
  | cons rows rest ih =>
    change (cnfNussleinGroupRun base rest (cnfNussleinGroupStep base initial rows)).2.2.1=_
    rw [ih]
    simp only [List.map_cons,List.sum_cons,current_cnf_allocation_labels_append,
      current_cnf_allocation_varmap_append,current_cnf_common_allocation_labels_length]
    simp only [cnfNussleinGroupStep,cnfNussleinDynamicHelper,current_cnf_nusslein_prefix_map_full]

theorem current_cnf_nusslein_group_aux_key (base : Nat) (groups : List (List (List Int)))
    (initial : CnfNussleinGroupState) (j : Fin (groups.map List.length).sum) :
    (cnfNussleinGroupRun base groups initial).2.2.1 (base+initial.1+1+j.val)=
      some (pesFreshAuxLabels initial.2.1
        (fun k : Fin (groups.map List.length).sum => "s" ++ toString (initial.1+k.val)) j) := by
  rw [current_cnf_nusslein_group_varmap_exact]
  have he : base+initial.1+1+j.val=cnfCommonAllocationKey base initial.1 j.val := by
    unfold cnfCommonAllocationKey;omega
  rw [he]
  exact current_cnf_common_allocation_varmap_fresh_labels _ _ _ _ _ _

theorem current_cnf_nusslein_group_used_nodup (base : Nat) (groups : List (List (List Int)))
    (initial : CnfNussleinGroupState) (hd : initial.2.1.Nodup) :
    (cnfNussleinGroupRun base groups initial).2.1.Nodup := by
  rw [current_cnf_nusslein_group_used_exact]
  apply List.Nodup.append
  · exact List.nodup_reverse.mpr (current_cnf_allocation_labels_nodup _ _ _)
  · exact hd
  · intro name ha hb
    exact current_cnf_allocation_labels_disjoint _ _ _ name (List.mem_reverse.mp ha) hb

theorem current_cnf_nusslein_group_global_label_mem (base : Nat) (groups : List (List (List Int)))
    (initial : CnfNussleinGroupState) (j : Fin (groups.map List.length).sum) :
    pesFreshAuxLabels initial.2.1
      (fun k : Fin (groups.map List.length).sum => "s" ++ toString (initial.1+k.val)) j ∈
        (cnfNussleinGroupRun base groups initial).2.1 := by
  rw [current_cnf_nusslein_group_used_exact]
  apply List.mem_append_left
  apply List.mem_reverse.mpr
  rw [←current_cnf_common_allocation_labels_at initial.2.1 initial.1 _ j]
  exact List.get_mem _ _

theorem current_cnf_nusslein_group_reserved_map (base : Nat) (groups : List (List (List Int)))
    (initial : CnfNussleinGroupState)
    (hv : ∀ key name,initial.2.2.1 key=some name → name∈initial.2.1) :
    ∀ key name,(cnfNussleinGroupRun base groups initial).2.2.1 key=some name →
      name∈(cnfNussleinGroupRun base groups initial).2.1 := by
  rw [current_cnf_nusslein_group_varmap_exact,current_cnf_nusslein_group_used_exact]
  generalize cnfCommonAllocationLabels initial.2.1 initial.1 (groups.map List.length).sum=labels
  have h : ∀ (labels : List String) (start : Nat) (vm : Nat → Option String) (used : List String),
      (∀ key name,vm key=some name → name∈used) →
      ∀ key name,cnfCommonAllocationVarMap base start vm labels key=some name → name∈labels.reverse++used := by
    intro labels
    induction labels with
    | nil => intro start vm used hv key name hn;exact hv key name hn
    | cons label rest ih =>
      intro start vm used hv key name hn
      have hm := ih (start+1) (Function.update vm (cnfCommonAllocationKey base start 0) (some label))
        (label::used) (by
          intro k n he
          by_cases hk : k=cnfCommonAllocationKey base start 0
          · subst k;simp only [Function.update_self,Option.some.injEq] at he;simpa only [←he] using List.mem_cons_self
          · rw [Function.update_of_ne hk] at he;exact List.mem_cons_of_mem _ (hv k n he)) key name hn
      simpa only [List.reverse_cons,List.append_assoc,List.singleton_append] using hm
  exact h labels initial.1 initial.2.2.1 initial.2.1 hv

end CryptoQUBO
