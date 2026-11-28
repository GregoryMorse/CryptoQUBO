module
public import CryptoQUBO.CurrentCnfNussleinGroupInventory
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_group_run_append (base : Nat) (first rest : List (List (List Int)))
    (initial : CnfNussleinGroupState) :
    cnfNussleinGroupRun base (first++rest) initial=
      cnfNussleinGroupRun base rest (cnfNussleinGroupRun base first initial) := by
  exact List.foldl_append

theorem current_cnf_nusslein_group_below_allocations (base : Nat) (groups : List (List (List Int)))
    (initial : CnfNussleinGroupState) (key : Nat) (hk : key<base+initial.1+1) :
    (cnfNussleinGroupRun base groups initial).2.2.1 key=initial.2.2.1 key := by
  rw [current_cnf_nusslein_group_varmap_exact]
  apply current_cnf_common_allocation_varmap_below
  simpa only [cnfCommonAllocationKey,Nat.add_zero] using hk

theorem current_cnf_nusslein_group_step_metadata_frame (base : Nat) (initial : CnfNussleinGroupState)
    (rows : List (List Int)) (name : String) (hm : name∈initial.2.1) :
    (cnfNussleinGroupStep base initial rows).2.2.2.1 name=initial.2.2.2.1 name := by
  apply current_cnf_nusslein_metadata_frame
  intro j _ he
  exact current_pes_fresh_aux_disjoint initial.2.1 _ j (he ▸ hm)

theorem current_cnf_nusslein_group_metadata_frame (base : Nat) (groups : List (List (List Int)))
    (initial : CnfNussleinGroupState) (name : String) (hm : name∈initial.2.1) :
    (cnfNussleinGroupRun base groups initial).2.2.2.1 name=initial.2.2.2.1 name := by
  induction groups generalizing initial with
  | nil => rfl
  | cons rows rest ih =>
    change (cnfNussleinGroupRun base rest (cnfNussleinGroupStep base initial rows)).2.2.2.1 name=_
    exact (ih _ (List.mem_append_right _ hm)).trans
      (current_cnf_nusslein_group_step_metadata_frame base initial rows name hm)

theorem current_cnf_nusslein_group_prefix_metadata_persists (base : Nat)
    (first rest : List (List (List Int))) (initial : CnfNussleinGroupState)
    (name : String) (hm : name∈(cnfNussleinGroupRun base first initial).2.1) :
    (cnfNussleinGroupRun base (first++rest) initial).2.2.2.1 name=
      (cnfNussleinGroupRun base first initial).2.2.2.1 name := by
  rw [current_cnf_nusslein_group_run_append]
  exact current_cnf_nusslein_group_metadata_frame base rest _ name hm

theorem current_cnf_nusslein_group_prefix_varmap_persists (base : Nat)
    (first rest : List (List (List Int))) (initial : CnfNussleinGroupState)
    (key : Nat) (hk : key<base+initial.1+(first.map List.length).sum+1) :
    (cnfNussleinGroupRun base (first++rest) initial).2.2.1 key=
      (cnfNussleinGroupRun base first initial).2.2.1 key := by
  rw [current_cnf_nusslein_group_run_append]
  apply current_cnf_nusslein_group_below_allocations
  rw [current_cnf_nusslein_group_run_counter]
  omega

theorem current_cnf_nusslein_group_step_metadata_lookup (base : Nat) (initial : CnfNussleinGroupState)
    (rows : List (List Int)) (j : Fin rows.length) :
    (cnfNussleinGroupStep base initial rows).2.2.2.1
      (pesFreshAuxLabels initial.2.1 (fun k : Fin rows.length => "s" ++ toString (initial.1+k.val)) j)=
        some (cnfNussleinMetadataValue (cnfNussleinRowKind (rows.get j))
          (cnfNussleinPhaseNames base initial.1 initial.2.1 initial.2.2.1 rows (fun k => k.val+1) 0 j)
          (cnfNussleinPhaseNames base initial.1 initial.2.1 initial.2.2.1 rows (fun k => k.val+1) 1 j)
          (cnfNussleinPhaseNames base initial.1 initial.2.1 initial.2.2.1 rows (fun k => k.val+1) 2 j)) := by
  apply current_cnf_nusslein_metadata_lookup
  · exact current_pes_fresh_aux_injective _ _
  · simp

theorem current_cnf_nusslein_group_final_metadata_lookup (base : Nat)
    (first rest : List (List (List Int))) (initial : CnfNussleinGroupState)
    (rows : List (List Int)) (j : Fin rows.length) :
    let state := cnfNussleinGroupRun base first initial
    let label := pesFreshAuxLabels state.2.1 (fun k : Fin rows.length => "s" ++ toString (state.1+k.val)) j
    (cnfNussleinGroupRun base (first++rows::rest) initial).2.2.2.1 label=
      some (cnfNussleinMetadataValue (cnfNussleinRowKind (rows.get j))
        (cnfNussleinPhaseNames base state.1 state.2.1 state.2.2.1 rows (fun k => k.val+1) 0 j)
        (cnfNussleinPhaseNames base state.1 state.2.1 state.2.2.1 rows (fun k => k.val+1) 1 j)
        (cnfNussleinPhaseNames base state.1 state.2.1 state.2.2.1 rows (fun k => k.val+1) 2 j)) := by
  intro state label
  rw [current_cnf_nusslein_group_run_append]
  change (cnfNussleinGroupRun base rest (cnfNussleinGroupStep base state rows)).2.2.2.1 label=_
  rw [current_cnf_nusslein_group_metadata_frame]
  · exact current_cnf_nusslein_group_step_metadata_lookup base state rows j
  · apply List.mem_append_left
    apply List.mem_reverse.mpr
    dsimp only [label]
    rw [←current_cnf_common_allocation_labels_at state.2.1 state.1 rows.length j]
    exact List.get_mem _ _

theorem current_cnf_nusslein_group_inventory_covers_final (base : Nat)
    (groups : List (List (List Int))) (initial : CnfNussleinGroupState)
    (name : String) (hm : name∈(cnfNussleinGroupRun base groups initial).2.1) :
    name∈cnfCommonTraceInventory initial.2.1 initial.1 (groups.map List.length).sum := by
  rw [current_cnf_nusslein_group_used_exact] at hm
  rcases List.mem_append.mp hm with ha|hu
  · simp only [cnfCommonTraceInventory,Finset.mem_insert,Finset.mem_union,List.mem_toFinset]
    exact Or.inr (Or.inr (List.mem_reverse.mp ha))
  · simp [cnfCommonTraceInventory,hu]

theorem current_cnf_nusslein_global_assignment (base : Nat) (groups : List (List (List Int)))
    (initial : CnfNussleinGroupState) (original : String → Bool)
    (bits : Fin (groups.map List.length).sum → Bool) :
    ∃ x : String → Bool,(∀ name∈initial.2.1,x name=original name) ∧
      ∀ j : Fin (groups.map List.length).sum,
        x (((cnfNussleinGroupRun base groups initial).2.2.1 (base+initial.1+1+j.val)).getD "")=bits j := by
  let candidates := fun j : Fin (groups.map List.length).sum => "s" ++ toString (initial.1+j.val)
  refine ⟨pesFreshNamedExtend initial.2.1 candidates original bits,
    current_pes_fresh_named_extend_used initial.2.1 candidates original bits,?_⟩
  intro j
  rw [current_cnf_nusslein_group_aux_key]
  exact current_pes_fresh_named_extend_aux initial.2.1 candidates original bits j

end CryptoQUBO
