module
public import CryptoQUBO.CurrentCnfCommonIndexedEncoding
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_common_filtered_key_reserved {N : Nat} (names : Fin N → String)
    (varmap : Nat → Fin N) (original : List (List Int)) (excluded : List Int → Bool)
    (hd : original.Nodup) (hl : ∀ row∈original,row.Nodup) (used : List String)
    (hr : ∀ row∈original,∀ lit∈row,names (varmap lit.natAbs)∈used)
    (group : (Nat × Nat) × List (List Int)) (hg : group∈cnfCommonFilteredFind original excluded) :
    names (varmap group.1.1)∈used ∧ names (varmap group.1.2)∈used := by
  have shape := current_cnf_common_filtered_find_group_shape original excluded hd hl group hg
  obtain ⟨row,hrow⟩ := List.exists_mem_of_ne_nil group.2 shape.1
  have hp := current_cnf_common_row_key_endpoints row group.1 (shape.2.2 row hrow).2.2.2.2
  constructor
  · obtain ⟨lit,hm,heq⟩ := List.mem_map.mp hp.2.1
    rw [←heq]; exact hr row (shape.2.2 row hrow).1 lit hm
  · obtain ⟨lit,hm,heq⟩ := List.mem_map.mp hp.2.2
    rw [←heq]; exact hr row (shape.2.2 row hrow).1 lit hm

theorem current_cnf_common_indexed_reservations {N : Nat} (names : Fin N → String)
    (varmap : Nat → Fin N) (original : List (List Int)) (excluded : List Int → Bool)
    (hd : original.Nodup) (hl : ∀ row∈original,row.Nodup)
    (hn : ∀ row∈original,∀ lit∈row,lit≠0) (used : List String)
    (hr : ∀ row∈original,∀ lit∈row,names (varmap lit.natAbs)∈used) :
    let groups := cnfCommonFilteredFind original excluded
    (∀ j : Fin groups.length,names (varmap (groups.get j).1.1)∈used) ∧
    (∀ j : Fin groups.length,names (varmap (groups.get j).1.2)∈used) ∧
    (∀ j,∀ row∈cnfCommonIndexedPhysicalRows groups varmap j,names row.2∈used) := by
  intro groups
  have hk := fun j => current_cnf_common_filtered_key_reserved names varmap original excluded hd hl
    used hr (groups.get j) (List.get_mem _ j)
  refine ⟨fun j => (hk j).1,fun j => (hk j).2,?_⟩
  intro j row hm
  obtain ⟨code,hcode,rfl⟩ := List.mem_map.mp hm
  apply current_cnf_common_encode_rows_third_reserved names varmap used _ _ _
    (current_cnf_common_indexed_codes_spec original excluded hd hl hn j).1 _ code hcode
  intro r hmem lit hlit
  have shape := current_cnf_common_filtered_find_group_shape original excluded hd hl
    (groups.get j) (List.get_mem _ j)
  exact hr r (shape.2.2 r hmem).1 lit hlit

theorem current_cnf_common_indexed_ternary_truth {N : Nat} (names : Fin N → String)
    (varmap : Nat → Fin N) (original : List (List Int)) (priorGroups : List (List (List Int)))
    (hd : original.Nodup) (hl : ∀ row∈original,row.Nodup)
    (hn : ∀ row∈original,∀ lit∈row,lit≠0) (x : String → Bool) :
    let groups := cnfCommonFilteredFind original (cnfCommonTaggedExcluded priorGroups)
    cnfCommonFamilyTruth names (cnfCommonIndexedPhysicalRows groups varmap)
      (fun j => varmap (groups.get j).1.1) (fun j => varmap (groups.get j).1.2)
      (List.finRange groups.length) x ↔
      ∀ row∈original,row.length=3 → cnfSignedTruth row (fun v => x (names (varmap v)))=true := by
  intro groups
  exact (current_cnf_common_indexed_physical_truth names varmap groups
    (fun j => (current_cnf_common_indexed_codes_spec original _ hd hl hn j).1) x).trans
    (current_cnf_common_tagged_find_conjunction original priorGroups hd hl _)

end CryptoQUBO
