module
public import CryptoQUBO.CurrentCnfCommonDynamicRead
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_common_encoded_third_occurs (rows : List (List Int)) (key : Nat × Nat)
    (codes : List (Fin 8 × Nat)) (he : cnfCommonEncodeRows key rows=some codes) :
    ∀ code∈codes,∃ row∈rows,code.2∈row.map Int.natAbs := by
  have ho := current_cnf_common_encode_rows_ordered rows key codes he
  clear he
  induction ho with
  | nil => simp
  | @cons row code rest codes hc _ ih =>
    intro c hm
    rcases List.mem_cons.mp hm with rfl|hm
    · exact ⟨row,by simp,(current_cnf_common_encode_row_spec row key _ hc).1⟩
    · obtain ⟨r,hr,hl⟩ := ih c hm
      exact ⟨r,List.mem_cons_of_mem row hr,hl⟩

theorem current_cnf_common_finder_read_bounds (base : Nat) (originalRows : List (List Int))
    (excluded : List Int → Bool) (hd : originalRows.Nodup) (hl : ∀ row∈originalRows,row.Nodup)
    (hn : ∀ row∈originalRows,∀ lit∈row,lit≠0)
    (hb : ∀ row∈originalRows,∀ lit∈row,lit.natAbs≤base) :
    let groups := cnfCommonFilteredFind originalRows excluded
    ∀ j : Fin groups.length,(groups.get j).1.1≤base ∧ (groups.get j).1.2≤base ∧
      ∀ code∈cnfCommonIndexedCodes groups j,code.2≤base := by
  intro groups j
  have hs := current_cnf_common_filtered_find_group_shape originalRows excluded hd hl
    (groups.get j) (List.get_mem _ j)
  obtain ⟨row,hr⟩ := List.exists_mem_of_ne_nil (groups.get j).2 hs.1
  have hk := current_cnf_common_row_key_endpoints row (groups.get j).1 (hs.2.2 row hr).2.2.2.2
  have hbound : ∀ r∈(groups.get j).2,∀ key∈r.map Int.natAbs,key≤base := by
    intro r hm key hkey
    obtain ⟨lit,hlit,rfl⟩ := List.mem_map.mp hkey
    exact hb r (hs.2.2 r hm).1 lit hlit
  refine ⟨hbound row hr _ hk.2.1,hbound row hr _ hk.2.2,?_⟩
  intro code hc
  obtain ⟨r,hm,hr⟩ := current_cnf_common_encoded_third_occurs (groups.get j).2 (groups.get j).1
    (cnfCommonIndexedCodes groups j) (current_cnf_common_indexed_codes_spec originalRows excluded hd hl hn j).1
    code hc
  exact hbound r hm code.2 hr

def cnfCallerSourceBase (rows : List (List Int)) (variableKeys : List Nat) : Nat :=
  max (cnfShortMaximum (rows.flatMap (fun row => row.map Int.natAbs))) (cnfShortMaximum variableKeys)

theorem current_cnf_caller_source_base_literal (rows : List (List Int)) (variableKeys : List Nat)
    (row : List Int) (hr : row∈rows) (lit : Int) (hl : lit∈row) :
    lit.natAbs≤cnfCallerSourceBase rows variableKeys := by
  apply le_trans (current_cnf_short_maximum_member _ lit.natAbs _) (Nat.le_max_left _ _)
  exact List.mem_flatMap.mpr ⟨row,hr,List.mem_map.mpr ⟨lit,hl,rfl⟩⟩

theorem current_cnf_caller_source_base_variable (rows : List (List Int)) (variableKeys : List Nat)
    (vm : Nat → Option String) (hkeys : ∀ key,vm key≠none → key∈variableKeys) :
    ∀ key,vm key≠none → key≤cnfCallerSourceBase rows variableKeys := by
  intro key hk
  exact le_trans (current_cnf_short_maximum_member variableKeys key (hkeys key hk)) (Nat.le_max_right _ _)

def cnfFirstFinderSourceCounter (rows : List (List Int))
    (order : List (Fin (cnfBinaryThreeFinder rows).length)) : Nat :=
  order.foldl (fun _ j => cnfGroupSourceMaskValue (((cnfBinaryThreeFinder rows).get j).map
    (cnfGroupIncidenceRow (cnfFirstFinderIds rows j)))) 0

theorem current_cnf_first_finder_source_counter_empty (rows : List (List Int)) :
    cnfFirstFinderSourceCounter rows []=0 := rfl

theorem current_cnf_first_finder_source_counter_last (rows : List (List Int))
    (order : List (Fin (cnfBinaryThreeFinder rows).length)) (j : Fin (cnfBinaryThreeFinder rows).length) :
    cnfFirstFinderSourceCounter rows (order++[j])=
      cnfGroupSourceMaskValue (((cnfBinaryThreeFinder rows).get j).map
        (cnfGroupIncidenceRow (cnfFirstFinderIds rows j))) := by
  simp only [cnfFirstFinderSourceCounter,List.foldl_append,List.foldl_cons,List.foldl_nil]

theorem current_cnf_first_finder_source_counter_bound (rows : List (List Int))
    (order : List (Fin (cnfBinaryThreeFinder rows).length)) :
    cnfFirstFinderSourceCounter rows order<256 := by
  have h : ∀ seed : Nat,seed<256 → order.foldl
      (fun _ j => cnfGroupSourceMaskValue (((cnfBinaryThreeFinder rows).get j).map
        (cnfGroupIncidenceRow (cnfFirstFinderIds rows j)))) seed<256 := by
    induction order with
    | nil => exact fun _ hs => hs
    | cons j rest ih =>
      intro seed hs
      exact ih _ (current_cnf_group_source_mask_bound _)
  exact h 0 (by decide)

end CryptoQUBO
