module
public import CryptoQUBO.CurrentCnfNussleinDynamicHelper
public import CryptoQUBO.CurrentCnfCommonReadBounds
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def CnfNussleinGroupState : Type := Nat × List String × (Nat → Option String) ×
  (String → Option (List String × Nat × Nat)) × PesNamedSparseState String

def cnfNussleinGroupStep (base : Nat) (state : CnfNussleinGroupState) (rows : List (List Int)) :
    CnfNussleinGroupState :=
  let result := cnfNussleinDynamicHelper base state.1 state.2.1 state.2.2.1 state.2.2.2.1 rows state.2.2.2.2
  (result.1,(cnfCommonAllocationLabels state.2.1 state.1 rows.length).reverse++state.2.1,
    result.2.1,result.2.2.1,result.2.2.2)

def cnfNussleinGroupRun (base : Nat) (groups : List (List (List Int))) (initial : CnfNussleinGroupState) :
    CnfNussleinGroupState := groups.foldl (cnfNussleinGroupStep base) initial

theorem current_cnf_nusslein_group_step_below (base : Nat) (state : CnfNussleinGroupState)
    (rows : List (List Int)) (key : Nat) (hk : key≤base) :
    (cnfNussleinGroupStep base state rows).2.2.1 key=state.2.2.1 key :=
  current_cnf_nusslein_prefix_map_below base state.1 state.2.1 state.2.2.1 rows.length rows.length key hk

theorem current_cnf_nusslein_group_run_below (base : Nat) (groups : List (List (List Int)))
    (initial : CnfNussleinGroupState) (key : Nat) (hk : key≤base) :
    (cnfNussleinGroupRun base groups initial).2.2.1 key=initial.2.2.1 key := by
  induction groups generalizing initial with
  | nil => rfl
  | cons rows rest ih =>
    change (cnfNussleinGroupRun base rest (cnfNussleinGroupStep base initial rows)).2.2.1 key=_
    exact (ih _).trans (current_cnf_nusslein_group_step_below base initial rows key hk)

theorem current_cnf_nusslein_group_run_counter (base : Nat) (groups : List (List (List Int)))
    (initial : CnfNussleinGroupState) :
    (cnfNussleinGroupRun base groups initial).1=initial.1+(groups.map List.length).sum := by
  induction groups generalizing initial with
  | nil => simp [cnfNussleinGroupRun]
  | cons rows rest ih =>
    change (cnfNussleinGroupRun base rest (cnfNussleinGroupStep base initial rows)).1=_
    rw [ih]
    simp only [cnfNussleinGroupStep,cnfNussleinDynamicHelper,List.map_cons,List.sum_cons]
    omega

theorem current_cnf_nusslein_group_run_used_mono (base : Nat) (groups : List (List (List Int)))
    (initial : CnfNussleinGroupState) :
    ∀ name∈initial.2.1,name∈(cnfNussleinGroupRun base groups initial).2.1 := by
  induction groups generalizing initial with
  | nil => exact fun _ hm => hm
  | cons rows rest ih =>
    intro name hm
    apply ih (cnfNussleinGroupStep base initial rows) name
    exact List.mem_append_right _ hm

def cnfNussleinSnapshotGroupStep (base : Nat) (vm : Nat → Option String)
    (state : CnfNussleinGroupState) (rows : List (List Int)) : CnfNussleinGroupState :=
  let result := cnfNussleinHelperResult base state.1 state.2.1 state.2.2.1 state.2.2.2.1
    (fun j : Fin rows.length => cnfNussleinRowKind (rows.get j))
    (fun j => cnfNussleinRowName vm (rows.get j) 0) (fun j => cnfNussleinRowName vm (rows.get j) 1)
    (fun j => cnfNussleinRowName vm (rows.get j) 2) state.2.2.2.2
  (result.1,(cnfCommonAllocationLabels state.2.1 state.1 rows.length).reverse++state.2.1,
    result.2.1,result.2.2.1,result.2.2.2)

def cnfNussleinSnapshotGroupRun (base : Nat) (vm : Nat → Option String)
    (groups : List (List (List Int))) (initial : CnfNussleinGroupState) : CnfNussleinGroupState :=
  groups.foldl (cnfNussleinSnapshotGroupStep base vm) initial

theorem current_cnf_nusslein_group_step_snapshot (base : Nat) (vm : Nat → Option String)
    (state : CnfNussleinGroupState) (rows : List (List Int)) (hl : ∀ row∈rows,row.length=3)
    (hb : ∀ row∈rows,∀ lit∈row,lit.natAbs≤base)
    (hf : ∀ key,key≤base → state.2.2.1 key=vm key) :
    cnfNussleinGroupStep base state rows=cnfNussleinSnapshotGroupStep base vm state rows := by
  have hn : ∀ i : Fin 3,(fun j : Fin rows.length => cnfNussleinRowName state.2.2.1 (rows.get j) i)=
      fun j => cnfNussleinRowName vm (rows.get j) i := by
    intro i;funext j
    unfold cnfNussleinRowName
    rw [hf]
    exact hb _ (List.get_mem _ j) _ (current_cnf_nusslein_row_literal_member _ (hl _ (List.get_mem _ j)) i)
  simp only [cnfNussleinGroupStep,current_cnf_nusslein_dynamic_helper_snapshot base state.1
    state.2.1 state.2.2.1 state.2.2.2.1 rows hl hb state.2.2.2.2,
    cnfNussleinDictionaryHelper,cnfNussleinSnapshotGroupStep,hn 0,hn 1,hn 2]
  rfl

theorem current_cnf_nusslein_group_run_snapshot (base : Nat) (vm : Nat → Option String)
    (groups : List (List (List Int))) (initial : CnfNussleinGroupState)
    (hl : ∀ group∈groups,∀ row∈group,row.length=3)
    (hb : ∀ group∈groups,∀ row∈group,∀ lit∈row,lit.natAbs≤base)
    (hf : ∀ key,key≤base → initial.2.2.1 key=vm key) :
    cnfNussleinGroupRun base groups initial=cnfNussleinSnapshotGroupRun base vm groups initial := by
  induction groups generalizing initial with
  | nil => rfl
  | cons rows rest ih =>
    have hs := current_cnf_nusslein_group_step_snapshot base vm initial rows
      (hl rows (by simp)) (hb rows (by simp)) hf
    change cnfNussleinGroupRun base rest (cnfNussleinGroupStep base initial rows)=
      cnfNussleinSnapshotGroupRun base vm rest (cnfNussleinSnapshotGroupStep base vm initial rows)
    rw [←hs]
    apply ih _ (fun g hg => hl g (List.mem_cons_of_mem rows hg))
      (fun g hg => hb g (List.mem_cons_of_mem rows hg))
    intro key hk
    exact (current_cnf_nusslein_group_step_below base initial rows key hk).trans (hf key hk)

theorem current_cnf_nusslein_normalized_finder_group_trace (originalRows : List (List Int))
    (variableKeys : List Nat) (hd : originalRows.Nodup) (hl : ∀ row∈originalRows,row.Nodup)
    (normalizeGroup : List (List Int) → List (List Int))
    (hp : ∀ g∈cnfCommonFilteredFind originalRows (fun _ => false),(normalizeGroup g.2).Perm g.2)
    (initial : CnfNussleinGroupState) :
    let base := cnfCallerSourceBase originalRows variableKeys
    let groups := (cnfCommonFilteredFind originalRows (fun _ => false)).map (fun g => normalizeGroup g.2)
    cnfNussleinGroupRun base groups initial=
      cnfNussleinSnapshotGroupRun base initial.2.2.1 groups initial := by
  intro base groups
  apply current_cnf_nusslein_group_run_snapshot
  · intro group hg row hr
    have hh : group∈(cnfCommonFilteredFind originalRows (fun _ => false)).map (fun g => normalizeGroup g.2) := hg
    obtain ⟨g,hgRaw,rfl⟩ := List.mem_map.mp hh
    have hm := (hp g hgRaw).mem_iff.mp hr
    exact ((current_cnf_common_filtered_find_group_shape originalRows (fun _ => false) hd hl g hgRaw).2.2 row hm).2.2.1
  · intro group hg row hr lit hm
    have hh : group∈(cnfCommonFilteredFind originalRows (fun _ => false)).map (fun g => normalizeGroup g.2) := hg
    obtain ⟨g,hgRaw,rfl⟩ := List.mem_map.mp hh
    have hm' := (hp g hgRaw).mem_iff.mp hr
    have hs := ((current_cnf_common_filtered_find_group_shape originalRows (fun _ => false) hd hl g hgRaw).2.2 row hm').1
    exact current_cnf_caller_source_base_literal originalRows variableKeys row hs lit hm
  · exact fun _ _ => rfl

end CryptoQUBO
