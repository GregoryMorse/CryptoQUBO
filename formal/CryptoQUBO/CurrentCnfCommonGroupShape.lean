module
public import CryptoQUBO.CurrentCnfCommonInitializedCoverage
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_common_loop_fuel_group_shape {K V : Type}
    [DecidableEq K] [DecidableEq V]
    (fuel : Nat) (rows : List V) (keysOf : V → List K)
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop)
    (countKeys : List Nat) (hi : cnfCommonLoopInvariant rows keysOf state active countKeys) :
    ∀ group∈(cnfCommonLoopFuel fuel rows keysOf state active countKeys).1,
      group.2≠[] ∧ group.2.Nodup ∧ ∀ row∈group.2,row∈rows ∧ group.1∈keysOf row := by
  induction fuel generalizing rows state active countKeys with
  | zero => simp [cnfCommonLoopFuel]
  | succ fuel ih =>
    cases hp : cnfCommonPick countKeys state.2.2 with
    | none => simp [cnfCommonLoopFuel,hp]
    | some pair =>
      obtain ⟨count,selected⟩ := pair
      have hsel := current_cnf_common_pick_active state active countKeys hi.2.2.2.1 hi.1 count selected hp
      have hn := current_cnf_common_next_loop_invariant rows keysOf state active countKeys count selected hi hp
      have ht := ih (cnfCommonResidual rows (state.1 selected))
        (cnfCommonNext keysOf state active count selected).1
        (cnfCommonNext keysOf state active count selected).2
        (cnfCommonNextCountKeys keysOf state active countKeys count selected) hn
      simp only [cnfCommonLoopFuel,hp]
      intro group hg
      rcases List.mem_cons.mp hg with he|hg
      · subst group
        exact ⟨hsel.2.2.2.1,hi.1.2.2.1 selected,hi.2.1.2 selected hsel.1⟩
      · obtain ⟨hne,hd,hrows⟩ := ht group hg
        refine ⟨hne,hd,?_⟩
        intro row hr
        obtain ⟨hm,hk⟩ := hrows row hr
        exact ⟨((current_cnf_common_residual_member rows (state.1 selected) row).mp hm).1,hk⟩

theorem current_cnf_common_filtered_find_group_shape (original : List (List Int))
    (excluded : List Int → Bool) (hd : original.Nodup) (hl : ∀ row∈original,row.Nodup) :
    ∀ group∈cnfCommonFilteredFind original excluded,
      group.2≠[] ∧ group.2.Nodup ∧ ∀ row∈group.2,
      row∈original ∧ cnfSignedTautology row=false ∧ row.length=3 ∧ excluded row=false ∧
      group.1∈cnfCommonRowKeys row := by
  have hi := current_cnf_common_filtered_loop_invariant original excluded hd hl
  have hs := current_cnf_common_loop_fuel_group_shape
    (cnfCommonKeptTernaries (cnfRemoveTautologies original) excluded).length _ cnfCommonRowKeys _ _ _ hi
  intro group hg
  obtain ⟨hne,hnd,hrows⟩ := hs group hg
  refine ⟨hne,hnd,?_⟩
  intro row hr
  obtain ⟨hm,hkey⟩ := hrows row hr
  obtain ⟨hm,h3,he⟩ := (current_cnf_common_kept_ternary_member _ excluded row).mp hm
  obtain ⟨hm,ht⟩ := (current_cnf_remove_tautologies_member original row).mp hm
  exact ⟨hm,ht,h3,he,hkey⟩

theorem current_cnf_common_row_key_endpoints (row : List Int) (key : Nat × Nat)
    (hk : key∈cnfCommonRowKeys row) :
    key.1≤key.2 ∧ key.1∈row.map Int.natAbs ∧ key.2∈row.map Int.natAbs := by
  have hl := current_cnf_common_row_key_arity row key hk
  obtain ⟨a,b,c,rfl⟩ := List.length_eq_three.mp hl
  simp only [cnfCommonRowKeys,List.mem_cons,List.not_mem_nil,or_false] at hk
  rcases hk with rfl|rfl|rfl <;>
    simp [cnfCommonKey,min_def,max_def] <;> split <;> simp_all <;> omega

theorem current_cnf_common_filtered_find_shared_pair (original : List (List Int))
    (excluded : List Int → Bool) (hd : original.Nodup) (hl : ∀ row∈original,row.Nodup)
    (group : (Nat × Nat) × List (List Int)) (hg : group∈cnfCommonFilteredFind original excluded) :
    group.1.1≤group.1.2 ∧ ∀ row∈group.2,
      row.length=3 ∧ group.1.1∈row.map Int.natAbs ∧ group.1.2∈row.map Int.natAbs := by
  obtain ⟨hne,_,hrows⟩ := current_cnf_common_filtered_find_group_shape original excluded hd hl group hg
  have hex : ∃ row,row∈group.2 := by
    cases h : group.2 with
    | nil => exact False.elim (hne h)
    | cons row tail => exact ⟨row,by simp [h]⟩
  obtain ⟨witness,hw⟩ := hex
  have hkey := (hrows witness hw).2.2.2.2
  refine ⟨(current_cnf_common_row_key_endpoints witness group.1 hkey).1,?_⟩
  intro row hr
  obtain ⟨_,_,h3,_,hk⟩ := hrows row hr
  exact ⟨h3,(current_cnf_common_row_key_endpoints row group.1 hk).2⟩

theorem current_cnf_common_row_key_strict (row : List Int) (key : Nat × Nat)
    (hd : (row.map Int.natAbs).Nodup) (hk : key∈cnfCommonRowKeys row) : key.1<key.2 := by
  have hl := current_cnf_common_row_key_arity row key hk
  obtain ⟨a,b,c,rfl⟩ := List.length_eq_three.mp hl
  simp only [List.map_cons,List.map_nil,List.nodup_cons,List.mem_cons,List.mem_singleton,
    List.nodup_nil,not_or] at hd
  simp only [cnfCommonRowKeys,List.mem_cons,List.not_mem_nil,or_false] at hk
  rcases hk with rfl|rfl|rfl <;>
    simp [cnfCommonKey,min_def,max_def] <;> split <;> simp_all <;> omega

theorem current_cnf_common_filtered_find_pair_distinct (original : List (List Int))
    (excluded : List Int → Bool) (hd : original.Nodup) (hl : ∀ row∈original,row.Nodup)
    (group : (Nat × Nat) × List (List Int)) (hg : group∈cnfCommonFilteredFind original excluded) :
    group.1.1<group.1.2 := by
  obtain ⟨hne,_,hrows⟩ := current_cnf_common_filtered_find_group_shape original excluded hd hl group hg
  obtain ⟨row,hm⟩ : ∃ row,row∈group.2 := by
    cases h : group.2 with
    | nil => exact False.elim (hne h)
    | cons row tail => exact ⟨row,by simp [h]⟩
  obtain ⟨hr,ht,_,_,hk⟩ := hrows row hm
  exact current_cnf_common_row_key_strict row group.1
    (current_cnf_kept_abs_nodup row ht (hl row hr)) hk

end CryptoQUBO
