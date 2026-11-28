module
public import CryptoQUBO.CurrentCnfCommonGroupSafety
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCommonRemaining {K V : Type} (rows : List V) (keysOf : V → List K)
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop) : Prop :=
  (∀ row∈rows,∀ key∈keysOf row,active key ∧ row∈state.1 key) ∧
  (∀ key,active key → ∀ row∈state.1 key,row∈rows ∧ key∈keysOf row)

theorem current_cnf_common_initial_remaining (rows : List (List Int))
    (excluded : List Int → Bool) :
    cnfCommonRemaining (rows.filter (fun row => !excluded row)) cnfCommonRowKeys
      (cnfCommonClauseMap rows excluded,cnfCommonCounts rows excluded,cnfCommonReverseInit rows excluded)
      (fun key => key∈cnfBucketKeyOrder (cnfCommonEntries rows excluded)) := by
  constructor
  · intro row hr key hk
    obtain ⟨hm,he⟩ := List.mem_filter.mp hr
    have he0 : excluded row=false := by simpa using he
    have hm' := (current_cnf_common_clause_map_member rows excluded key row).mpr ⟨hm,he0,hk⟩
    exact ⟨(current_cnf_bucket_key_order_member _ key).mpr
      ⟨row,(current_cnf_bucket_member _ key row).mp hm'⟩,hm'⟩
  · intro key _ row hr
    obtain ⟨hm,he,hk⟩ := (current_cnf_common_clause_map_member rows excluded key row).mp hr
    exact ⟨List.mem_filter.mpr ⟨hm,by simp [he]⟩,hk⟩

theorem current_cnf_common_selected_group_ready {K V : Type}
    [DecidableEq K] [DecidableEq V]
    (rows : List V) (keysOf : V → List K)
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop)
    (selected : K) (count : Nat) (ha : active selected)
    (hr : cnfCommonRemaining rows keysOf state active) :
    ∀ row∈state.1 selected,∀ key∈keysOf row,key≠selected →
      cnfCommonDeactivate active selected key ∧
      row∈(state.1,state.2.1,cnfReversePickPop state.2.2 count).1 key := by
  intro row hm key hk he
  have hrow := (hr.2 selected ha row hm).1
  have hkey := hr.1 row hrow key hk
  exact ⟨⟨hkey.1,he⟩,hkey.2⟩

theorem current_cnf_common_selected_group_safe {K V : Type}
    [DecidableEq K] [DecidableEq V]
    (rows : List V) (keysOf : V → List K)
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop)
    (countKeys : List Nat) (count : Nat) (selected : K)
    (hi : cnfCommonDeletionInvariant state active)
    (hs : cnfReverseSupport countKeys state.2.2)
    (hp : cnfCommonPick countKeys state.2.2=some (count,selected))
    (hr : cnfCommonRemaining rows keysOf state active)
    (hk : ∀ row∈rows,(keysOf row).Nodup) :
    cnfCommonDeletionInvariant
      (cnfCommonDeleteRows (state.1 selected) keysOf selected
        (state.1,state.2.1,cnfReversePickPop state.2.2 count)
        (cnfCommonDeactivate active selected)).1
      (cnfCommonDeleteRows (state.1 selected) keysOf selected
        (state.1,state.2.1,cnfReversePickPop state.2.2 count)
        (cnfCommonDeactivate active selected)).2 := by
  have ha := (current_cnf_common_pick_active state active countKeys hs hi count selected hp).1
  have hl := (current_cnf_common_pick_max_last countKeys state.2.2 count selected hp).2.2.1
  apply current_cnf_common_delete_rows_invariant
  · exact current_cnf_common_pop_invariant state active count selected hi hl
  · exact hi.2.2.1 selected
  · intro row hm; exact hk row (hr.2 selected ha row hm).1
  · exact current_cnf_common_selected_group_ready rows keysOf state active selected count ha hr

theorem current_cnf_common_selected_group_residual_ready {K V : Type}
    [DecidableEq K] [DecidableEq V]
    (rows : List V) (keysOf : V → List K)
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop)
    (countKeys : List Nat) (count : Nat) (selected : K)
    (hi : cnfCommonDeletionInvariant state active)
    (hs : cnfReverseSupport countKeys state.2.2)
    (hp : cnfCommonPick countKeys state.2.2=some (count,selected))
    (hr : cnfCommonRemaining rows keysOf state active)
    (hk : ∀ row∈rows,(keysOf row).Nodup) :
    ∀ row∈rows, row∉state.1 selected → ∀ key∈keysOf row,
      (cnfCommonDeleteRows (state.1 selected) keysOf selected
        (state.1,state.2.1,cnfReversePickPop state.2.2 count)
        (cnfCommonDeactivate active selected)).2 key ∧
      row∈(cnfCommonDeleteRows (state.1 selected) keysOf selected
        (state.1,state.2.1,cnfReversePickPop state.2.2 count)
        (cnfCommonDeactivate active selected)).1.1 key := by
  have ha := (current_cnf_common_pick_active state active countKeys hs hi count selected hp).1
  have hl := (current_cnf_common_pick_max_last countKeys state.2.2 count selected hp).2.2.1
  have hi' := current_cnf_common_pop_invariant state active count selected hi hl
  have hs' := current_cnf_common_selected_group_ready rows keysOf state active selected count ha hr
  intro row hm hn key hkey
  have hready := hr.1 row hm key hkey
  have hne : key≠selected := by
    intro he; subst key; exact hn hready.2
  apply current_cnf_common_delete_rows_other_row (state.1 selected) keysOf selected key row
    (state.1,state.2.1,cnfReversePickPop state.2.2 count) (cnfCommonDeactivate active selected)
    hi' (hi.2.2.1 selected) _ hs' ⟨hready.1,hne⟩ hready.2 hn
  intro value hv; exact hk value (hr.2 selected ha value hv).1

def cnfCommonResidual {V : Type} [DecidableEq V] (rows group : List V) : List V :=
  rows.filter (fun row => decide (row∉group))

theorem current_cnf_common_residual_member {V : Type} [DecidableEq V]
    (rows group : List V) (row : V) :
    row∈cnfCommonResidual rows group ↔ row∈rows ∧ row∉group := by
  simp [cnfCommonResidual]

theorem current_cnf_common_selected_group_progress {K V : Type}
    [DecidableEq K] [DecidableEq V]
    (rows : List V) (keysOf : V → List K)
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop)
    (countKeys : List Nat) (count : Nat) (selected : K)
    (hi : cnfCommonDeletionInvariant state active)
    (hs : cnfReverseSupport countKeys state.2.2)
    (hp : cnfCommonPick countKeys state.2.2=some (count,selected))
    (hr : cnfCommonRemaining rows keysOf state active) :
    (cnfCommonResidual rows (state.1 selected)).length<rows.length := by
  obtain ⟨ha,_,_,hne,_⟩ := current_cnf_common_pick_active state active countKeys hs hi count selected hp
  obtain ⟨row,hm⟩ : ∃ row,row∈state.1 selected := by
    cases h : state.1 selected with
    | nil => exact False.elim (hne h)
    | cons row tail => exact ⟨row,by simp [h]⟩
  apply List.length_filter_lt_length_iff_exists.mpr
  exact ⟨row,(hr.2 selected ha row hm).1,by simpa using hm⟩

theorem current_cnf_common_empty_reverse_coverage {K V : Type}
    (rows : List V) (keysOf : V → List K)
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop)
    (countKeys : List Nat) (hi : cnfCommonDeletionInvariant state active)
    (hs : cnfReverseSupport countKeys state.2.2) (he : countKeys=[])
    (hr : cnfCommonRemaining rows keysOf state active)
    (hk : ∀ row∈rows,keysOf row≠[]) : rows=[] := by
  apply List.eq_nil_iff_forall_not_mem.mpr
  intro row hm
  obtain ⟨key,hkey⟩ : ∃ key,key∈keysOf row := by
    cases h : keysOf row with
    | nil => exact False.elim (hk row hm h)
    | cons key tail => exact ⟨key,by simp [h]⟩
  have ha := (hr.1 row hm key hkey).1
  have hmem := (hi.2.1 (state.2.1 key) key).mpr ⟨ha,rfl⟩
  have hnonempty : state.2.2 (state.2.1 key)≠[] := by intro h; simpa [h] using hmem
  have hc := (hs (state.2.1 key)).mpr hnonempty
  simpa [he] using hc

end CryptoQUBO
