module
public import CryptoQUBO.CurrentCnfCommonTrackedCounts
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCommonLoopInvariant {K V : Type} (rows : List V) (keysOf : V → List K)
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop)
    (countKeys : List Nat) : Prop :=
  cnfCommonDeletionInvariant state active ∧ cnfCommonRemaining rows keysOf state active ∧
  countKeys.Nodup ∧ cnfReverseSupport countKeys state.2.2 ∧
  (∀ row∈rows,(keysOf row).Nodup) ∧ (∀ row∈rows,keysOf row≠[])

def cnfCommonNext {K V : Type} [DecidableEq K] [DecidableEq V]
    (keysOf : V → List K) (state : (K → List V) × (K → Nat) × (Nat → List K))
    (active : K → Prop) (count : Nat) (selected : K) :=
  cnfCommonDeleteRows (state.1 selected) keysOf selected
    (state.1,state.2.1,cnfReversePickPop state.2.2 count) (cnfCommonDeactivate active selected)

def cnfCommonNextCountKeys {K V : Type} [DecidableEq K] [DecidableEq V]
    (keysOf : V → List K) (state : (K → List V) × (K → Nat) × (Nat → List K))
    (active : K → Prop) (countKeys : List Nat) (count : Nat) (selected : K) : List Nat :=
  cnfCommonRowCounts (state.1 selected) keysOf selected
    (state.1,state.2.1,cnfReversePickPop state.2.2 count) (cnfCommonDeactivate active selected)
    (cnfCommonPopCountKeys countKeys state.2.2 count)

theorem current_cnf_common_pop_count_keys_nodup {K : Type} (countKeys : List Nat)
    (reverse : Nat → List K) (count : Nat) (hd : countKeys.Nodup) :
    (cnfCommonPopCountKeys countKeys reverse count).Nodup := by
  unfold cnfCommonPopCountKeys
  split
  · exact hd.erase count
  · exact hd

theorem current_cnf_common_next_loop_invariant {K V : Type}
    [DecidableEq K] [DecidableEq V]
    (rows : List V) (keysOf : V → List K)
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop)
    (countKeys : List Nat) (count : Nat) (selected : K)
    (hi : cnfCommonLoopInvariant rows keysOf state active countKeys)
    (hp : cnfCommonPick countKeys state.2.2=some (count,selected)) :
    cnfCommonLoopInvariant (cnfCommonResidual rows (state.1 selected)) keysOf
      (cnfCommonNext keysOf state active count selected).1
      (cnfCommonNext keysOf state active count selected).2
      (cnfCommonNextCountKeys keysOf state active countKeys count selected) := by
  obtain ⟨hd,hr,hkn,hs,hkeys,hne⟩ := hi
  have hpopd := current_cnf_common_pop_count_keys_nodup countKeys state.2.2 count hkn
  have hpops := current_cnf_common_pop_support countKeys state.2.2 count hkn hs
  have hcounts := current_cnf_common_row_counts_support (state.1 selected) keysOf selected
    (state.1,state.2.1,cnfReversePickPop state.2.2 count) (cnfCommonDeactivate active selected)
    (cnfCommonPopCountKeys countKeys state.2.2 count) hpopd hpops
  exact ⟨current_cnf_common_selected_group_safe rows keysOf state active countKeys count selected hd hs hp hr hkeys,
    current_cnf_common_selected_group_remaining rows keysOf state active countKeys count selected hd hs hp hr hkeys,
    hcounts.1,hcounts.2,current_cnf_common_residual_keys_nodup rows _ keysOf hkeys,
    current_cnf_common_residual_keys_nonempty rows _ keysOf hne⟩

theorem current_cnf_common_loop_pick_none {K V : Type}
    (rows : List V) (keysOf : V → List K)
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop)
    (countKeys : List Nat) (hi : cnfCommonLoopInvariant rows keysOf state active countKeys)
    (hp : cnfCommonPick countKeys state.2.2=none) : rows=[] := by
  obtain ⟨hd,hr,_,hs,_,hk⟩ := hi
  exact current_cnf_common_empty_reverse_coverage rows keysOf state active countKeys hd hs
    ((current_cnf_common_pick_none countKeys state.2.2 hs).mp hp) hr hk

theorem current_cnf_common_loop_empty_pick {K V : Type}
    (rows : List V) (keysOf : V → List K)
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop)
    (countKeys : List Nat) (hi : cnfCommonLoopInvariant rows keysOf state active countKeys)
    (he : rows=[]) : cnfCommonPick countKeys state.2.2=none := by
  apply (current_cnf_common_pick_none countKeys state.2.2 hi.2.2.2.1).mpr
  apply List.eq_nil_iff_forall_not_mem.mpr
  intro count hc
  have hn := (hi.2.2.2.1 count).mp hc
  obtain ⟨key,hkey⟩ : ∃ key,key∈state.2.2 count := by
    cases h : state.2.2 count with
    | nil => exact False.elim (hn h)
    | cons key tail => exact ⟨key,by simp [h]⟩
  have ha := ((hi.1.2.1 count key).mp hkey).1
  have hpos := hi.1.2.2.2.2 key ha
  have hlen := hi.1.1 key
  obtain ⟨row,hm⟩ : ∃ row,row∈state.1 key := by
    cases h : state.1 key with
    | nil => simp [h] at hlen; omega
    | cons row tail => exact ⟨row,by simp [h]⟩
  have hr := (hi.2.1.2 key ha row hm).1
  simpa [he] using hr

end CryptoQUBO
