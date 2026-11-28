module
public import CryptoQUBO.CurrentCnfCommonBucketMembership
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_common_selected_group_remaining {K V : Type}
    [DecidableEq K] [DecidableEq V]
    (rows : List V) (keysOf : V → List K)
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop)
    (countKeys : List Nat) (count : Nat) (selected : K)
    (hi : cnfCommonDeletionInvariant state active)
    (hs : cnfReverseSupport countKeys state.2.2)
    (hp : cnfCommonPick countKeys state.2.2=some (count,selected))
    (hr : cnfCommonRemaining rows keysOf state active)
    (hk : ∀ row∈rows,(keysOf row).Nodup) :
    cnfCommonRemaining (cnfCommonResidual rows (state.1 selected)) keysOf
      (cnfCommonDeleteRows (state.1 selected) keysOf selected
        (state.1,state.2.1,cnfReversePickPop state.2.2 count)
        (cnfCommonDeactivate active selected)).1
      (cnfCommonDeleteRows (state.1 selected) keysOf selected
        (state.1,state.2.1,cnfReversePickPop state.2.2 count)
        (cnfCommonDeactivate active selected)).2 := by
  constructor
  · intro row hm key hkey
    obtain ⟨hrow,hnot⟩ := (current_cnf_common_residual_member rows (state.1 selected) row).mp hm
    exact current_cnf_common_selected_group_residual_ready rows keysOf state active countKeys count
      selected hi hs hp hr hk row hrow hnot key hkey
  · intro key ha row hm
    have ha0 := current_cnf_common_rows_active_subset (state.1 selected) keysOf selected
      (state.1,state.2.1,cnfReversePickPop state.2.2 count) (cnfCommonDeactivate active selected) key ha
    obtain ⟨hm0,hcond⟩ := (current_cnf_common_rows_bucket_member (state.1 selected) keysOf row
      selected key (state.1,state.2.1,cnfReversePickPop state.2.2 count)
      (cnfCommonDeactivate active selected) (hi.2.2.1)).mp hm
    obtain ⟨hr0,hkey⟩ := hr.2 key ha0.1 row hm0
    have hn : row∉state.1 selected := by
      rcases hcond with he|hn|hn
      · exact False.elim (ha0.2 he)
      · exact hn
      · exact False.elim (hn hkey)
    exact ⟨(current_cnf_common_residual_member rows (state.1 selected) row).mpr ⟨hr0,hn⟩,hkey⟩

theorem current_cnf_common_residual_nodup {V : Type} [DecidableEq V]
    (rows group : List V) (hd : rows.Nodup) : (cnfCommonResidual rows group).Nodup :=
  hd.filter _

theorem current_cnf_common_residual_keys_nodup {K V : Type} [DecidableEq V]
    (rows group : List V) (keysOf : V → List K)
    (hk : ∀ row∈rows,(keysOf row).Nodup) :
    ∀ row∈cnfCommonResidual rows group,(keysOf row).Nodup := by
  intro row hm
  exact hk row ((current_cnf_common_residual_member rows group row).mp hm).1

theorem current_cnf_common_residual_keys_nonempty {K V : Type} [DecidableEq V]
    (rows group : List V) (keysOf : V → List K)
    (hk : ∀ row∈rows,keysOf row≠[]) :
    ∀ row∈cnfCommonResidual rows group,keysOf row≠[] := by
  intro row hm
  exact hk row ((current_cnf_common_residual_member rows group row).mp hm).1

end CryptoQUBO
