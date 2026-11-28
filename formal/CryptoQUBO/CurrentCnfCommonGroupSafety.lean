module
public import CryptoQUBO.CurrentCnfCommonClauseSafety
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCommonDeleteRows {K V : Type} [DecidableEq K] [DecidableEq V]
    (rows : List V) (keysOf : V → List K) (excluded : K)
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop) :
    ((K → List V) × (K → Nat) × (Nat → List K)) × (K → Prop) :=
  match rows with
  | [] => (state,active)
  | row::tail =>
    let next := cnfCommonDeleteKeys (keysOf row) row excluded state active
    cnfCommonDeleteRows tail keysOf excluded next.1 next.2

theorem current_cnf_common_delete_rows_source (rows : List (List Int)) (selected : Nat × Nat)
    (state : ((Nat × Nat) → List (List Int)) × ((Nat × Nat) → Nat) × (Nat → List (Nat × Nat)))
    (active : (Nat × Nat) → Prop) :
    (cnfCommonDeleteRows rows cnfCommonRowKeys selected state active).1=
      cnfCommonDeleteGroup rows selected state := by
  induction rows generalizing state active with
  | nil => rfl
  | cons row rows ih =>
    change (cnfCommonDeleteRows rows cnfCommonRowKeys selected
      (cnfCommonDeleteKeys (cnfCommonRowKeys row) row selected state active).1
      (cnfCommonDeleteKeys (cnfCommonRowKeys row) row selected state active).2).1=_
    rw [ih,current_cnf_common_delete_keys_source]
    rfl

theorem current_cnf_common_delete_rows_invariant {K V : Type}
    [DecidableEq K] [DecidableEq V]
    (rows : List V) (keysOf : V → List K) (excluded : K)
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop)
    (hi : cnfCommonDeletionInvariant state active) (hd : rows.Nodup)
    (hk : ∀ row∈rows,(keysOf row).Nodup)
    (hs : ∀ row∈rows,∀ key∈keysOf row,key≠excluded → active key ∧ row∈state.1 key) :
    cnfCommonDeletionInvariant (cnfCommonDeleteRows rows keysOf excluded state active).1
      (cnfCommonDeleteRows rows keysOf excluded state active).2 := by
  induction rows generalizing state active with
  | nil => exact hi
  | cons row rows ih =>
    obtain ⟨hn,ht⟩ := List.nodup_cons.mp hd
    have hkrow := hk row (by simp)
    have hsrow := hs row (by simp)
    have hi' := current_cnf_common_delete_keys_invariant (keysOf row) row excluded state active
      hi hkrow hsrow
    apply ih _ _ hi' ht
    · intro other hm; exact hk other (by simp [hm])
    · intro other hm key hkey he
      obtain ⟨ha,hr⟩ := hs other (by simp [hm]) key hkey he
      have hne : other≠row := by intro h; subst other; exact hn hm
      exact current_cnf_common_delete_keys_other_row (keysOf row) row other excluded key
        state active hi hkrow hsrow ha hr hne

theorem current_cnf_common_delete_rows_other_row {K V : Type}
    [DecidableEq K] [DecidableEq V]
    (rows : List V) (keysOf : V → List K) (excluded q : K) (other : V)
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop)
    (hi : cnfCommonDeletionInvariant state active) (hd : rows.Nodup)
    (hk : ∀ row∈rows,(keysOf row).Nodup)
    (hs : ∀ row∈rows,∀ key∈keysOf row,key≠excluded → active key ∧ row∈state.1 key)
    (ha : active q) (hr : other∈state.1 q) (hn : other∉rows) :
    (cnfCommonDeleteRows rows keysOf excluded state active).2 q ∧
      other∈(cnfCommonDeleteRows rows keysOf excluded state active).1.1 q := by
  induction rows generalizing state active with
  | nil => exact ⟨ha,hr⟩
  | cons row rows ih =>
    obtain ⟨hnot,ht⟩ := List.nodup_cons.mp hd
    have hkrow := hk row (by simp)
    have hsrow := hs row (by simp)
    have hi' := current_cnf_common_delete_keys_invariant (keysOf row) row excluded state active
      hi hkrow hsrow
    have hne : other≠row := by intro h; exact hn (by simp [h])
    obtain ⟨ha',hr'⟩ := current_cnf_common_delete_keys_other_row (keysOf row) row other excluded q
      state active hi hkrow hsrow ha hr hne
    apply ih _ _ hi' ht _ _ ha' hr' (by intro hm; exact hn (by simp [hm]))
    · intro value hm; exact hk value (by simp [hm])
    · intro value hm key hkey he
      obtain ⟨hak,hrk⟩ := hs value (by simp [hm]) key hkey he
      have hner : value≠row := by intro h; subst value; exact hnot hm
      exact current_cnf_common_delete_keys_other_row (keysOf row) row value excluded key
        state active hi hkrow hsrow hak hrk hner

theorem current_cnf_common_delete_group_safe (group : List (List Int)) (selected : Nat × Nat)
    (state : ((Nat × Nat) → List (List Int)) × ((Nat × Nat) → Nat) × (Nat → List (Nat × Nat)))
    (active : (Nat × Nat) → Prop) (hi : cnfCommonDeletionInvariant state active)
    (hd : group.Nodup) (hk : ∀ row∈group,(cnfCommonRowKeys row).Nodup)
    (hs : ∀ row∈group,∀ key∈cnfCommonRowKeys row,key≠selected →
      active key ∧ row∈state.1 key) :
    cnfCommonDeletionInvariant (cnfCommonDeleteGroup group selected state)
      (cnfCommonDeleteRows group cnfCommonRowKeys selected state active).2 := by
  rw [← current_cnf_common_delete_rows_source group selected state active]
  exact current_cnf_common_delete_rows_invariant group cnfCommonRowKeys selected state active hi hd hk hs

end CryptoQUBO
