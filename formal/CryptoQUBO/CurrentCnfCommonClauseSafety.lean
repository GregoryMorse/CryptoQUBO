module
public import CryptoQUBO.CurrentCnfCommonSelectionPop
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCommonDeleteKeys {K V : Type} [DecidableEq K] [DecidableEq V]
    (keys : List K) (row : V) (excluded : K)
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop) :
    ((K → List V) × (K → Nat) × (Nat → List K)) × (K → Prop) :=
  match keys with
  | [] => (state,active)
  | key::tail => cnfCommonDeleteKeys tail row excluded
      (cnfCommonDeleteStep state key row excluded)
      (cnfCommonDeleteActiveStep state active key excluded)

theorem current_cnf_common_delete_keys_source {K V : Type} [DecidableEq K] [DecidableEq V]
    (keys : List K) (row : V) (excluded : K)
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop) :
    (cnfCommonDeleteKeys keys row excluded state active).1=
      cnfCommonDeleteEntries (keys.map (fun key => (key,row))) excluded state := by
  induction keys generalizing state active with
  | nil => rfl
  | cons key keys ih => exact ih _ _

theorem current_cnf_common_delete_step_other_key {K V : Type}
    [DecidableEq K] [DecidableEq V]
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop)
    (key excluded q : K) (row : V) (hne : q≠key) :
    (cnfCommonDeleteStep state key row excluded).1 q=state.1 q ∧
    (cnfCommonDeleteActiveStep state active key excluded q ↔ active q) := by
  by_cases he : key=excluded <;>
    simp [cnfCommonDeleteStep,cnfCommonDeleteActiveStep,cnfDeleteBucket,cnfDeleteActive,he,hne]

theorem current_cnf_common_delete_keys_invariant {K V : Type}
    [DecidableEq K] [DecidableEq V]
    (keys : List K) (row : V) (excluded : K)
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop)
    (hi : cnfCommonDeletionInvariant state active) (hd : keys.Nodup)
    (hs : ∀ key∈keys,key≠excluded → active key ∧ row∈state.1 key) :
    cnfCommonDeletionInvariant (cnfCommonDeleteKeys keys row excluded state active).1
      (cnfCommonDeleteKeys keys row excluded state active).2 := by
  induction keys generalizing state active with
  | nil => exact hi
  | cons key keys ih =>
    obtain ⟨hn,ht⟩ := List.nodup_cons.mp hd
    have hi' := current_cnf_common_delete_step_invariant state active key excluded row hi
      (hs key (by simp))
    apply ih _ _ hi' ht
    intro q hq he
    have hne : q≠key := by intro h; subst q; exact hn hq
    obtain ⟨ha,hr⟩ := hs q (by simp [hq]) he
    have hf := current_cnf_common_delete_step_other_key state active key excluded q row hne
    exact ⟨hf.2.mpr ha,hf.1 ▸ hr⟩

theorem current_cnf_common_delete_step_other_row {K V : Type}
    [DecidableEq K] [DecidableEq V]
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop)
    (key excluded q : K) (row other : V) (hi : cnfCommonDeletionInvariant state active)
    (hs : key≠excluded → active key ∧ row∈state.1 key)
    (ha : active q) (hr : other∈state.1 q) (hne : other≠row) :
    cnfCommonDeleteActiveStep state active key excluded q ∧
      other∈(cnfCommonDeleteStep state key row excluded).1 q := by
  by_cases he : key=excluded
  · simpa [cnfCommonDeleteActiveStep,cnfCommonDeleteStep,he] using And.intro ha hr
  · by_cases hq : q=key
    · subst q
      have hmem : other∈(state.1 key).erase row :=
        ((hi.2.2.1 key).mem_erase_iff).mpr ⟨hne,hr⟩
      have hp := List.length_pos_of_mem hmem
      have hl := List.length_erase_of_mem (hs he).2
      have hc := hi.1 key
      have hcount : 1<state.2.1 key := by omega
      exact ⟨by simp [cnfCommonDeleteActiveStep,cnfDeleteActive,he,ha,hcount],
        by simpa [cnfCommonDeleteStep,cnfDeleteBucket,he] using hmem⟩
    · have hf := current_cnf_common_delete_step_other_key state active key excluded q row hq
      exact ⟨hf.2.mpr ha,hf.1 ▸ hr⟩

theorem current_cnf_common_delete_keys_other_row {K V : Type}
    [DecidableEq K] [DecidableEq V]
    (keys : List K) (row other : V) (excluded q : K)
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop)
    (hi : cnfCommonDeletionInvariant state active) (hd : keys.Nodup)
    (hs : ∀ key∈keys,key≠excluded → active key ∧ row∈state.1 key)
    (ha : active q) (hr : other∈state.1 q) (hne : other≠row) :
    (cnfCommonDeleteKeys keys row excluded state active).2 q ∧
      other∈(cnfCommonDeleteKeys keys row excluded state active).1.1 q := by
  induction keys generalizing state active with
  | nil => exact ⟨ha,hr⟩
  | cons key keys ih =>
    obtain ⟨hn,ht⟩ := List.nodup_cons.mp hd
    have hk := hs key (by simp)
    have hi' := current_cnf_common_delete_step_invariant state active key excluded row hi hk
    obtain ⟨ha',hr'⟩ := current_cnf_common_delete_step_other_row state active key excluded q
      row other hi hk ha hr hne
    apply ih _ _ hi' ht _ ha' hr'
    intro k hm he
    have hkne : k≠key := by intro h; subst k; exact hn hm
    have hf := current_cnf_common_delete_step_other_key state active key excluded k row hkne
    obtain ⟨hak,hrk⟩ := hs k (by simp [hm]) he
    exact ⟨hf.2.mpr hak,hf.1 ▸ hrk⟩

end CryptoQUBO
