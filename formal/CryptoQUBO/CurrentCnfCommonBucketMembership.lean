module
public import CryptoQUBO.CurrentCnfCommonRemaining
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_common_step_buckets_nodup {K V : Type} [DecidableEq K] [DecidableEq V]
    (state : (K → List V) × (K → Nat) × (Nat → List K))
    (key excluded : K) (row : V) (hd : ∀ q,(state.1 q).Nodup) :
    ∀ q,((cnfCommonDeleteStep state key row excluded).1 q).Nodup := by
  by_cases he : key=excluded
  · simpa [cnfCommonDeleteStep,he] using hd
  · simpa [cnfCommonDeleteStep,he] using current_cnf_delete_bucket_nodup state.1 key row hd

theorem current_cnf_common_keys_buckets_nodup {K V : Type} [DecidableEq K] [DecidableEq V]
    (keys : List K) (row : V) (excluded : K)
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop)
    (hd : ∀ q,(state.1 q).Nodup) :
    ∀ q,((cnfCommonDeleteKeys keys row excluded state active).1.1 q).Nodup := by
  induction keys generalizing state active with
  | nil => exact hd
  | cons key keys ih =>
    exact ih _ _ (current_cnf_common_step_buckets_nodup state key excluded row hd)

theorem current_cnf_common_keys_active_subset {K V : Type} [DecidableEq K] [DecidableEq V]
    (keys : List K) (row : V) (excluded : K)
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop) :
    ∀ q,(cnfCommonDeleteKeys keys row excluded state active).2 q → active q := by
  induction keys generalizing state active with
  | nil => exact fun _ h => h
  | cons key keys ih =>
    intro q hq
    have h := ih _ _ q hq
    by_cases he : key=excluded
    · simpa [cnfCommonDeleteActiveStep,he] using h
    · exact (show cnfDeleteActive active state.2.1 key q from by
        simpa [cnfCommonDeleteActiveStep,he] using h).1

theorem current_cnf_common_keys_bucket_member {K V : Type} [DecidableEq K] [DecidableEq V]
    (keys : List K) (row value : V) (excluded q : K)
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop)
    (hd : ∀ k,(state.1 k).Nodup) :
    value∈(cnfCommonDeleteKeys keys row excluded state active).1.1 q ↔
      value∈state.1 q ∧ (q=excluded ∨ q∉keys ∨ value≠row) := by
  induction keys generalizing state active with
  | nil => simp [cnfCommonDeleteKeys]
  | cons key keys ih =>
    rw [show cnfCommonDeleteKeys (key::keys) row excluded state active=
      cnfCommonDeleteKeys keys row excluded (cnfCommonDeleteStep state key row excluded)
        (cnfCommonDeleteActiveStep state active key excluded) from rfl]
    rw [ih _ _ (current_cnf_common_step_buckets_nodup state key excluded row hd)]
    by_cases he : key=excluded
    · by_cases hq : q=excluded <;> simp_all [cnfCommonDeleteStep]
    · simp only [cnfCommonDeleteStep,ite_eq_right he]
      rw [current_cnf_delete_bucket_member state.1 key q row value (hd key)]
      simp only [List.mem_cons,not_or]
      aesop

theorem current_cnf_common_rows_buckets_nodup {K V : Type} [DecidableEq K] [DecidableEq V]
    (rows : List V) (keysOf : V → List K) (excluded : K)
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop)
    (hd : ∀ q,(state.1 q).Nodup) :
    ∀ q,((cnfCommonDeleteRows rows keysOf excluded state active).1.1 q).Nodup := by
  induction rows generalizing state active with
  | nil => exact hd
  | cons row rows ih =>
    exact ih _ _ (current_cnf_common_keys_buckets_nodup (keysOf row) row excluded state active hd)

theorem current_cnf_common_rows_active_subset {K V : Type} [DecidableEq K] [DecidableEq V]
    (rows : List V) (keysOf : V → List K) (excluded : K)
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop) :
    ∀ q,(cnfCommonDeleteRows rows keysOf excluded state active).2 q → active q := by
  induction rows generalizing state active with
  | nil => exact fun _ h => h
  | cons row rows ih =>
    intro q hq
    exact current_cnf_common_keys_active_subset (keysOf row) row excluded state active q (ih _ _ q hq)

theorem current_cnf_common_rows_bucket_member {K V : Type} [DecidableEq K] [DecidableEq V]
    (rows : List V) (keysOf : V → List K) (value : V) (excluded q : K)
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop)
    (hd : ∀ k,(state.1 k).Nodup) :
    value∈(cnfCommonDeleteRows rows keysOf excluded state active).1.1 q ↔
      value∈state.1 q ∧ (q=excluded ∨ value∉rows ∨ q∉keysOf value) := by
  induction rows generalizing state active with
  | nil => simp [cnfCommonDeleteRows]
  | cons row rows ih =>
    rw [show cnfCommonDeleteRows (row::rows) keysOf excluded state active=
      cnfCommonDeleteRows rows keysOf excluded
        (cnfCommonDeleteKeys (keysOf row) row excluded state active).1
        (cnfCommonDeleteKeys (keysOf row) row excluded state active).2 from rfl]
    rw [ih _ _ (current_cnf_common_keys_buckets_nodup (keysOf row) row excluded state active hd),
      current_cnf_common_keys_bucket_member (keysOf row) row value excluded q state active hd]
    by_cases hv : value=row
    · subst value; simp only [List.mem_cons,not_or]; aesop
    · simp only [List.mem_cons,not_or]; aesop

end CryptoQUBO
