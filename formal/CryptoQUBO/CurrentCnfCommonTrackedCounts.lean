module
public import CryptoQUBO.CurrentCnfCommonCountSupport
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCommonStepCountKeys {K V : Type} [DecidableEq K]
    (countKeys : List Nat) (state : (K → List V) × (K → Nat) × (Nat → List K))
    (key excluded : K) : List Nat :=
  if key=excluded then countKeys else
    cnfReverseMoveCountKeys countKeys state.2.2 (state.2.1 key) key

def cnfCommonKeyCounts {K V : Type} [DecidableEq K] [DecidableEq V]
    (keys : List K) (row : V) (excluded : K)
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop)
    (countKeys : List Nat) : List Nat :=
  match keys with
  | [] => countKeys
  | key::tail => cnfCommonKeyCounts tail row excluded
      (cnfCommonDeleteStep state key row excluded)
      (cnfCommonDeleteActiveStep state active key excluded)
      (cnfCommonStepCountKeys countKeys state key excluded)

def cnfCommonRowCounts {K V : Type} [DecidableEq K] [DecidableEq V]
    (rows : List V) (keysOf : V → List K) (excluded : K)
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop)
    (countKeys : List Nat) : List Nat :=
  match rows with
  | [] => countKeys
  | row::tail => cnfCommonRowCounts tail keysOf excluded
      (cnfCommonDeleteKeys (keysOf row) row excluded state active).1
      (cnfCommonDeleteKeys (keysOf row) row excluded state active).2
      (cnfCommonKeyCounts (keysOf row) row excluded state active countKeys)

theorem current_cnf_common_step_counts_support {K V : Type}
    [DecidableEq K] [DecidableEq V]
    (countKeys : List Nat) (state : (K → List V) × (K → Nat) × (Nat → List K))
    (key excluded : K) (row : V) (hd : countKeys.Nodup)
    (hs : cnfReverseSupport countKeys state.2.2) :
    (cnfCommonStepCountKeys countKeys state key excluded).Nodup ∧
    cnfReverseSupport (cnfCommonStepCountKeys countKeys state key excluded)
      (cnfCommonDeleteStep state key row excluded).2.2 := by
  by_cases he : key=excluded
  · simpa [cnfCommonStepCountKeys,cnfCommonDeleteStep,he] using And.intro hd hs
  · exact ⟨by simpa [cnfCommonStepCountKeys,he] using
      current_cnf_reverse_move_count_keys_nodup countKeys state.2.2 (state.2.1 key) key hd,
      by simpa [cnfCommonStepCountKeys,cnfCommonDeleteStep,he] using
      current_cnf_reverse_move_count_keys_support countKeys state.2.2 (state.2.1 key) key hd hs⟩

theorem current_cnf_common_key_counts_support {K V : Type}
    [DecidableEq K] [DecidableEq V]
    (keys : List K) (row : V) (excluded : K)
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop)
    (countKeys : List Nat) (hd : countKeys.Nodup)
    (hs : cnfReverseSupport countKeys state.2.2) :
    (cnfCommonKeyCounts keys row excluded state active countKeys).Nodup ∧
    cnfReverseSupport (cnfCommonKeyCounts keys row excluded state active countKeys)
      (cnfCommonDeleteKeys keys row excluded state active).1.2.2 := by
  induction keys generalizing state active countKeys with
  | nil => exact ⟨hd,hs⟩
  | cons key keys ih =>
    obtain ⟨hd',hs'⟩ := current_cnf_common_step_counts_support countKeys state key excluded row hd hs
    exact ih _ _ _ hd' hs'

theorem current_cnf_common_row_counts_support {K V : Type}
    [DecidableEq K] [DecidableEq V]
    (rows : List V) (keysOf : V → List K) (excluded : K)
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop)
    (countKeys : List Nat) (hd : countKeys.Nodup)
    (hs : cnfReverseSupport countKeys state.2.2) :
    (cnfCommonRowCounts rows keysOf excluded state active countKeys).Nodup ∧
    cnfReverseSupport (cnfCommonRowCounts rows keysOf excluded state active countKeys)
      (cnfCommonDeleteRows rows keysOf excluded state active).1.2.2 := by
  induction rows generalizing state active countKeys with
  | nil => exact ⟨hd,hs⟩
  | cons row rows ih =>
    obtain ⟨hd',hs'⟩ := current_cnf_common_key_counts_support (keysOf row) row excluded
      state active countKeys hd hs
    exact ih _ _ _ hd' hs'

end CryptoQUBO
