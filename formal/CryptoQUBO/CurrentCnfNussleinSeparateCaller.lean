module
public import CryptoQUBO.CurrentCnfNussleinSeedTransport
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNussleinSeparateCaller (variableKeys : List Nat) (used : List String) (vm : Nat → Option String)
    (metadata : String → Option (List String × Nat × Nat)) (store : PesNamedSparseState String)
    (rows : List (List Int)) (normalizeGroup : List (List Int) → List (List Int)) (keys : List (String × String)) :
    CnfNussleinGroupState :=
  let delta := cnfNussleinFilteredCaller variableKeys used vm (fun _ => none) rows normalizeGroup cnfNussleinEmptyStore
  (delta.1,delta.2.1,delta.2.2.1,cnfMetadataMerge metadata delta.2.2.2.1,cnfSparseDictionaryMerge store delta.2.2.2.2 keys)

theorem current_cnf_nusslein_separate_caller_exact (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option (List String × Nat × Nat))
    (store : PesNamedSparseState String) (hc : cnfSparseCanonical store.entries)
    (rows : List (List Int)) (normalizeGroup : List (List Int) → List (List Int))
    (keys : List (String × String)) (hn : keys.Nodup)
    (hk : ∀ key∈keys,pesNamedSparseKey key.1 key.2=key)
    (hd : ∀ key,key∉keys →
      ((cnfNussleinFilteredCaller variableKeys used vm (fun _ => none) rows normalizeGroup cnfNussleinEmptyStore).2.2.2.2.entries key).getD 0=0) :
    cnfNussleinSeparateCaller variableKeys used vm metadata store rows normalizeGroup keys=
      cnfNussleinFilteredCaller variableKeys used vm metadata rows normalizeGroup store := by
  rw [current_cnf_nusslein_caller_separate variableKeys used vm metadata store hc rows normalizeGroup]
  unfold cnfNussleinSeparateCaller cnfNussleinSeed
  dsimp only
  rw [current_cnf_sparse_dictionary_merge store _ keys hc hn hk hd]

theorem current_cnf_nusslein_separate_metadata_classify (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option (List String × Nat × Nat))
    (store : PesNamedSparseState String) (rows : List (List Int))
    (normalizeGroup : List (List Int) → List (List Int)) (keys : List (String × String))
    (name : String) (value : List String × Nat × Nat) :
    (cnfNussleinSeparateCaller variableKeys used vm metadata store rows normalizeGroup keys).2.2.2.1 name=some value ↔
      (cnfNussleinFilteredCaller variableKeys used vm (fun _ => none) rows normalizeGroup cnfNussleinEmptyStore).2.2.2.1 name=some value ∨
      ((cnfNussleinFilteredCaller variableKeys used vm (fun _ => none) rows normalizeGroup cnfNussleinEmptyStore).2.2.2.1 name=none ∧
        metadata name=some value) := by
  exact current_cnf_metadata_merge_classify _ _ name value

theorem current_cnf_nusslein_long_recursive_canonical (base fuel n : Nat)
    (flags : Assignment n) (keys : Fin n → Nat) (initial : CnfNussleinLongState)
    (hc : cnfSparseCanonical initial.2.2.2.2.entries) :
    cnfSparseCanonical (cnfNussleinLongRecursiveState base fuel n flags keys initial).1.2.2.2.2.entries := by
  induction fuel generalizing n initial with
  | zero => exact hc
  | succ fuel ih =>
    by_cases h : n≤3
    · simpa only [cnfNussleinLongRecursiveState,h,↓reduceIte] using hc
    · simp only [cnfNussleinLongRecursiveState,h,↓reduceIte]
      apply ih
      exact current_cnf_sparse_events_canonical initial.2.2.2.2 hc _

theorem current_cnf_nusslein_long_family_canonical (base : Nat) (rows : List (List (Bool × Nat)))
    (initial : CnfNussleinLongState) (hc : cnfSparseCanonical initial.2.2.2.2.entries) :
    cnfSparseCanonical (cnfNussleinLongFamily base rows initial).1.2.2.2.2.entries := by
  induction rows generalizing initial with
  | nil => exact hc
  | cons row rest ih =>
    apply ih
    exact current_cnf_nusslein_long_recursive_canonical base row.length row.length _ _ initial hc

theorem current_cnf_nusslein_long_phase_canonical (base : Nat) (rows : List (List (Bool × Nat)))
    (initial : CnfNussleinLongState) (hc : cnfSparseCanonical initial.2.2.2.2.entries) :
    cnfSparseCanonical (cnfNussleinLongPhase base rows initial).1.2.2.2.2.entries :=
  current_cnf_nusslein_long_family_canonical base (cnfNussleinLongPopRows rows) initial hc

end CryptoQUBO
