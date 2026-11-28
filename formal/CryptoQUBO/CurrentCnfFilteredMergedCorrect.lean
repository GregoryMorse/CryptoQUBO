module
public import CryptoQUBO.CurrentCnfFilteredCorrect
public import CryptoQUBO.CurrentCnfShortSparseMerge
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfFilteredFull30MergedCaller (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (rows : List (List Int)) (incoming : PesNamedSparseState String)
    (keys : List (String × String)) : CnfCommonCoupledState :=
  let short := cnfFilteredFull30Caller variableKeys used vm (fun _ => none) rows cnfNussleinEmptyStore
  (short.1,short.2.1,short.2.2.1,short.2.2.2.1,cnfSparseDictionaryMerge incoming short.2.2.2.2 keys)

theorem current_cnf_filtered_merged_energy {N : Nat} (names : Fin N → String)
    (variableKeys : List Nat) (used : List String) (vm : Nat → Option String)
    (rows : List (List Int)) (incoming : PesNamedSparseState String) (keys : List (String × String))
    (hc : cnfSparseCanonical incoming.entries) (hn : keys.Nodup)
    (hk : ∀ key∈keys,pesNamedSparseKey key.1 key.2=key)
    (hd : ∀ key,key∉keys →
      ((cnfFilteredFull30Caller variableKeys used vm (fun _ => none) rows cnfNussleinEmptyStore).2.2.2.2.entries key).getD 0=0)
    (x : String → Bool) :
    pesNamedFiniteEnergy names (cnfFilteredFull30MergedCaller variableKeys used vm rows incoming keys).2.2.2.2 x=
      pesNamedFiniteEnergy names incoming x+
      pesNamedFiniteEnergy names
        (cnfFilteredFull30Caller variableKeys used vm (fun _ => none) rows cnfNussleinEmptyStore).2.2.2.2 x :=
  current_cnf_sparse_dictionary_merge_energy names incoming _ keys hc hn hk hd x

theorem current_cnf_filtered_merged_correct {N : Nat} (names : Fin N ↪o String)
    (variableKeys : List Nat) (used : List String) (vm : Nat → Option String)
    (hkeys : ∀ key,vm key≠none ↔ key∈variableKeys)
    (hv : ∀ key name,vm key=some name → name∈used)
    (old : String → Option PesTaggedMetadata) (ho : cnfPreludeTaggedReserved used old)
    (rows : List (List Int)) (hd : rows.Nodup)
    (hl : ∀ row∈rows,row.Nodup) (hn : ∀ row∈rows,∀ lit∈row,lit≠0)
    (hlen : ∀ row∈rows,row.length≤3)
    (incoming : PesNamedSparseState String) (hs : cnfCommonStoreReserved used incoming)
    (hinit : ∀ x : String → Bool,0≤pesNamedFiniteEnergy names incoming x)
    (hinputs : ∀ row∈rows,∀ lit∈row,∃ name,vm lit.natAbs=some name)
    (keys : List (String × String)) (hcanonical : cnfSparseCanonical incoming.entries)
    (hkn : keys.Nodup) (hkk : ∀ key∈keys,pesNamedSparseKey key.1 key.2=key)
    (hkd : ∀ key,key∉keys →
      ((cnfFilteredFull30Caller variableKeys used vm (fun _ => none) rows cnfNussleinEmptyStore).2.2.2.2.entries key).getD 0=0)
    (hcover : ∀ name∈(cnfFilteredFull30MergedCaller variableKeys used vm rows incoming keys).2.1,
      ∃ i,names i=name)
    (original : String → Bool) (hc : cnfPreludeTaggedConsistent old original) :
    (∀ x : String → Bool,0≤pesNamedFiniteEnergy names
      (cnfFilteredFull30MergedCaller variableKeys used vm rows incoming keys).2.2.2.2 x) ∧
    ((∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      cnfPreludeTaggedConsistent (cnfShortTaggedMetadata old
        (cnfFilteredFull30MergedCaller variableKeys used vm rows incoming keys).2.2.2.1) x ∧
      pesNamedFiniteEnergy names
        (cnfFilteredFull30MergedCaller variableKeys used vm rows incoming keys).2.2.2.2 x=0) ↔
      pesNamedFiniteEnergy names incoming original=0 ∧
      ∀ row∈rows,cnfSignedTruth row (fun v => original ((vm v).getD ""))=true) := by
  let short := cnfFilteredFull30Caller variableKeys used vm (fun _ => none) rows cnfNussleinEmptyStore
  have hShort : ∀ x : String → Bool,0≤pesNamedFiniteEnergy names short.2.2.2.2 x :=
    current_cnf_filtered_full30_global_nonnegative names variableKeys used vm hkeys hv (fun _ => none)
      rows hd hl hn hlen cnfNussleinEmptyStore (by intro x;rw [current_cnf_nusslein_empty_store_energy])
      hinputs hcover
  have hEnergy := current_cnf_filtered_merged_energy names variableKeys used vm rows incoming keys
    hcanonical hkn hkk hkd
  have hJoint := current_cnf_filtered_full30_joint_zero_set names variableKeys used vm hkeys hv old ho
    rows hd hl hn hlen cnfNussleinEmptyStore (by intro a b value he;cases he)
    hinputs hcover original hc
  refine ⟨?_,?_⟩
  · intro x
    rw [hEnergy]
    exact add_nonneg (hinit x) (hShort x)
  · constructor
    · rintro ⟨x,hx,hcX,hz⟩
      have hnI := hinit x
      have hnS := hShort x
      rw [hEnergy] at hz
      change pesNamedFiniteEnergy names incoming x+pesNamedFiniteEnergy names short.2.2.2.2 x=0 at hz
      have hzI : pesNamedFiniteEnergy names incoming x=0 := by omega
      have hzS : pesNamedFiniteEnergy names short.2.2.2.2 x=0 := by omega
      have hframe := current_cnf_common_reserved_energy_frame names used incoming hs x original hx
      refine ⟨hframe ▸ hzI,hJoint.mp ⟨x,hx,hcX,?_⟩⟩
      simpa only [current_cnf_nusslein_empty_store_energy] using hzS
    · rintro ⟨hzI,ht⟩
      obtain ⟨x,hx,hcX,hzS⟩ := hJoint.mpr ht
      refine ⟨x,hx,hcX,?_⟩
      rw [hEnergy,current_cnf_common_reserved_energy_frame names used incoming hs x original hx,hzI]
      simpa only [current_cnf_nusslein_empty_store_energy,zero_add] using hzS

end CryptoQUBO
