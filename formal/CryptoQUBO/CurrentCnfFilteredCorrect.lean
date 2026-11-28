module
public import CryptoQUBO.CurrentCnfFilteredEnergySound
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_filtered_full30_joint_zero_set {N : Nat} (names : Fin N ↪o String)
    (variableKeys : List Nat) (used : List String) (vm : Nat → Option String)
    (hkeys : ∀ key,vm key≠none ↔ key∈variableKeys)
    (hv : ∀ key name,vm key=some name → name∈used)
    (old : String → Option PesTaggedMetadata) (ho : cnfPreludeTaggedReserved used old)
    (originalRows : List (List Int)) (hd : originalRows.Nodup)
    (hl : ∀ row∈originalRows,row.Nodup) (hn : ∀ row∈originalRows,∀ lit∈row,lit≠0)
    (hlen : ∀ row∈originalRows,row.length≤3)
    (initial : PesNamedSparseState String) (hs : cnfCommonStoreReserved used initial)
    (hinputs : ∀ row∈originalRows,∀ lit∈row,∃ name,vm lit.natAbs=some name)
    (hcover : ∀ name∈(cnfFilteredFull30Caller variableKeys used vm (fun _ => none) originalRows initial).2.1,
      ∃ i,names i=name)
    (original : String → Bool) (hc : cnfPreludeTaggedConsistent old original) :
    (∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      cnfPreludeTaggedConsistent (cnfShortTaggedMetadata old
        (cnfFilteredFull30Caller variableKeys used vm (fun _ => none) originalRows initial).2.2.2.1) x ∧
      pesNamedFiniteEnergy names
        (cnfFilteredFull30Caller variableKeys used vm (fun _ => none) originalRows initial).2.2.2.2 x=
          pesNamedFiniteEnergy names initial original) ↔
      ∀ row∈originalRows,cnfSignedTruth row (fun v => original ((vm v).getD ""))=true := by
  constructor
  · rintro ⟨x,hx,_,hz⟩
    have hframe := current_cnf_common_reserved_energy_frame names used initial hs x original hx
    have htruth := (current_cnf_filtered_full30_energy_sound names variableKeys used vm hkeys hv
      (fun _ => none) originalRows hd hl hn hlen initial hinputs hcover x).2 (hz.trans hframe.symm)
    intro row hm
    rw [←current_cnf_signed_truth_frame (fun v => (vm v).getD "") row used x original _ hx]
    · exact htruth row hm
    · intro lit hlit
      obtain ⟨name,he⟩ := hinputs row hm lit hlit
      simpa only [he,Option.getD_some] using hv lit.natAbs name he
  · exact current_cnf_filtered_full30_joint_witness names variableKeys used vm hkeys hv old ho
      originalRows hd hl hn initial hs hinputs hcover original hc

theorem current_cnf_filtered_full30_global_nonnegative {N : Nat} (names : Fin N ↪o String)
    (variableKeys : List Nat) (used : List String) (vm : Nat → Option String)
    (hkeys : ∀ key,vm key≠none ↔ key∈variableKeys)
    (hv : ∀ key name,vm key=some name → name∈used)
    (binary : String → Option ((String × String) × Nat))
    (originalRows : List (List Int)) (hd : originalRows.Nodup)
    (hl : ∀ row∈originalRows,row.Nodup) (hn : ∀ row∈originalRows,∀ lit∈row,lit≠0)
    (hlen : ∀ row∈originalRows,row.length≤3)
    (initial : PesNamedSparseState String) (hinit : ∀ x : String → Bool,0≤pesNamedFiniteEnergy names initial x)
    (hinputs : ∀ row∈originalRows,∀ lit∈row,∃ name,vm lit.natAbs=some name)
    (hcover : ∀ name∈(cnfFilteredFull30Caller variableKeys used vm binary originalRows initial).2.1,
      ∃ i,names i=name) :
    ∀ x : String → Bool,0≤pesNamedFiniteEnergy names
      (cnfFilteredFull30Caller variableKeys used vm binary originalRows initial).2.2.2.2 x := by
  intro x
  have h := (current_cnf_filtered_full30_energy_sound names variableKeys used vm hkeys hv binary
    originalRows hd hl hn hlen initial hinputs hcover x).1
  have hi := hinit x
  omega

end CryptoQUBO
