module
public import CryptoQUBO.CurrentCnfShortReturnSound
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_short_source_return_joint_witness {N : Nat} (names : Fin N ↪o String)
    (variableKeys : List Nat) (used : List String) (vm : Nat → Option String)
    (hkeys : ∀ key,vm key≠none ↔ key∈variableKeys)
    (hv : ∀ key name,vm key=some name → name∈used)
    (old : String → Option PesTaggedMetadata) (ho : cnfPreludeTaggedReserved used old)
    (incoming : PesNamedSparseState String) (hs : cnfCommonStoreReserved used incoming)
    (rows : List (List Int)) (hd : rows.Nodup) (hl : ∀ row∈rows,row.Nodup)
    (hn : ∀ row∈rows,∀ lit∈row,lit≠0) (hlen : ∀ row∈rows,row.length≤3)
    (hinputs : ∀ row∈rows,∀ lit∈row,∃ name,vm lit.natAbs=some name)
    (hcover : ∀ name∈cnfShortSourceFinalUsed variableKeys used vm rows,∃ i,names i=name)
    (middle : String → Bool) (hc : cnfPreludeTaggedConsistent old middle)
    (hz : pesNamedFiniteEnergy names incoming middle=0)
    (ht : ∀ row∈rows,cnfSignedTruth row (fun v => middle ((vm v).getD ""))=true) :
    ∃ x : String → Bool,(∀ name∈used,x name=middle name) ∧
      cnfPreludeTaggedConsistent (cnfShortSourceReturn variableKeys used vm old incoming rows).2.2.2 x ∧
      pesNamedFiniteEnergy names
        (cnfSourceReturnedStore (cnfShortSourceReturn variableKeys used vm old incoming rows)) x=0 := by
  by_cases he : rows=[]
  · subst rows
    exact ⟨middle,fun _ _ => rfl,hc,hz⟩
  · have hcover' : ∀ name∈(cnfFilteredFull30Caller variableKeys used vm (fun _ => none) rows cnfNussleinEmptyStore).2.1,
        ∃ i,names i=name := by simpa only [cnfShortSourceFinalUsed,ite_eq_right he] using hcover
    obtain ⟨x,hx,hmeta,hshort⟩ := (current_cnf_filtered_full30_joint_zero_set names variableKeys used vm hkeys hv old ho
      rows hd hl hn hlen cnfNussleinEmptyStore (by intro a b value h;cases h)
      hinputs hcover' middle hc).mpr ht
    refine ⟨x,hx,?_,?_⟩
    · simpa only [cnfShortSourceReturn,ite_eq_right he] using hmeta
    · rw [current_cnf_short_source_return_energy,ite_eq_right he]
      rw [current_cnf_common_reserved_energy_frame names used incoming hs x middle hx,hz]
      rw [current_cnf_nusslein_empty_store_energy] at hshort
      omega

end CryptoQUBO
