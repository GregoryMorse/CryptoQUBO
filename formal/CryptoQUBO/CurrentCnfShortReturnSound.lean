module
public import CryptoQUBO.CurrentCnfShortReturnEnergy
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- The empty source branch requires no coverage of an unexecuted helper.
theorem current_cnf_short_source_return_sound {N : Nat} (names : Fin N ↪o String)
    (variableKeys : List Nat) (used : List String) (vm : Nat → Option String)
    (hkeys : ∀ key,vm key≠none ↔ key∈variableKeys)
    (hv : ∀ key name,vm key=some name → name∈used)
    (old : String → Option PesTaggedMetadata) (incoming : PesNamedSparseState String)
    (rows : List (List Int)) (hd : rows.Nodup) (hl : ∀ row∈rows,row.Nodup)
    (hn : ∀ row∈rows,∀ lit∈row,lit≠0) (hlen : ∀ row∈rows,row.length≤3)
    (hinputs : ∀ row∈rows,∀ lit∈row,∃ name,vm lit.natAbs=some name)
    (hcover : ∀ name∈cnfShortSourceFinalUsed variableKeys used vm rows,∃ i,names i=name)
    (hi : ∀ x : String → Bool,0≤pesNamedFiniteEnergy names incoming x) :
    (∀ x : String → Bool,0≤pesNamedFiniteEnergy names
      (cnfSourceReturnedStore (cnfShortSourceReturn variableKeys used vm old incoming rows)) x) ∧
    (∀ x : String → Bool,pesNamedFiniteEnergy names
      (cnfSourceReturnedStore (cnfShortSourceReturn variableKeys used vm old incoming rows)) x=0 →
      pesNamedFiniteEnergy names incoming x=0 ∧
      ∀ row∈rows,cnfSignedTruth row (fun v => x ((vm v).getD ""))=true) := by
  by_cases he : rows=[]
  · subst rows
    change (∀ x : String → Bool,0≤pesNamedFiniteEnergy names incoming x) ∧
      (∀ x : String → Bool,pesNamedFiniteEnergy names incoming x=0 →
        pesNamedFiniteEnergy names incoming x=0 ∧
        ∀ row∈([] : List (List Int)),cnfSignedTruth row (fun v => x ((vm v).getD ""))=true)
    exact ⟨hi,fun _ hz => ⟨hz,by simp⟩⟩
  · have hc : ∀ name∈(cnfFilteredFull30Caller variableKeys used vm (fun _ => none) rows cnfNussleinEmptyStore).2.1,
        ∃ i,names i=name := by simpa only [cnfShortSourceFinalUsed,ite_eq_right he] using hcover
    have hs := fun x => current_cnf_filtered_full30_energy_sound names variableKeys used vm hkeys hv
      (fun _ => none) rows hd hl hn hlen cnfNussleinEmptyStore hinputs hc x
    have hnon : ∀ x : String → Bool,0≤pesNamedFiniteEnergy names
        (cnfFilteredFull30Caller variableKeys used vm (fun _ => none) rows cnfNussleinEmptyStore).2.2.2.2 x := by
      intro x
      have h := (hs x).1
      rw [current_cnf_nusslein_empty_store_energy] at h
      omega
    refine ⟨current_cnf_short_source_return_nonnegative names variableKeys used vm old incoming rows hi hnon,?_⟩
    intro x hz
    obtain ⟨hiz,hshort⟩ := (current_cnf_short_source_return_zero_iff names variableKeys used vm old incoming rows x (hi x) (hnon x)).mp hz
    refine ⟨hiz,(hs x).2 ?_⟩
    rw [current_cnf_nusslein_empty_store_energy]
    exact hshort.resolve_left he

end CryptoQUBO
