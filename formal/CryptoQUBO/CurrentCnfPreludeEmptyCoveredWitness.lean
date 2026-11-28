module
public import CryptoQUBO.CurrentCnfPreludeCoveredEnergy
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_prelude_empty_covered_witness (used : List String) (limit : Option Nat)
    (maps : List (Bool × List String × String)) (operations : List PesLiteralCallerOperation)
    (he : cnfPreludeSourceFamilyOperations limit (cnfPreludeEmptyState used) (cnfPreludeSourceRows maps)=some operations)
    (hi : ∀ row∈cnfPreludeSourceRows maps,∀ p∈row,p.2∈used)
    (original : String → Bool)
    (ho : ∀ row∈cnfPreludeSourceRows maps,pesCallerSignedCount row original%2=1) :
    let state := cnfPreludeEmptyState used
    let final := pesLiteralCallerRun state operations
    ∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      cnfPreludeTaggedConsistent final.dictionary.values x ∧
      ∀ (N : Nat) (names : Fin N ↪o String),
        (∀ name∈final.used,∃ i,names i=name) →
        pesNamedFiniteEnergy names (pesLiteralNamedSparseRun state operations cnfNussleinEmptyStore) x=0 := by
  dsimp only
  have h := current_cnf_prelude_empty_ready used
  have ha : ∀ row∈cnfPreludeSourceRows maps,∀ p∈row,p.2∈
      pesTaggedAvailableNames (cnfPreludeEmptyState used).dictionary.values
        (cnfPreludeEmptyState used).dictionary.keys used := by
    simpa [cnfPreludeEmptyState,pesTaggedAvailableNames] using hi
  have hd := current_cnf_prelude_source_execution_ready limit _ maps operations he used h ha
  obtain ⟨_,x,hx,hc,_⟩ := current_cnf_prelude_source_derived_joint limit _ maps operations he used h
    current_cnf_prelude_dictionary_empty ha cnfNussleinEmptyStore original used
    (fun _ hn => hn) hi (by simp [cnfNussleinEmptyStore]) ho
  have hcT : PesTaggedConsistent (pesLiteralCallerRun (cnfPreludeEmptyState used) operations).dictionary.values
      (pesLiteralCallerRun (cnfPreludeEmptyState used) operations).dictionary.keys (fun name => some (x name)) := by
    intro name hn value hv hr
    exact (hc name value hv).symm
  have hrows : ∀ row∈cnfPreludeSourceRows maps,pesCallerSignedCount row x%2=1 := by
    intro row hr
    rw [current_pes_split_signed_frame row x original (fun p hp => hx p.2 (hi row hr p hp))]
    exact ho row hr
  have hnf := (current_cnf_prelude_family_consistent_relations _ _ _
    (current_cnf_prelude_source_family_actual_trace limit _ _ operations he)
    used h hd.1 (fun name => some (x name)) hcT).mpr hrows
  refine ⟨x,hx,hc,?_⟩
  intro N names hv
  have hE := current_cnf_prelude_covered_energy_zero names _ used operations h hd.1 hd.2.1 hv
    (fun name => some (x name)) hcT hnf cnfNussleinEmptyStore
  simpa only [Option.getD_some,current_cnf_nusslein_empty_store_energy] using hE

theorem current_cnf_prelude_empty_covered_nonnegative (used : List String) (limit : Option Nat)
    (maps : List (Bool × List String × String)) (operations : List PesLiteralCallerOperation)
    (he : cnfPreludeSourceFamilyOperations limit (cnfPreludeEmptyState used) (cnfPreludeSourceRows maps)=some operations)
    (hi : ∀ row∈cnfPreludeSourceRows maps,∀ p∈row,p.2∈used)
    {N : Nat} (names : Fin N ↪o String)
    (hv : ∀ name∈(pesLiteralCallerRun (cnfPreludeEmptyState used) operations).used,∃ i,names i=name)
    (x : String → Bool) :
    0≤pesNamedFiniteEnergy names (pesLiteralNamedSparseRun (cnfPreludeEmptyState used) operations cnfNussleinEmptyStore) x := by
  have h := current_cnf_prelude_empty_ready used
  have ha : ∀ row∈cnfPreludeSourceRows maps,∀ p∈row,p.2∈
      pesTaggedAvailableNames (cnfPreludeEmptyState used).dictionary.values
        (cnfPreludeEmptyState used).dictionary.keys used := by
    simpa [cnfPreludeEmptyState,pesTaggedAvailableNames] using hi
  have hd := current_cnf_prelude_source_execution_ready limit _ maps operations he used h ha
  simpa only [current_cnf_nusslein_empty_store_energy] using
    current_cnf_prelude_covered_energy_lower names _ used operations h hd.1 hd.2.1 hv cnfNussleinEmptyStore x

end CryptoQUBO
