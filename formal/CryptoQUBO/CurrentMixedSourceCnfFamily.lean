module
public import CryptoQUBO.CurrentCnfFamilyIncomingWitness
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfFamilySourceNfCandidate (n : Nat) (counter : Int) (i : Fin (cnfSourceAuxWidth n)) : String :=
  "a"++toString (counter+(i.val : Int))

def mixedSourceCnfFamilyRun (limit : Nat) (hl : 3≤limit) (used : List String)
    (operations : List MixedPreludeOperation) (rows : List (List (Bool × String))) :
    PesTaggedCallerState × PesNamedSparseState String :=
  cnfFamilyExecute limit hl cnfPreludeSourceEqualityCandidate cnfFamilySourceNfCandidate
    (mixedPreludeCallerRun (cnfPreludeEmptyState used) operations,
      mixedPreludeSparseRun (cnfPreludeEmptyState used) operations cnfNussleinEmptyStore) rows

theorem current_mixed_source_cnf_family_joint_witness {N : Nat} (names : Fin N ↪o String)
    (limit : Nat) (hl : 3≤limit) (used : List String) (maps : List MixedSourceMap)
    (operations : List MixedPreludeOperation)
    (he : mixedSourceOperations (some limit) (cnfPreludeEmptyState used) maps=some operations)
    (hinputs : ∀ map∈maps,∀ name∈mixedSourceWires map,name∈used)
    (hproviders : ∀ map∈maps,MixedSourceProvider map)
    (rows : List (List (Bool × String))) (hn : ∀ C∈rows,2≤C.length)
    (hrows : ∀ C∈rows,∀ p∈C,p.2∈used)
    (hcover : ∀ name∈(mixedSourceCnfFamilyRun limit hl used operations rows).1.used,∃ i,names i=name)
    (original : String → Bool) (ho : ∀ map∈maps,MixedSourceSatisfied original map)
    (hclauses : ∀ C∈rows,CnfSourceClause C original) :
    ∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      cnfPreludeTaggedConsistent (mixedSourceCnfFamilyRun limit hl used operations rows).1.dictionary.values x ∧
      pesNamedFiniteEnergy names (mixedSourceCnfFamilyRun limit hl used operations rows).2 x=0 := by
  let state := cnfPreludeEmptyState used
  let cursor := (mixedPreludeCallerRun state operations,mixedPreludeSparseRun state operations cnfNussleinEmptyStore)
  have h := current_cnf_prelude_empty_ready used
  have hd := current_mixed_source_ready (some limit) state used maps operations he h hinputs hproviders
  have hpCover : ∀ name∈cursor.1.used,∃ i,names i=name := by
    intro name hm
    exact hcover name (current_cnf_family_used_mono limit hl cnfPreludeSourceEqualityCandidate cnfFamilySourceNfCandidate cursor rows name hm)
  obtain ⟨middle,hfix,hmeta,hE⟩ := current_mixed_source_joint_witness names (some limit) state used maps operations he h
    current_cnf_prelude_dictionary_empty hinputs hproviders hpCover cnfNussleinEmptyStore
    (by simp [cnfNussleinEmptyStore]) original (by intro name value heV; cases heV) ho
  have hready := current_mixed_prelude_run_ready state used operations h hd.1
  have hvalid := current_mixed_prelude_run_valid state operations current_cnf_prelude_dictionary_empty
  have ha : ∀ C∈rows,∀ p∈C,p.2∈pesTaggedAvailableNames cursor.1.dictionary.values cursor.1.dictionary.keys used := by
    intro C hC p hp
    exact current_pes_tagged_available_names_mono _ _ used p.2 (hrows C hC p hp)
  have hs := current_mixed_prelude_run_support state used operations cnfNussleinEmptyStore h hd.1
    (by simp [cnfNussleinEmptyStore])
  have hoRows : ∀ C∈rows,CnfSourceClause C middle := by
    intro C hC
    unfold CnfSourceClause
    rw [current_pes_split_signed_frame C middle original (fun p hp => hfix p.2 (hrows C hC p hp))]
    exact hclauses C hC
  obtain ⟨x,hx,hm,henergy⟩ := current_cnf_family_incoming_joint_witness limit hl cnfPreludeSourceEqualityCandidate
    cnfFamilySourceNfCandidate cursor rows hn used hready hvalid ha hs middle hmeta hoRows
  refine ⟨x,?_,hm,?_⟩
  · intro name hm
    exact (hx name (current_mixed_prelude_run_used_mono state operations name hm)).trans (hfix name hm)
  · have hprefix : pesNamedFiniteEnergy names cursor.2 middle=0 := by
      simpa [cursor,cnfNussleinEmptyStore,pesNamedFiniteEnergy] using hE
    exact (henergy N names hcover).trans hprefix

theorem current_mixed_source_cnf_family_zero_set {N : Nat} (names : Fin N ↪o String)
    (limit : Nat) (hl : 3≤limit) (used : List String) (maps : List MixedSourceMap)
    (operations : List MixedPreludeOperation)
    (he : mixedSourceOperations (some limit) (cnfPreludeEmptyState used) maps=some operations)
    (hinputs : ∀ map∈maps,∀ name∈mixedSourceWires map,name∈used)
    (hproviders : ∀ map∈maps,MixedSourceProvider map)
    (rows : List (List (Bool × String))) (hn : ∀ C∈rows,2≤C.length)
    (hrows : ∀ C∈rows,∀ p∈C,p.2∈used)
    (hcover : ∀ name∈(mixedSourceCnfFamilyRun limit hl used operations rows).1.used,∃ i,names i=name)
    (original : String → Bool) :
    ((∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      pesNamedFiniteEnergy names (mixedSourceCnfFamilyRun limit hl used operations rows).2 x=0) ↔
      (∀ map∈maps,MixedSourceSatisfied original map) ∧ (∀ C∈rows,CnfSourceClause C original)) ∧
    (∀ x : String → Bool,0≤pesNamedFiniteEnergy names (mixedSourceCnfFamilyRun limit hl used operations rows).2 x) ∧
    (((∀ map∈maps,MixedSourceSatisfied original map) ∧ (∀ C∈rows,CnfSourceClause C original)) →
      ∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
        cnfPreludeTaggedConsistent (mixedSourceCnfFamilyRun limit hl used operations rows).1.dictionary.values x ∧
        pesNamedFiniteEnergy names (mixedSourceCnfFamilyRun limit hl used operations rows).2 x=0) := by
  let state := cnfPreludeEmptyState used
  let cursor := (mixedPreludeCallerRun state operations,mixedPreludeSparseRun state operations cnfNussleinEmptyStore)
  have hpCover : ∀ name∈cursor.1.used,∃ i,names i=name := by
    intro name hm
    exact hcover name (current_cnf_family_used_mono limit hl cnfPreludeSourceEqualityCandidate cnfFamilySourceNfCandidate cursor rows name hm)
  have hi : ∀ C∈rows,∀ p∈C,p.2∈cursor.1.used := by
    intro C hC p hp
    exact current_mixed_prelude_run_used_mono state operations p.2 (hrows C hC p hp)
  have hpre : ∀ x : String → Bool,0≤pesNamedFiniteEnergy names cursor.2 x := by
    intro x
    have hh := current_mixed_source_lower names (some limit) state used maps operations he
      (current_cnf_prelude_empty_ready used) hinputs hproviders hpCover cnfNussleinEmptyStore x
    simpa [cursor,cnfNussleinEmptyStore,pesNamedFiniteEnergy] using hh
  have hbound := current_cnf_family_incoming_lower names limit hl cnfPreludeSourceEqualityCandidate cnfFamilySourceNfCandidate
    cursor rows hn hi hcover
  have hforward := fun (ho : (∀ map∈maps,MixedSourceSatisfied original map) ∧ (∀ C∈rows,CnfSourceClause C original)) => current_mixed_source_cnf_family_joint_witness names limit hl used maps operations he hinputs hproviders
    rows hn hrows hcover original ho.1 ho.2
  refine ⟨⟨?_,?_⟩,?_,hforward⟩
  · rintro ⟨x,hx,hz⟩
    have hp0 : pesNamedFiniteEnergy names cursor.2 x=0 := by
      have hh := hbound x
      have hp := hpre x
      change pesNamedFiniteEnergy names cursor.2 x≤pesNamedFiniteEnergy names (mixedSourceCnfFamilyRun limit hl used operations rows).2 x at hh
      omega
    have hzpre : pesNamedFiniteEnergy names (mixedPreludeSparseRun state operations cnfNussleinEmptyStore) x=
        pesNamedFiniteEnergy names cnfNussleinEmptyStore x := by
      simpa [cursor,cnfNussleinEmptyStore,pesNamedFiniteEnergy] using hp0
    have hm := current_mixed_source_zero_sound names (some limit) state used maps operations he
      (current_cnf_prelude_empty_ready used) hinputs hproviders hpCover cnfNussleinEmptyStore x hzpre
    have hc := current_cnf_family_incoming_zero_sound names limit hl cnfPreludeSourceEqualityCandidate cnfFamilySourceNfCandidate
      cursor rows hn hi hcover x (hz.trans hp0.symm)
    refine ⟨?_,?_⟩
    · intro map hmap
      exact (current_mixed_source_satisfied_frame map x original (fun name hh => hx name (hinputs map hmap name hh))).mp (hm map hmap)
    · intro C hC
      unfold CnfSourceClause at hc ⊢
      rw [←current_pes_split_signed_frame C x original (fun p hp => hx p.2 (hrows C hC p hp))]
      exact hc C hC
  · intro ho
    obtain ⟨x,hx,_,hz⟩ := hforward ho
    exact ⟨x,hx,hz⟩
  · intro x
    exact le_trans (hpre x) (hbound x)

end CryptoQUBO
