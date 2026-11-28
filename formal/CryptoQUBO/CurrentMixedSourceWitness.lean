module
public import CryptoQUBO.CurrentMixedSourceBlockWitness
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_mixed_source_joint_witness {N : Nat} (names : Fin N ↪o String)
    (limit : Option Nat) (state : PesTaggedCallerState) (seeds : List String)
    (maps : List MixedSourceMap) (operations : List MixedPreludeOperation)
    (he : mixedSourceOperations limit state maps=some operations)
    (h : PesTaggedReady state.dictionary seeds state.used) (hv : cnfPreludeDictionaryValid state.dictionary)
    (hs : ∀ map∈maps,∀ name∈mixedSourceWires map,name∈seeds)
    (hp : ∀ map∈maps,MixedSourceProvider map)
    (hn : ∀ name∈(mixedPreludeCallerRun state operations).used,∃ i,names i=name)
    (initial : PesNamedSparseState String)
    (hi : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈state.used ∧ v∈state.used)
    (original : String → Bool) (hc : cnfPreludeTaggedConsistent state.dictionary.values original)
    (ho : ∀ map∈maps,MixedSourceSatisfied original map) :
    ∃ x : String → Bool,(∀ name∈state.used,x name=original name) ∧
      cnfPreludeTaggedConsistent (mixedPreludeCallerRun state operations).dictionary.values x ∧
      pesNamedFiniteEnergy names (mixedPreludeSparseRun state operations initial) x=pesNamedFiniteEnergy names initial original := by
  induction maps generalizing state operations initial original with
  | nil =>
    have heq : operations=[] := Option.some.inj he.symm
    subst operations
    exact ⟨original,fun _ _ => rfl,hc,rfl⟩
  | cons map maps ih =>
    obtain ⟨first,hf,ht⟩ := Option.bind_eq_some_iff.mp he
    obtain ⟨rest,hr,heq⟩ := Option.map_eq_some_iff.mp ht
    subst operations
    have hh := current_mixed_source_block_ready limit state seeds map first hf h
      (hs map (List.mem_cons_self)) (hp map (List.mem_cons_self))
    have hnFirst : ∀ name∈(mixedPreludeCallerRun state first).used,∃ i,names i=name := by
      intro name hm
      apply hn name
      rw [current_mixed_prelude_run_append]
      exact current_mixed_prelude_run_used_mono _ rest name hm
    obtain ⟨x,hframe,hconsistent,henergy⟩ := current_mixed_source_block_witness names limit state seeds map first hf h hv
      (hs map (List.mem_cons_self)) (hp map (List.mem_cons_self)) hnFirst initial hi original hc (ho map (List.mem_cons_self))
    have hoRest : ∀ item∈maps,MixedSourceSatisfied x item := by
      intro item hm
      apply (current_mixed_source_satisfied_frame item x original (fun name hn =>
        hframe name (h.seedsReserved name (hs item (List.mem_cons_of_mem _ hm) name hn)))).mpr
      exact ho item (List.mem_cons_of_mem _ hm)
    obtain ⟨y,hy,hcFinal,heFinal⟩ := ih (mixedPreludeCallerRun state first) rest hr
      (current_mixed_prelude_run_ready state seeds first h hh.1)
      (current_mixed_prelude_run_valid state first hv)
      (fun item hm => hs item (List.mem_cons_of_mem _ hm))
      (fun item hm => hp item (List.mem_cons_of_mem _ hm))
      (by simpa only [current_mixed_prelude_run_append] using hn)
      (mixedPreludeSparseRun state first initial)
      (current_mixed_prelude_run_support state seeds first initial h hh.1 hi)
      x hconsistent hoRest
    refine ⟨y,fun name hm => (hy name (current_mixed_prelude_run_used_mono state first name hm)).trans (hframe name hm),?_,?_⟩
    · simpa only [current_mixed_prelude_run_append] using hcFinal
    · rw [current_mixed_prelude_sparse_append]
      exact heFinal.trans henergy

theorem current_mixed_source_lower {N : Nat} (names : Fin N ↪o String)
    (limit : Option Nat) (state : PesTaggedCallerState) (seeds : List String)
    (maps : List MixedSourceMap) (operations : List MixedPreludeOperation)
    (he : mixedSourceOperations limit state maps=some operations)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (hs : ∀ map∈maps,∀ name∈mixedSourceWires map,name∈seeds)
    (hp : ∀ map∈maps,MixedSourceProvider map)
    (hn : ∀ name∈(mixedPreludeCallerRun state operations).used,∃ i,names i=name)
    (initial : PesNamedSparseState String) (x : String → Bool) :
    pesNamedFiniteEnergy names initial x≤pesNamedFiniteEnergy names (mixedPreludeSparseRun state operations initial) x := by
  have hd := current_mixed_source_ready limit state seeds maps operations he h hs hp
  exact current_mixed_prelude_run_lower names state seeds operations h hd.1 hd.2 hn initial x

theorem current_mixed_source_zero_sound {N : Nat} (names : Fin N ↪o String)
    (limit : Option Nat) (state : PesTaggedCallerState) (seeds : List String)
    (maps : List MixedSourceMap) (operations : List MixedPreludeOperation)
    (he : mixedSourceOperations limit state maps=some operations)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (hs : ∀ map∈maps,∀ name∈mixedSourceWires map,name∈seeds)
    (hp : ∀ map∈maps,MixedSourceProvider map)
    (hn : ∀ name∈(mixedPreludeCallerRun state operations).used,∃ i,names i=name)
    (initial : PesNamedSparseState String) (x : String → Bool)
    (hz : pesNamedFiniteEnergy names (mixedPreludeSparseRun state operations initial) x=pesNamedFiniteEnergy names initial x) :
    ∀ map∈maps,MixedSourceSatisfied x map := by
  induction maps generalizing state operations initial with
  | nil => simp
  | cons map maps ih =>
    obtain ⟨first,hf,ht⟩ := Option.bind_eq_some_iff.mp he
    obtain ⟨rest,hr,heq⟩ := Option.map_eq_some_iff.mp ht
    subst operations
    have hh := current_mixed_source_block_ready limit state seeds map first hf h
      (hs map (List.mem_cons_self)) (hp map (List.mem_cons_self))
    have hnFirst : ∀ name∈(mixedPreludeCallerRun state first).used,∃ i,names i=name := by
      intro name hm
      apply hn name
      rw [current_mixed_prelude_run_append]
      exact current_mixed_prelude_run_used_mono _ rest name hm
    have hnRest : ∀ name∈(mixedPreludeCallerRun (mixedPreludeCallerRun state first) rest).used,∃ i,names i=name := by
      simpa only [current_mixed_prelude_run_append] using hn
    have hhead := current_mixed_prelude_run_lower names state seeds first h hh.1 hh.2 hnFirst initial x
    have htail := current_mixed_source_lower names limit (mixedPreludeCallerRun state first) seeds maps rest hr
      (current_mixed_prelude_run_ready state seeds first h hh.1)
      (fun item hm => hs item (List.mem_cons_of_mem _ hm))
      (fun item hm => hp item (List.mem_cons_of_mem _ hm)) hnRest (mixedPreludeSparseRun state first initial) x
    rw [current_mixed_prelude_sparse_append] at hz
    have hzero : pesNamedFiniteEnergy names (mixedPreludeSparseRun state first initial) x=pesNamedFiniteEnergy names initial x :=
      le_antisymm (htail.trans_eq hz) hhead
    have hheadSound := current_mixed_source_block_sound names limit state seeds map first hf h
      (hs map (List.mem_cons_self)) (hp map (List.mem_cons_self)) hnFirst initial x hzero
    have htailSound := ih (mixedPreludeCallerRun state first) rest hr
      (current_mixed_prelude_run_ready state seeds first h hh.1)
      (fun item hm => hs item (List.mem_cons_of_mem _ hm))
      (fun item hm => hp item (List.mem_cons_of_mem _ hm)) hnRest
      (mixedPreludeSparseRun state first initial) (hz.trans hzero.symm)
    intro item hm
    rcases List.mem_cons.mp hm with rfl | hm
    · exact hheadSound
    · exact htailSound item hm


theorem current_mixed_source_projected_zero_set {N : Nat} (names : Fin N ↪o String)
    (limit : Option Nat) (state : PesTaggedCallerState) (seeds : List String)
    (maps : List MixedSourceMap) (operations : List MixedPreludeOperation)
    (he : mixedSourceOperations limit state maps=some operations)
    (h : PesTaggedReady state.dictionary seeds state.used) (hv : cnfPreludeDictionaryValid state.dictionary)
    (hs : ∀ map∈maps,∀ name∈mixedSourceWires map,name∈seeds)
    (hp : ∀ map∈maps,MixedSourceProvider map)
    (hn : ∀ name∈(mixedPreludeCallerRun state operations).used,∃ i,names i=name)
    (initial : PesNamedSparseState String)
    (hi : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈state.used ∧ v∈state.used)
    (original : String → Bool) (hc : cnfPreludeTaggedConsistent state.dictionary.values original) :
    (∃ x : String → Bool,(∀ name∈state.used,x name=original name) ∧
      pesNamedFiniteEnergy names (mixedPreludeSparseRun state operations initial) x=pesNamedFiniteEnergy names initial original) ↔
      ∀ map∈maps,MixedSourceSatisfied original map := by
  constructor
  · rintro ⟨x,hframe,henergy⟩
    have hf := current_pes_named_initial_energy_frame names initial state.used x original hi hframe
    have hz := current_mixed_source_zero_sound names limit state seeds maps operations he h hs hp hn initial x (henergy.trans hf.symm)
    intro map hm
    exact (current_mixed_source_satisfied_frame map x original (fun name hn =>
      hframe name (h.seedsReserved name (hs map hm name hn)))).mp (hz map hm)
  · intro ho
    obtain ⟨x,hframe,_,henergy⟩ := current_mixed_source_joint_witness names limit state seeds maps operations he h hv hs hp hn initial hi original hc ho
    exact ⟨x,hframe,henergy⟩

end CryptoQUBO
