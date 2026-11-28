module
public import CryptoQUBO.CurrentMixedSourceReady
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_mixed_source_block_witness {N : Nat} (names : Fin N ↪o String)
    (limit : Option Nat) (state : PesTaggedCallerState) (seeds : List String)
    (map : MixedSourceMap) (operations : List MixedPreludeOperation)
    (he : mixedSourceBlockOperations limit state map=some operations)
    (h : PesTaggedReady state.dictionary seeds state.used) (hv : cnfPreludeDictionaryValid state.dictionary)
    (hs : ∀ name∈mixedSourceWires map,name∈seeds) (hp : MixedSourceProvider map)
    (hn : ∀ name∈(mixedPreludeCallerRun state operations).used,∃ i,names i=name)
    (initial : PesNamedSparseState String)
    (hi : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈state.used ∧ v∈state.used)
    (original : String → Bool) (hc : cnfPreludeTaggedConsistent state.dictionary.values original)
    (ho : MixedSourceSatisfied original map) :
    ∃ x : String → Bool,(∀ name∈state.used,x name=original name) ∧
      cnfPreludeTaggedConsistent (mixedPreludeCallerRun state operations).dictionary.values x ∧
      pesNamedFiniteEnergy names (mixedPreludeSparseRun state operations initial) x=pesNamedFiniteEnergy names initial original := by
  rcases map with map | ⟨n,m,inputs,codes,q,relation⟩
  · obtain ⟨ops,hsource,heq⟩ := Option.map_eq_some_iff.mp he
    subst operations
    have havail : ∀ row∈cnfPreludeSourceRows [map],∀ p∈row,p.2∈
        pesTaggedAvailableNames state.dictionary.values state.dictionary.keys seeds := by
      intro row hr p hm
      have hr' : row=cnfPreludeSourceRow map.1 map.2.1 map.2.2 := by simpa [cnfPreludeSourceRows] using hr
      subst row
      exact current_pes_tagged_available_names_mono _ _ seeds _ (hs p.2 (List.mem_map.mpr ⟨p,hm,rfl⟩))
    have hreserved : ∀ row∈cnfPreludeSourceRows [map],∀ p∈row,p.2∈state.used := by
      intro row hr p hm
      have hr' : row=cnfPreludeSourceRow map.1 map.2.1 map.2.2 := by simpa [cnfPreludeSourceRows] using hr
      subst row
      exact h.seedsReserved _ (hs p.2 (List.mem_map.mpr ⟨p,hm,rfl⟩))
    have hodd : ∀ row∈cnfPreludeSourceRows [map],pesCallerSignedCount row original%2=1 := by
      intro row hr
      have hr' : row=cnfPreludeSourceRow map.1 map.2.1 map.2.2 := by simpa [cnfPreludeSourceRows] using hr
      subst row
      exact ho
    obtain ⟨x,hframe,hconsistent,henergy⟩ := current_cnf_prelude_incoming_covered_witness state seeds limit [map] ops hsource
      h hv havail hreserved original hc hodd
    refine ⟨x,hframe,?_,?_⟩
    · simpa only [current_mixed_prelude_literal_run] using hconsistent
    · rw [current_mixed_prelude_literal_sparse_run]
      exact henergy N names (by simpa only [current_mixed_prelude_literal_run] using hn) initial hi
  · have heq : operations=[.inr ⟨n,m,inputs,codes,mixedSourceFunctionCandidates state,q⟩] := Option.some.inj he.symm
    subst operations
    have hir : ∀ i,inputs i∈state.used := fun i => h.seedsReserved _ (hs _ (List.mem_ofFn.mpr ⟨i,rfl⟩))
    exact current_ilp_function_joint_witness names state inputs codes (mixedSourceFunctionCandidates state) q relation initial original hir
      (fun i => hn _ (List.mem_append_left _ (hir i)))
      (fun j => hn _ (List.mem_append_right _ (List.mem_ofFn.mpr ⟨j,rfl⟩))) hi
      (current_cnf_prelude_ready_reserved state seeds h hv) hc hp ho

theorem current_mixed_source_block_sound {N : Nat} (names : Fin N ↪o String)
    (limit : Option Nat) (state : PesTaggedCallerState) (seeds : List String)
    (map : MixedSourceMap) (operations : List MixedPreludeOperation)
    (he : mixedSourceBlockOperations limit state map=some operations)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (hs : ∀ name∈mixedSourceWires map,name∈seeds) (hp : MixedSourceProvider map)
    (hn : ∀ name∈(mixedPreludeCallerRun state operations).used,∃ i,names i=name)
    (initial : PesNamedSparseState String) (x : String → Bool)
    (hz : pesNamedFiniteEnergy names (mixedPreludeSparseRun state operations initial) x=pesNamedFiniteEnergy names initial x) :
    MixedSourceSatisfied x map := by
  rcases map with map | ⟨n,m,inputs,codes,q,relation⟩
  · obtain ⟨ops,hsource,heq⟩ := Option.map_eq_some_iff.mp he
    subst operations
    have havail : ∀ row∈cnfPreludeSourceRows [map],∀ p∈row,p.2∈
        pesTaggedAvailableNames state.dictionary.values state.dictionary.keys seeds := by
      intro row hr p hm
      have hr' : row=cnfPreludeSourceRow map.1 map.2.1 map.2.2 := by simpa [cnfPreludeSourceRows] using hr
      subst row
      exact current_pes_tagged_available_names_mono _ _ seeds _ (hs p.2 (List.mem_map.mpr ⟨p,hm,rfl⟩))
    have hodd := current_cnf_prelude_incoming_covered_sound names state seeds limit [map] ops hsource h havail
      (by simpa only [current_mixed_prelude_literal_run] using hn) initial x
      (by simpa only [current_mixed_prelude_literal_sparse_run] using hz)
    exact hodd _ (by simp [cnfPreludeSourceRows])
  · have heq : operations=[.inr ⟨n,m,inputs,codes,mixedSourceFunctionCandidates state,q⟩] := Option.some.inj he.symm
    subst operations
    have hir : ∀ i,inputs i∈state.used := fun i => h.seedsReserved _ (hs _ (List.mem_ofFn.mpr ⟨i,rfl⟩))
    have hd := current_mixed_source_block_ready limit state seeds (.inr ⟨n,m,inputs,codes,q,relation⟩) _ rfl h hs hp
    have hzero := current_mixed_prelude_run_zero_sound names state seeds _ h hd.1 hd.2 hn initial x hz
    exact hp.2.1 _ _ hzero.1

end CryptoQUBO
