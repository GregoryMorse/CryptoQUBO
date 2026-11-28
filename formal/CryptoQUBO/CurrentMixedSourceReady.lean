module
public import CryptoQUBO.CurrentMixedSourceDriver
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_mixed_source_block_ready (limit : Option Nat) (state : PesTaggedCallerState)
    (seeds : List String) (map : MixedSourceMap) (operations : List MixedPreludeOperation)
    (he : mixedSourceBlockOperations limit state map=some operations)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (hs : ∀ name∈mixedSourceWires map,name∈seeds) (hp : MixedSourceProvider map) :
    MixedPreludeOperationsAvailable seeds state operations ∧
      ∀ op∈operations,MixedPreludeNonnegative op := by
  rcases map with map | ⟨n,m,inputs,codes,q,relation⟩
  · obtain ⟨ops,hc,ho⟩ := Option.map_eq_some_iff.mp he
    subst operations
    have hi : ∀ row∈cnfPreludeSourceRows [map],∀ p∈row,p.2∈
        pesTaggedAvailableNames state.dictionary.values state.dictionary.keys seeds := by
      intro row hr p hm
      have hr' : row=cnfPreludeSourceRow map.1 map.2.1 map.2.2 := by simpa [cnfPreludeSourceRows] using hr
      subst row
      exact current_pes_tagged_available_names_mono _ _ seeds _
        (hs p.2 (List.mem_map.mpr ⟨p,hm,rfl⟩))
    have hd := current_cnf_prelude_source_execution_ready limit state [map] ops hc seeds h hi
    refine ⟨(current_mixed_prelude_literal_available state seeds ops).mpr hd.1,?_⟩
    intro op hm
    obtain ⟨literal,hl,rfl⟩ := List.mem_map.mp hm
    cases literal with
    | equality C bound candidate => trivial
    | nf call => exact hd.2.1 _ hl
  · have ho : operations=[.inr ⟨n,m,inputs,codes,mixedSourceFunctionCandidates state,q⟩] := Option.some.inj he.symm
    subst operations
    constructor
    · refine ⟨?_,True.intro⟩
      intro i
      exact current_pes_tagged_available_names_mono _ _ seeds _ (hs _ (List.mem_ofFn.mpr ⟨i,rfl⟩))
    · intro op hm
      have ho := List.mem_singleton.mp hm
      subst op
      exact hp.1

theorem current_mixed_source_ready (limit : Option Nat) (state : PesTaggedCallerState)
    (seeds : List String) (maps : List MixedSourceMap) (operations : List MixedPreludeOperation)
    (he : mixedSourceOperations limit state maps=some operations)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (hs : ∀ map∈maps,∀ name∈mixedSourceWires map,name∈seeds)
    (hp : ∀ map∈maps,MixedSourceProvider map) :
    MixedPreludeOperationsAvailable seeds state operations ∧
      ∀ op∈operations,MixedPreludeNonnegative op := by
  induction maps generalizing state operations with
  | nil =>
    have ho : operations=[] := Option.some.inj he.symm
    subst operations
    exact ⟨True.intro,by simp⟩
  | cons map maps ih =>
    obtain ⟨first,hf,ht⟩ := Option.bind_eq_some_iff.mp he
    obtain ⟨rest,hr,ho⟩ := Option.map_eq_some_iff.mp ht
    subst operations
    have hh := current_mixed_source_block_ready limit state seeds map first hf h
      (hs map (List.mem_cons_self)) (hp map (List.mem_cons_self))
    have ht := ih (mixedPreludeCallerRun state first) rest hr
      (current_mixed_prelude_run_ready state seeds first h hh.1)
      (fun item hm => hs item (List.mem_cons_of_mem _ hm))
      (fun item hm => hp item (List.mem_cons_of_mem _ hm))
    refine ⟨(current_mixed_prelude_available_append state seeds first rest).mpr ⟨hh.1,ht.1⟩,?_⟩
    intro op hm
    rcases List.mem_append.mp hm with hm | hm
    · exact hh.2 op hm
    · exact ht.2 op hm

end CryptoQUBO
