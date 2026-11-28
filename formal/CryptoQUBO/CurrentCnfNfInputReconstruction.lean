module
public import CryptoQUBO.CurrentCnfLiteralSparseEnergy
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nf_dictionary_fresh_run_inputs {n : Nat} (state : PesOrderedTaggedDictionary)
    (used : List String) (candidates : Fin (cnfSourceAuxWidth n) → String)
    (flags : Assignment n) (wires : Fin n → String) (original : String → Bool)
    (hw : ∀ i,wires i∈used) (sol : String → Option Bool)
    (hs : ∀ i,sol (wires i)=some (original (wires i))) :
    pesTaggedRun (cnfNfFreshDictionary state used candidates flags wires).values
      (List.ofFn (pesFreshAuxLabels used candidates)) sol=
        some (pesReconstructedWrites (List.ofFn (pesFreshAuxLabels used candidates))
          (cnfNfReconstruction used candidates flags wires original) sol) := by
  rw [current_cnf_nf_dictionary_values]
  unfold pesTaggedFresh
  rw [current_pes_tagged_count_run]
  · apply current_pes_available_run_exact _ _ (List.ofFn wires) _ original sol
    · intro name hn
      obtain ⟨i,rfl⟩ := List.mem_ofFn.mp hn
      exact hs i
    · intro key hk hn
      obtain ⟨j,rfl⟩:=List.mem_ofFn.mp hk
      obtain ⟨i,he⟩ := List.mem_ofFn.mp hn
      exact current_pes_fresh_aux_disjoint used candidates j (he ▸ hw i)
    · intro key hk
      obtain ⟨j,rfl⟩:=List.mem_ofFn.mp hk
      refine ⟨⟨List.ofFn (fun i=>(flags i,wires i)),1,pesCoverSeedSet n (cnfSourceAuxWidth n) j⟩,
        current_pes_fresh_metadata_allocated_lookup _ _ used candidates _ j,rfl,?_,?_⟩
      · intro p hp
        obtain ⟨i,rfl⟩:=List.mem_ofFn.mp hp
        exact List.mem_ofFn.mpr ⟨i,rfl⟩
      · exact current_cnf_nf_reconstruction_count used candidates flags wires original j
  · intro key hk
    obtain ⟨j,rfl⟩:=List.mem_ofFn.mp hk
    exact ⟨⟨List.ofFn (fun i=>(flags i,wires i)),1,pesCoverSeedSet n (cnfSourceAuxWidth n) j⟩,
      current_pes_fresh_metadata_allocated_lookup _ _ used candidates _ j,rfl⟩

theorem current_cnf_nf_dictionary_full_run_inputs {n : Nat} (state : PesOrderedTaggedDictionary)
    (used : List String) (candidates : Fin (cnfSourceAuxWidth n) → String)
    (flags : Assignment n) (wires : Fin n → String) (original : String → Bool)
    (hw : ∀ i,wires i∈used) (hk : ∀ key∈state.keys,key∈used)
    (seed completed : String → Option Bool)
    (hp : pesTaggedRun state.values state.keys seed=some completed)
    (hs : ∀ i,completed (wires i)=some (original (wires i))) :
    let updated:=cnfNfFreshDictionary state used candidates flags wires
    pesTaggedRun updated.values updated.keys seed=
      some (pesReconstructedWrites (List.ofFn (pesFreshAuxLabels used candidates))
        (cnfNfReconstruction used candidates flags wires original) completed) := by
  dsimp only
  rw [current_cnf_nf_dictionary_keys state used candidates flags wires hk,
    current_pes_tagged_run_append,current_cnf_nf_dictionary_old_run state used candidates flags wires hk,hp]
  simp only [Option.bind_some]
  exact current_cnf_nf_dictionary_fresh_run_inputs state used candidates flags wires original hw completed hs

theorem current_cnf_nf_decoded_reconstruction_zero_inputs {n : Nat} (hn : 2≤n)
    (used : List String) (candidates : Fin (cnfSourceAuxWidth n) → String)
    (flags : Assignment n) (wires : Fin n → String) (original : String → Bool)
    (hw : ∀ i,wires i∈used) (sol : String → Option Bool)
    (hs : ∀ i,sol (wires i)=some (original (wires i)))
    (hc : CnfSourceClause (List.ofFn (fun i=>(flags i,wires i))) original) :
    cnfNfNamedPenalty used candidates flags wires
      (fun name=>(pesReconstructedWrites (List.ofFn (pesFreshAuxLabels used candidates))
        (cnfNfReconstruction used candidates flags wires original) sol name).getD false)=0 := by
  unfold cnfNfNamedPenalty
  simp_rw [current_cnf_nf_reconstructed_writes_frame used candidates flags wires original sol _ (hw _),
    hs _,Option.getD_some,current_cnf_nf_reconstructed_writes_aux,Option.getD_some]
  have hp : 1≤population n (fun i=>Bool.xor (original (wires i)) (flags i)) := by
    change 0<pesCallerSignedCount _ original at hc
    rw [current_pes_reconstruction_count_population] at hc
    omega
  exact current_cnf_return_selection_zero n _ hn hp (population_bound n _)

theorem current_cnf_nf_coupled_reconstruction_inputs {n : Nat} (hn : 2≤n)
    (state : PesTaggedCallerState) (candidates : Fin (cnfSourceAuxWidth n) → String)
    (flags : Assignment n) (wires : Fin n → String) (original : String → Bool)
    (hw : ∀ i,wires i∈state.used) (hk : ∀ key∈state.dictionary.keys,key∈state.used)
    (seed completed : String → Option Bool)
    (hp : pesTaggedRun state.dictionary.values state.dictionary.keys seed=some completed)
    (hs : ∀ i,completed (wires i)=some (original (wires i)))
    (hc : CnfSourceClause (List.ofFn (fun i=>(flags i,wires i))) original) :
    ∃ final,pesTaggedRun (cnfNfCallerStep state candidates flags wires).dictionary.values
      (cnfNfCallerStep state candidates flags wires).dictionary.keys seed=some final ∧
      (∀ name∈state.used,final name=completed name) ∧
      cnfNfNamedPenalty state.used candidates flags wires (fun name=>(final name).getD false)=0 := by
  refine ⟨_,current_cnf_nf_dictionary_full_run_inputs state.dictionary state.used candidates flags wires original
    hw hk seed completed hp hs,?_,?_⟩
  · exact current_cnf_nf_reconstructed_writes_frame state.used candidates flags wires original completed
  · exact current_cnf_nf_decoded_reconstruction_zero_inputs hn state.used candidates flags wires original hw completed hs hc

end CryptoQUBO
