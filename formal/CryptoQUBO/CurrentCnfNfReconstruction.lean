module
public import CryptoQUBO.CurrentCnfNfDictionary
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

noncomputable def cnfNfReconstruction {n : Nat} (used : List String)
    (candidates : Fin (cnfSourceAuxWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) : String → Bool :=
  pesFreshNamedExtend used candidates original
    (cnfProducerSelection n (population n (fun i=>Bool.xor (original (wires i)) (flags i))))

theorem current_cnf_nf_reconstruction_frame {n : Nat} (used : List String)
    (candidates : Fin (cnfSourceAuxWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) (name : String) (hn : name∈used) :
    cnfNfReconstruction used candidates flags wires original name=original name :=
  current_pes_fresh_named_extend_used _ _ _ _ _ hn

theorem current_cnf_nf_reconstruction_aux {n : Nat} (used : List String)
    (candidates : Fin (cnfSourceAuxWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) (j : Fin (cnfSourceAuxWidth n)) :
    cnfNfReconstruction used candidates flags wires original (pesFreshAuxLabels used candidates j)=
      cnfProducerSelection n (population n (fun i=>Bool.xor (original (wires i)) (flags i))) j :=
  current_pes_fresh_named_extend_aux _ _ _ _ _

theorem current_cnf_nf_reconstruction_count {n : Nat} (used : List String)
    (candidates : Fin (cnfSourceAuxWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) (j : Fin (cnfSourceAuxWidth n)) :
    pesCallerCountReconstruct ⟨List.ofFn (fun i=>(flags i,wires i)),1,
      pesCoverSeedSet n (cnfSourceAuxWidth n) j⟩ original=
        cnfNfReconstruction used candidates flags wires original (pesFreshAuxLabels used candidates j) := by
  rw [current_cnf_nf_reconstruction_aux,pesCallerCountReconstruct,
    current_pes_reconstruction_count_population]
  rfl

theorem current_cnf_nf_dictionary_reconstruction_consistent {n : Nat}
    (state : PesOrderedTaggedDictionary) (used : List String)
    (candidates : Fin (cnfSourceAuxWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) (hw : ∀ i,wires i∈used)
    (j : Fin (cnfSourceAuxWidth n)) :
    let x:=cnfNfReconstruction used candidates flags wires original
    ∃ value,(cnfNfFreshDictionary state used candidates flags wires).values
      (pesFreshAuxLabels used candidates j)=some value ∧
      pesTaggedValue value x=some (x (pesFreshAuxLabels used candidates j)) := by
  dsimp only
  refine ⟨pesTaggedCount ⟨List.ofFn (fun i=>(flags i,wires i)),1,
    pesCoverSeedSet n (cnfSourceAuxWidth n) j⟩,
    current_cnf_nf_dictionary_lookup state used candidates flags wires j,?_⟩
  simp only [pesTaggedValue,pesTaggedCount,Int.reduceEq,↓reduceIte]
  rw [current_cnf_nf_reconstruction_aux,pesCallerCountReconstruct,
    current_pes_reconstruction_count_population]
  simp_rw [current_cnf_nf_reconstruction_frame used candidates flags wires original _ (hw _)]
  rfl

theorem current_cnf_nf_dictionary_fresh_run {n : Nat} (state : PesOrderedTaggedDictionary)
    (used : List String) (candidates : Fin (cnfSourceAuxWidth n) → String)
    (flags : Assignment n) (wires : Fin n → String) (original : String → Bool)
    (hw : ∀ i,wires i∈used) (sol : String → Option Bool)
    (hs : ∀ name∈used,sol name=some (original name)) :
    pesTaggedRun (cnfNfFreshDictionary state used candidates flags wires).values
      (List.ofFn (pesFreshAuxLabels used candidates)) sol=
        some (pesReconstructedWrites (List.ofFn (pesFreshAuxLabels used candidates))
          (cnfNfReconstruction used candidates flags wires original) sol) := by
  rw [current_cnf_nf_dictionary_values]
  unfold pesTaggedFresh
  rw [current_pes_tagged_count_run]
  · apply current_pes_available_run_exact _ _ used _ original sol hs
    · intro key hk
      obtain ⟨j,rfl⟩:=List.mem_ofFn.mp hk
      exact current_pes_fresh_aux_disjoint used candidates j
    · intro key hk
      obtain ⟨j,rfl⟩:=List.mem_ofFn.mp hk
      refine ⟨⟨List.ofFn (fun i=>(flags i,wires i)),1,pesCoverSeedSet n (cnfSourceAuxWidth n) j⟩,
        current_pes_fresh_metadata_allocated_lookup _ _ used candidates _ j,rfl,?_,?_⟩
      · intro p hp
        obtain ⟨i,rfl⟩:=List.mem_ofFn.mp hp
        exact hw i
      · exact current_cnf_nf_reconstruction_count used candidates flags wires original j
  · intro key hk
    obtain ⟨j,rfl⟩:=List.mem_ofFn.mp hk
    exact ⟨⟨List.ofFn (fun i=>(flags i,wires i)),1,pesCoverSeedSet n (cnfSourceAuxWidth n) j⟩,
      current_pes_fresh_metadata_allocated_lookup _ _ used candidates _ j,rfl⟩

theorem current_cnf_nf_dictionary_full_run {n : Nat} (state : PesOrderedTaggedDictionary)
    (used : List String) (candidates : Fin (cnfSourceAuxWidth n) → String)
    (flags : Assignment n) (wires : Fin n → String) (original : String → Bool)
    (hw : ∀ i,wires i∈used) (hk : ∀ key∈state.keys,key∈used)
    (seed completed : String → Option Bool)
    (hp : pesTaggedRun state.values state.keys seed=some completed)
    (hs : ∀ name∈used,completed name=some (original name)) :
    let updated:=cnfNfFreshDictionary state used candidates flags wires
    pesTaggedRun updated.values updated.keys seed=
      some (pesReconstructedWrites (List.ofFn (pesFreshAuxLabels used candidates))
        (cnfNfReconstruction used candidates flags wires original) completed) := by
  dsimp only
  rw [current_cnf_nf_dictionary_keys state used candidates flags wires hk,
    current_pes_tagged_run_append,current_cnf_nf_dictionary_old_run state used candidates flags wires hk,hp]
  simp only [Option.bind_some]
  exact current_cnf_nf_dictionary_fresh_run state used candidates flags wires original hw completed hs

theorem current_cnf_nf_reconstructed_writes_frame {n : Nat} (used : List String)
    (candidates : Fin (cnfSourceAuxWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) (sol : String → Option Bool)
    (name : String) (hn : name∈used) :
    pesReconstructedWrites (List.ofFn (pesFreshAuxLabels used candidates))
      (cnfNfReconstruction used candidates flags wires original) sol name=sol name := by
  rw [current_pes_reconstructed_writes_lookup]
  have hf : name∉List.ofFn (pesFreshAuxLabels used candidates) := by
    intro h
    obtain ⟨j,he⟩:=List.mem_ofFn.mp h
    exact current_pes_fresh_aux_disjoint used candidates j (he.symm ▸ hn)
  simp [hf]

theorem current_cnf_nf_reconstructed_writes_aux {n : Nat} (used : List String)
    (candidates : Fin (cnfSourceAuxWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) (sol : String → Option Bool)
    (j : Fin (cnfSourceAuxWidth n)) :
    pesReconstructedWrites (List.ofFn (pesFreshAuxLabels used candidates))
      (cnfNfReconstruction used candidates flags wires original) sol (pesFreshAuxLabels used candidates j)=
        some (cnfProducerSelection n (population n (fun i=>Bool.xor (original (wires i)) (flags i))) j) := by
  rw [current_pes_reconstructed_writes_lookup]
  simp [current_cnf_nf_reconstruction_aux]

def cnfNfNamedPenalty {n : Nat} (used : List String)
    (candidates : Fin (cnfSourceAuxWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (x : String → Bool) : Int :=
  cnfProducerActualEnergy n (population n (fun i=>Bool.xor (x (wires i)) (flags i)))
    (fun j=>x (pesFreshAuxLabels used candidates j))

theorem current_cnf_nf_penalty_nonnegative {n : Nat} (hn : 2≤n) (used : List String)
    (candidates : Fin (cnfSourceAuxWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (x : String → Bool) : 0≤cnfNfNamedPenalty used candidates flags wires x :=
  current_cnf_return_actual_nonnegative n hn _ _

theorem current_cnf_nf_penalty_zero_clause {n : Nat} (hn : 2≤n) (used : List String)
    (candidates : Fin (cnfSourceAuxWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (x : String → Bool)
    (hz : cnfNfNamedPenalty used candidates flags wires x=0) :
    CnfSourceClause (List.ofFn (fun i=>(flags i,wires i))) x := by
  have h:=((current_cnf_return_actual_encodes n hn).zero_iff
    (population n (fun i=>Bool.xor (x (wires i)) (flags i)))).mp ⟨_,hz⟩
  change 0<pesCallerSignedCount _ x
  rw [current_pes_reconstruction_count_population]
  omega

theorem current_cnf_nf_reconstruction_zero {n : Nat} (hn : 2≤n) (used : List String)
    (candidates : Fin (cnfSourceAuxWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) (hw : ∀ i,wires i∈used)
    (hc : CnfSourceClause (List.ofFn (fun i=>(flags i,wires i))) original) :
    cnfNfNamedPenalty used candidates flags wires
      (cnfNfReconstruction used candidates flags wires original)=0 := by
  unfold cnfNfNamedPenalty
  simp_rw [current_cnf_nf_reconstruction_frame used candidates flags wires original _ (hw _),
    current_cnf_nf_reconstruction_aux]
  have hp : 1≤population n (fun i=>Bool.xor (original (wires i)) (flags i)) := by
    change 0<pesCallerSignedCount _ original at hc
    rw [current_pes_reconstruction_count_population] at hc
    omega
  exact current_cnf_return_selection_zero n _ hn hp (population_bound n _)

theorem current_cnf_nf_projected_zero {n : Nat} (hn : 2≤n) (used : List String)
    (candidates : Fin (cnfSourceAuxWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) (hw : ∀ i,wires i∈used) :
    (∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      cnfNfNamedPenalty used candidates flags wires x=0) ↔
        CnfSourceClause (List.ofFn (fun i=>(flags i,wires i))) original := by
  constructor
  · rintro ⟨x,hx,hz⟩
    have h:=current_cnf_nf_penalty_zero_clause hn used candidates flags wires x hz
    change 0<pesCallerSignedCount _ x at h
    change 0<pesCallerSignedCount _ original
    rw [current_pes_reconstruction_count_population] at h ⊢
    simpa only [hx _ (hw _)] using h
  · intro hc
    exact ⟨cnfNfReconstruction used candidates flags wires original,
      current_cnf_nf_reconstruction_frame used candidates flags wires original,
      current_cnf_nf_reconstruction_zero hn used candidates flags wires original hw hc⟩

end CryptoQUBO
