module
public import CryptoQUBO.CurrentCnfNfReconstruction
public import CryptoQUBO.CurrentPesNamedEmissionEvents
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNfNamedEvents {n : Nat} (used : List String)
    (candidates : Fin (cnfSourceAuxWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) : List (PesNamedEmissionEvent String) :=
  pesNamedEmissionEvents (cnfProducerActualCoefficients n) flags wires
    (pesFreshAuxLabels used candidates)

def cnfNfNamedEmit {n : Nat} (used : List String)
    (candidates : Fin (cnfSourceAuxWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (initial : PesNamedSparseState String) : PesNamedSparseState String :=
  pesNamedEmissionEventRun initial (cnfNfNamedEvents used candidates flags wires)

def cnfNfNamedCallerStep {n : Nat} (cursor : PesTaggedCallerState × PesNamedSparseState String)
    (candidates : Fin (cnfSourceAuxWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) : PesTaggedCallerState × PesNamedSparseState String :=
  (cnfNfCallerStep cursor.1 candidates flags wires,
    cnfNfNamedEmit cursor.1.used candidates flags wires cursor.2)

theorem current_cnf_nf_sparse_store_exact {n N : Nat} (names : Fin N → String)
    (used : List String) (candidates : Fin (cnfSourceAuxWidth n) → String)
    (flags : Assignment n) (wires : Fin n → String) (inputs : Fin n → Fin N)
    (aux : Fin (cnfSourceAuxWidth n) → Fin N) (hw : ∀ i,names (inputs i)=wires i)
    (ha : ∀ j,names (aux j)=pesFreshAuxLabels used candidates j)
    (initial : PesNamedSparseState String) :
    cnfNfNamedEmit used candidates flags wires initial=
      pesNamedEmit names initial (pesEmissionTerms (cnfProducerActualCoefficients n) flags inputs aux) := by
  have hi : names∘inputs=wires := funext hw
  have hj : names∘aux=pesFreshAuxLabels used candidates := funext ha
  unfold cnfNfNamedEmit cnfNfNamedEvents
  rw [← hi,← hj,current_pes_named_emission_store_exact]

theorem current_cnf_nf_sparse_energy {n N : Nat} (names : Fin N ↪o String)
    (used : List String) (candidates : Fin (cnfSourceAuxWidth n) → String)
    (flags : Assignment n) (wires : Fin n → String) (inputs : Fin n → Fin N)
    (aux : Fin (cnfSourceAuxWidth n) → Fin N) (hw : ∀ i,names (inputs i)=wires i)
    (ha : ∀ j,names (aux j)=pesFreshAuxLabels used candidates j)
    (initial : PesNamedSparseState String) (x : String → Bool) :
    pesNamedFiniteEnergy names (cnfNfNamedEmit used candidates flags wires initial) x=
      pesNamedFiniteEnergy names initial x+cnfNfNamedPenalty used candidates flags wires x := by
  rw [current_cnf_nf_sparse_store_exact names used candidates flags wires inputs aux hw ha,
    current_pes_named_emission_energy,current_cnf_return_polynomial_population]
  simp_rw [hw,ha]
  rfl

theorem current_cnf_nf_sparse_increment_nonnegative {n N : Nat} (hn : 2≤n)
    (names : Fin N ↪o String) (used : List String)
    (candidates : Fin (cnfSourceAuxWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (inputs : Fin n → Fin N) (aux : Fin (cnfSourceAuxWidth n) → Fin N)
    (hw : ∀ i,names (inputs i)=wires i) (ha : ∀ j,names (aux j)=pesFreshAuxLabels used candidates j)
    (initial : PesNamedSparseState String) (x : String → Bool) :
    pesNamedFiniteEnergy names initial x≤
      pesNamedFiniteEnergy names (cnfNfNamedEmit used candidates flags wires initial) x := by
  rw [current_cnf_nf_sparse_energy names used candidates flags wires inputs aux hw ha]
  have h:=current_cnf_nf_penalty_nonnegative hn used candidates flags wires x
  omega

theorem current_cnf_nf_sparse_zero_increment {n N : Nat} (names : Fin N ↪o String)
    (used : List String) (candidates : Fin (cnfSourceAuxWidth n) → String)
    (flags : Assignment n) (wires : Fin n → String) (inputs : Fin n → Fin N)
    (aux : Fin (cnfSourceAuxWidth n) → Fin N) (hw : ∀ i,names (inputs i)=wires i)
    (ha : ∀ j,names (aux j)=pesFreshAuxLabels used candidates j)
    (initial : PesNamedSparseState String) (x : String → Bool) :
    pesNamedFiniteEnergy names (cnfNfNamedEmit used candidates flags wires initial) x=
      pesNamedFiniteEnergy names initial x ↔ cnfNfNamedPenalty used candidates flags wires x=0 := by
  rw [current_cnf_nf_sparse_energy names used candidates flags wires inputs aux hw ha]
  omega

theorem current_cnf_nf_sparse_projected_zero {n N : Nat} (hn : 2≤n)
    (names : Fin N ↪o String) (used : List String)
    (candidates : Fin (cnfSourceAuxWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (inputs : Fin n → Fin N) (aux : Fin (cnfSourceAuxWidth n) → Fin N)
    (hw : ∀ i,names (inputs i)=wires i) (ha : ∀ j,names (aux j)=pesFreshAuxLabels used candidates j)
    (initial : PesNamedSparseState String) (original : String → Bool) (hr : ∀ i,wires i∈used) :
    (∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      pesNamedFiniteEnergy names (cnfNfNamedEmit used candidates flags wires initial) x=
        pesNamedFiniteEnergy names initial x) ↔
      CnfSourceClause (List.ofFn (fun i=>(flags i,wires i))) original := by
  simp only [current_cnf_nf_sparse_zero_increment names used candidates flags wires inputs aux hw ha]
  exact current_cnf_nf_projected_zero hn used candidates flags wires original hr

theorem current_cnf_nf_decoded_reconstruction_zero {n : Nat} (hn : 2≤n)
    (used : List String) (candidates : Fin (cnfSourceAuxWidth n) → String)
    (flags : Assignment n) (wires : Fin n → String) (original : String → Bool)
    (hw : ∀ i,wires i∈used) (sol : String → Option Bool)
    (hs : ∀ name∈used,sol name=some (original name))
    (hc : CnfSourceClause (List.ofFn (fun i=>(flags i,wires i))) original) :
    cnfNfNamedPenalty used candidates flags wires
      (fun name=>(pesReconstructedWrites (List.ofFn (pesFreshAuxLabels used candidates))
        (cnfNfReconstruction used candidates flags wires original) sol name).getD false)=0 := by
  unfold cnfNfNamedPenalty
  simp_rw [current_cnf_nf_reconstructed_writes_frame used candidates flags wires original sol _ (hw _),
    hs _ (hw _),Option.getD_some,current_cnf_nf_reconstructed_writes_aux,Option.getD_some]
  have hp : 1≤population n (fun i=>Bool.xor (original (wires i)) (flags i)) := by
    change 0<pesCallerSignedCount _ original at hc
    rw [current_pes_reconstruction_count_population] at hc
    omega
  exact current_cnf_return_selection_zero n _ hn hp (population_bound n _)

theorem current_cnf_nf_coupled_reconstruction {n : Nat} (hn : 2≤n)
    (state : PesTaggedCallerState) (candidates : Fin (cnfSourceAuxWidth n) → String)
    (flags : Assignment n) (wires : Fin n → String) (original : String → Bool)
    (hw : ∀ i,wires i∈state.used) (hk : ∀ key∈state.dictionary.keys,key∈state.used)
    (seed completed : String → Option Bool)
    (hp : pesTaggedRun state.dictionary.values state.dictionary.keys seed=some completed)
    (hs : ∀ name∈state.used,completed name=some (original name))
    (hc : CnfSourceClause (List.ofFn (fun i=>(flags i,wires i))) original) :
    ∃ final,pesTaggedRun (cnfNfCallerStep state candidates flags wires).dictionary.values
      (cnfNfCallerStep state candidates flags wires).dictionary.keys seed=some final ∧
      (∀ name∈state.used,final name=completed name) ∧
      cnfNfNamedPenalty state.used candidates flags wires (fun name=>(final name).getD false)=0 := by
  refine ⟨_,current_cnf_nf_dictionary_full_run state.dictionary state.used candidates flags wires original
    hw hk seed completed hp hs,?_,?_⟩
  · exact current_cnf_nf_reconstructed_writes_frame state.used candidates flags wires original completed
  · exact current_cnf_nf_decoded_reconstruction_zero hn state.used candidates flags wires original hw completed hs hc

theorem current_cnf_nf_coupled_sparse_reconstruction {n N : Nat} (hn : 2≤n)
    (names : Fin N ↪o String) (cursor : PesTaggedCallerState × PesNamedSparseState String)
    (candidates : Fin (cnfSourceAuxWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (inputs : Fin n → Fin N) (aux : Fin (cnfSourceAuxWidth n) → Fin N)
    (hi : ∀ i,names (inputs i)=wires i)
    (ha : ∀ j,names (aux j)=pesFreshAuxLabels cursor.1.used candidates j)
    (original : String → Bool) (hw : ∀ i,wires i∈cursor.1.used)
    (hk : ∀ key∈cursor.1.dictionary.keys,key∈cursor.1.used)
    (seed completed : String → Option Bool)
    (hp : pesTaggedRun cursor.1.dictionary.values cursor.1.dictionary.keys seed=some completed)
    (hs : ∀ name∈cursor.1.used,completed name=some (original name))
    (hc : CnfSourceClause (List.ofFn (fun i=>(flags i,wires i))) original) :
    let next:=cnfNfNamedCallerStep cursor candidates flags wires
    ∃ final,pesTaggedRun next.1.dictionary.values next.1.dictionary.keys seed=some final ∧
      (∀ name∈cursor.1.used,final name=completed name) ∧
      pesNamedFiniteEnergy names next.2 (fun name=>(final name).getD false)=
        pesNamedFiniteEnergy names cursor.2 (fun name=>(final name).getD false) := by
  obtain ⟨final,hf,hframe,hzero⟩:=current_cnf_nf_coupled_reconstruction hn cursor.1 candidates
    flags wires original hw hk seed completed hp hs hc
  refine ⟨final,hf,hframe,?_⟩
  exact (current_cnf_nf_sparse_zero_increment names cursor.1.used candidates flags wires inputs aux
    hi ha cursor.2 (fun name=>(final name).getD false)).mpr hzero

theorem current_cnf_nf_coupled_ready {n : Nat}
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (seeds : List String)
    (candidates : Fin (cnfSourceAuxWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (h : PesTaggedReady cursor.1.dictionary seeds cursor.1.used)
    (hw : ∀ i,wires i∈pesTaggedAvailableNames cursor.1.dictionary.values cursor.1.dictionary.keys seeds) :
    let next:=cnfNfNamedCallerStep cursor candidates flags wires
    PesTaggedReady next.1.dictionary seeds next.1.used :=
  current_cnf_nf_caller_ready cursor.1 seeds candidates flags wires h hw

end CryptoQUBO
