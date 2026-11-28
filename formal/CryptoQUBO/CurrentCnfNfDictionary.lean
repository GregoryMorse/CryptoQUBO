module
public import CryptoQUBO.CurrentCnfProducerReturn
public import CryptoQUBO.CurrentPesCallerReady
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNfFreshDictionary {n : Nat} (state : PesOrderedTaggedDictionary)
    (used : List String) (candidates : Fin (cnfSourceAuxWidth n) → String)
    (flags : Assignment n) (wires : Fin n → String) : PesOrderedTaggedDictionary :=
  pesOrderedTaggedInsertMany state
    (pesTaggedCountEntries (List.ofFn (fun i => (flags i,wires i))) (pesCoverSeedSet n (cnfSourceAuxWidth n))
      (pesFreshAuxLabels used candidates))

theorem current_cnf_nf_dictionary_ready {n : Nat} (state : PesOrderedTaggedDictionary)
    (seeds used : List String) (candidates : Fin (cnfSourceAuxWidth n) → String)
    (flags : Assignment n) (wires : Fin n → String) (h : PesTaggedReady state seeds used)
    (hw : ∀ i, wires i∈pesTaggedAvailableNames state.values state.keys seeds) :
    PesTaggedReady (cnfNfFreshDictionary state used candidates flags wires) seeds
      (used++List.ofFn (pesFreshAuxLabels used candidates)) := by
  have hk := current_pes_tagged_allocated_insert_keys (List.ofFn (fun i => (flags i,wires i)))
    (pesCoverSeedSet n (cnfSourceAuxWidth n)) used candidates state h.keysReserved
  have hv := current_pes_tagged_allocated_insert_values (List.ofFn (fun i => (flags i,wires i)))
    (pesCoverSeedSet n (cnfSourceAuxWidth n)) (pesFreshAuxLabels used candidates) state
  let updated := cnfNfFreshDictionary state used candidates flags wires
  have hm : ∀ key∈state.keys, updated.values key=state.values key := by
    intro key hkey
    have hv' : updated.values=pesTaggedFresh (List.ofFn (fun i => (flags i,wires i)))
        (pesCoverSeedSet n (cnfSourceAuxWidth n)) (pesFreshAuxLabels used candidates) state.values := hv
    rw [hv']
    exact current_pes_tagged_fresh_reserved_frame _ _ used candidates state.values key (h.keysReserved key hkey)
  have hk' : updated.keys=state.keys++List.ofFn (pesFreshAuxLabels used candidates) := hk
  have hv' : updated.values=pesTaggedFresh (List.ofFn (fun i => (flags i,wires i)))
      (pesCoverSeedSet n (cnfSourceAuxWidth n)) (pesFreshAuxLabels used candidates) state.values := hv
  constructor
  · rw [hk',List.nodup_append]
    refine ⟨h.distinct,List.nodup_ofFn_ofInjective (current_pes_fresh_aux_injective used candidates),?_⟩
    intro key hkey other hf he
    obtain ⟨j,rfl⟩ := List.mem_ofFn.mp hf
    exact current_pes_fresh_aux_disjoint used candidates j (he ▸ h.keysReserved _ hkey)
  · intro name hn
    rw [hk']
    simp only [List.mem_append,not_or]
    refine ⟨h.seedDisjoint name hn,?_⟩
    intro hf
    obtain ⟨j,rfl⟩ := List.mem_ofFn.mp hf
    exact current_pes_fresh_aux_disjoint used candidates j (h.seedsReserved _ hn)
  · rw [hk',current_pes_tagged_order_append]
    constructor
    · exact (current_pes_tagged_order_metadata_congr updated.values state.values state.keys seeds hm).mpr h.ordered
    · rw [current_pes_tagged_available_names_congr updated.values state.values state.keys seeds hm]
      apply current_pes_tagged_fixed_dependencies_order
      intro key hkey
      obtain ⟨j,rfl⟩ := List.mem_ofFn.mp hkey
      refine ⟨pesTaggedCount ⟨List.ofFn (fun i => (flags i,wires i)),1,pesCoverSeedSet n (cnfSourceAuxWidth n) j⟩,?_,?_⟩
      · rw [hv'];exact current_pes_tagged_fresh_lookup _ _ _ (current_pes_fresh_aux_injective used candidates) _ j
      · intro name hn
        simp only [pesTaggedDependencies,pesTaggedCount,Int.reduceEq,↓reduceIte,List.map_ofFn] at hn
        obtain ⟨i,he⟩ := List.mem_ofFn.mp hn
        exact he ▸ hw i
  · intro name hn;exact List.mem_append.mpr (Or.inl (h.seedsReserved name hn))
  · intro key hkey
    rw [hk'] at hkey
    rcases List.mem_append.mp hkey with ho | hn
    · exact List.mem_append.mpr (Or.inl (h.keysReserved key ho))
    · exact List.mem_append.mpr (Or.inr hn)

theorem current_cnf_nf_dictionary_values {n : Nat} (state : PesOrderedTaggedDictionary)
    (used : List String) (candidates : Fin (cnfSourceAuxWidth n) → String)
    (flags : Assignment n) (wires : Fin n → String) :
    (cnfNfFreshDictionary state used candidates flags wires).values=
      pesTaggedFresh (List.ofFn (fun i=>(flags i,wires i)))
        (pesCoverSeedSet n (cnfSourceAuxWidth n)) (pesFreshAuxLabels used candidates) state.values := by
  exact current_pes_tagged_allocated_insert_values _ _ _ _

theorem current_cnf_nf_dictionary_keys {n : Nat} (state : PesOrderedTaggedDictionary)
    (used : List String) (candidates : Fin (cnfSourceAuxWidth n) → String)
    (flags : Assignment n) (wires : Fin n → String)
    (hk : ∀ key∈state.keys,key∈used) :
    (cnfNfFreshDictionary state used candidates flags wires).keys=
      state.keys++List.ofFn (pesFreshAuxLabels used candidates) := by
  exact current_pes_tagged_allocated_insert_keys _ _ _ _ _ hk

theorem current_cnf_nf_dictionary_lookup {n : Nat} (state : PesOrderedTaggedDictionary)
    (used : List String) (candidates : Fin (cnfSourceAuxWidth n) → String)
    (flags : Assignment n) (wires : Fin n → String) (j : Fin (cnfSourceAuxWidth n)) :
    (cnfNfFreshDictionary state used candidates flags wires).values (pesFreshAuxLabels used candidates j)=
      some (pesTaggedCount ⟨List.ofFn (fun i=>(flags i,wires i)),1,
        pesCoverSeedSet n (cnfSourceAuxWidth n) j⟩) := by
  rw [current_cnf_nf_dictionary_values]
  exact current_pes_tagged_fresh_lookup _ _ _ (current_pes_fresh_aux_injective used candidates) _ j

theorem current_cnf_nf_dictionary_reserved_frame {n : Nat} (state : PesOrderedTaggedDictionary)
    (used : List String) (candidates : Fin (cnfSourceAuxWidth n) → String)
    (flags : Assignment n) (wires : Fin n → String) (key : String) (hk : key∈used) :
    (cnfNfFreshDictionary state used candidates flags wires).values key=state.values key := by
  rw [current_cnf_nf_dictionary_values]
  exact current_pes_tagged_fresh_reserved_frame _ _ _ _ _ _ hk

theorem current_cnf_nf_dictionary_old_run {n : Nat} (state : PesOrderedTaggedDictionary)
    (used : List String) (candidates : Fin (cnfSourceAuxWidth n) → String)
    (flags : Assignment n) (wires : Fin n → String) (hk : ∀ key∈state.keys,key∈used)
    (sol : String → Option Bool) :
    pesTaggedRun (cnfNfFreshDictionary state used candidates flags wires).values state.keys sol=
      pesTaggedRun state.values state.keys sol := by
  apply current_pes_tagged_run_metadata_congr
  intro key hkey
  exact current_cnf_nf_dictionary_reserved_frame state used candidates flags wires key (hk key hkey)

def cnfNfCallerStep {n : Nat} (state : PesTaggedCallerState)
    (candidates : Fin (cnfSourceAuxWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) : PesTaggedCallerState :=
  ⟨cnfNfFreshDictionary state.dictionary state.used candidates flags wires,
    state.used++List.ofFn (pesFreshAuxLabels state.used candidates),
    state.counter+(cnfSourceAuxWidth n : Int)⟩

theorem current_cnf_nf_caller_ready {n : Nat} (state : PesTaggedCallerState)
    (seeds : List String) (candidates : Fin (cnfSourceAuxWidth n) → String)
    (flags : Assignment n) (wires : Fin n → String)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (hw : ∀ i,wires i∈pesTaggedAvailableNames state.dictionary.values state.dictionary.keys seeds) :
    PesTaggedReady (cnfNfCallerStep state candidates flags wires).dictionary seeds
      (cnfNfCallerStep state candidates flags wires).used :=
  current_cnf_nf_dictionary_ready _ _ _ _ _ _ h hw

theorem current_cnf_nf_caller_counter {n : Nat} (state : PesTaggedCallerState)
    (candidates : Fin (cnfSourceAuxWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) :
    (cnfNfCallerStep state candidates flags wires).counter=
      state.counter+(cnfSourceAuxWidth n : Int) := rfl

end CryptoQUBO
