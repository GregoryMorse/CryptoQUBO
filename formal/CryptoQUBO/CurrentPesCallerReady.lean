module
public import CryptoQUBO.CurrentPesPrefixConsistency
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def pesTaggedAvailableNames (metadata : String → Option PesTaggedMetadata)
    (keys seeds : List String) : List String :=
  keys.foldl (fun available key => match metadata key with
    | none => available
    | some value => if pesTaggedRecognized value then key::available else available) seeds

theorem current_pes_tagged_order_mono (metadata : String → Option PesTaggedMetadata)
    (keys first other : List String) (h : PesTaggedOrder metadata keys first)
    (hs : ∀ name∈first, name∈other) : PesTaggedOrder metadata keys other := by
  induction keys generalizing first other with
  | nil => trivial
  | cons key rest ih =>
    obtain ⟨value,hm,hd,hr⟩ := h
    refine ⟨value,hm,fun name hn => hs name (hd name hn),?_⟩
    apply ih _ _ hr
    intro name hn
    by_cases hv : pesTaggedRecognized value
    · simp only [hv,↓reduceIte] at hn ⊢
      rcases List.mem_cons.mp hn with he | hn
      · exact List.mem_cons.mpr (Or.inl he)
      · exact List.mem_cons.mpr (Or.inr (hs name hn))
    · simpa only [hv,↓reduceIte] using hs name (by simpa only [hv,↓reduceIte] using hn)

theorem current_pes_tagged_available_names_mono (metadata : String → Option PesTaggedMetadata)
    (keys seeds : List String) : ∀ name∈seeds, name∈pesTaggedAvailableNames metadata keys seeds := by
  induction keys generalizing seeds with
  | nil => intro name hn;exact hn
  | cons key rest ih =>
    intro name hn
    unfold pesTaggedAvailableNames
    rw [List.foldl_cons]
    apply ih
    cases metadata key with
    | none => exact hn
    | some value =>
      change name∈(if pesTaggedRecognized value then key::seeds else seeds)
      split_ifs <;> simp [hn]

theorem current_pes_tagged_available_names_bound (metadata : String → Option PesTaggedMetadata)
    (keys seeds : List String) : ∀ name∈pesTaggedAvailableNames metadata keys seeds, name∈seeds++keys := by
  induction keys generalizing seeds with
  | nil => intro name hn;simpa [pesTaggedAvailableNames] using hn
  | cons key rest ih =>
    intro name hn
    unfold pesTaggedAvailableNames at hn
    rw [List.foldl_cons] at hn
    have hp := ih _ name hn
    cases hm : metadata key with
    | none =>
      simp only [hm] at hp
      rcases List.mem_append.mp hp with hs | hr
      · exact List.mem_append.mpr (Or.inl hs)
      · exact List.mem_append.mpr (Or.inr (by simp [hr]))
    | some value =>
      by_cases hr : pesTaggedRecognized value
      · simp only [hm,hr,↓reduceIte,List.mem_append,List.mem_cons] at hp
        rcases hp with (he | hs) | hr
        · exact List.mem_append.mpr (Or.inr (by simp [he]))
        · exact List.mem_append.mpr (Or.inl hs)
        · exact List.mem_append.mpr (Or.inr (by simp [hr]))
      · simp only [hm,hr,↓reduceIte] at hp
        rcases List.mem_append.mp hp with hs | hr
        · exact List.mem_append.mpr (Or.inl hs)
        · exact List.mem_append.mpr (Or.inr (by simp [hr]))

theorem current_pes_tagged_order_append (metadata : String → Option PesTaggedMetadata)
    (first rest seeds : List String) :
    PesTaggedOrder metadata (first++rest) seeds ↔
      PesTaggedOrder metadata first seeds ∧
      PesTaggedOrder metadata rest (pesTaggedAvailableNames metadata first seeds) := by
  induction first generalizing seeds with
  | nil => simp [PesTaggedOrder,pesTaggedAvailableNames]
  | cons key first ih =>
    simp only [List.cons_append,PesTaggedOrder,pesTaggedAvailableNames,List.foldl_cons]
    constructor
    · rintro ⟨value,hm,hd,hr⟩
      obtain ⟨hf,hs⟩ := (ih _).mp hr
      exact ⟨⟨value,hm,hd,hf⟩,by simpa [hm,pesTaggedAvailableNames] using hs⟩
    · rintro ⟨⟨value,hm,hd,hf⟩,hs⟩
      refine ⟨value,hm,hd,(ih _).mpr ⟨hf,?_⟩⟩
      simpa [hm,pesTaggedAvailableNames] using hs

theorem current_pes_tagged_order_metadata_congr (metadata other : String → Option PesTaggedMetadata)
    (keys seeds : List String) (h : ∀ key∈keys, metadata key=other key) :
    PesTaggedOrder metadata keys seeds ↔ PesTaggedOrder other keys seeds := by
  induction keys generalizing seeds with
  | nil => rfl
  | cons key rest ih =>
    simp only [PesTaggedOrder,h key (by simp)]
    constructor <;> rintro ⟨value,hm,hd,hr⟩
    · exact ⟨value,hm,hd,(ih _ (fun name hn => h name (by simp [hn]))).mp hr⟩
    · exact ⟨value,hm,hd,(ih _ (fun name hn => h name (by simp [hn]))).mpr hr⟩

theorem current_pes_tagged_available_names_congr (metadata other : String → Option PesTaggedMetadata)
    (keys seeds : List String) (h : ∀ key∈keys, metadata key=other key) :
    pesTaggedAvailableNames metadata keys seeds=pesTaggedAvailableNames other keys seeds := by
  induction keys generalizing seeds with
  | nil => rfl
  | cons key rest ih =>
    unfold pesTaggedAvailableNames
    rw [List.foldl_cons,List.foldl_cons,h key (by simp)]
    apply ih _ (fun name hn => h name (by simp [hn]))

theorem current_pes_tagged_order_dependencies_reserved (metadata : String → Option PesTaggedMetadata)
    (keys seeds used : List String) (ho : PesTaggedOrder metadata keys seeds)
    (hs : ∀ name∈seeds, name∈used) (hk : ∀ key∈keys, key∈used) :
    ∀ key∈keys, ∀ value, metadata key=some value → ∀ name∈pesTaggedDependencies value, name∈used := by
  induction keys generalizing seeds with
  | nil => simp
  | cons key rest ih =>
    obtain ⟨payload,hm,hd,hr⟩ := ho
    have hsr : ∀ name∈(if pesTaggedRecognized payload then key::seeds else seeds), name∈used := by
      intro name hn
      split_ifs at hn
      · rcases List.mem_cons.mp hn with he | hn
        · exact he ▸ hk key (by simp)
        · exact hs name hn
      · exact hs name hn
    intro name hn value hv dep hdep
    rcases List.mem_cons.mp hn with he | hn
    · subst name
      have he : value=payload := Option.some.inj (hv.symm.trans hm)
      subst value
      exact hs dep (hd dep hdep)
    · exact ih _ hr hsr (fun name hn => hk name (by simp [hn])) name hn value hv dep hdep

theorem current_pes_tagged_fixed_dependencies_order (metadata : String → Option PesTaggedMetadata)
    (keys available : List String)
    (h : ∀ key∈keys, ∃ value, metadata key=some value ∧
      (∀ name∈pesTaggedDependencies value, name∈available)) :
    PesTaggedOrder metadata keys available := by
  induction keys with
  | nil => trivial
  | cons key rest ih =>
    obtain ⟨value,hm,hd⟩ := h key (by simp)
    refine ⟨value,hm,hd,?_⟩
    apply current_pes_tagged_order_mono metadata rest available _
      (ih (fun name hn => h name (by simp [hn])))
    intro name hn
    split_ifs <;> simp [hn]

structure PesTaggedReady (state : PesOrderedTaggedDictionary) (seeds used : List String) : Prop where
  distinct : state.keys.Nodup
  seedDisjoint : ∀ name∈seeds, name∉state.keys
  ordered : PesTaggedOrder state.values state.keys seeds
  seedsReserved : ∀ name∈seeds, name∈used
  keysReserved : ∀ key∈state.keys, key∈used

def pesTaggedFreshDictionary {n : Nat} (state : PesOrderedTaggedDictionary)
    (used : List String) (candidates : Fin (pesProducerWidth n) → String)
    (flags : Assignment n) (wires : Fin n → String) : PesOrderedTaggedDictionary :=
  pesOrderedTaggedInsertMany state
    (pesTaggedCountEntries (List.ofFn (fun i => (flags i,wires i))) (pesProducerReturnedSet n)
      (pesFreshAuxLabels used candidates))

theorem current_pes_tagged_fresh_dictionary_ready {n : Nat} (state : PesOrderedTaggedDictionary)
    (seeds used : List String) (candidates : Fin (pesProducerWidth n) → String)
    (flags : Assignment n) (wires : Fin n → String) (h : PesTaggedReady state seeds used)
    (hw : ∀ i, wires i∈pesTaggedAvailableNames state.values state.keys seeds) :
    PesTaggedReady (pesTaggedFreshDictionary state used candidates flags wires) seeds
      (used++List.ofFn (pesFreshAuxLabels used candidates)) := by
  have hk := current_pes_tagged_allocated_insert_keys (List.ofFn (fun i => (flags i,wires i)))
    (pesProducerReturnedSet n) used candidates state h.keysReserved
  have hv := current_pes_tagged_allocated_insert_values (List.ofFn (fun i => (flags i,wires i)))
    (pesProducerReturnedSet n) (pesFreshAuxLabels used candidates) state
  let updated := pesTaggedFreshDictionary state used candidates flags wires
  have hm : ∀ key∈state.keys, updated.values key=state.values key := by
    intro key hkey
    have hv' : updated.values=pesTaggedFresh (List.ofFn (fun i => (flags i,wires i)))
        (pesProducerReturnedSet n) (pesFreshAuxLabels used candidates) state.values := hv
    rw [hv']
    exact current_pes_tagged_fresh_reserved_frame _ _ used candidates state.values key (h.keysReserved key hkey)
  have hk' : updated.keys=state.keys++List.ofFn (pesFreshAuxLabels used candidates) := hk
  have hv' : updated.values=pesTaggedFresh (List.ofFn (fun i => (flags i,wires i)))
      (pesProducerReturnedSet n) (pesFreshAuxLabels used candidates) state.values := hv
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
      refine ⟨pesTaggedCount ⟨List.ofFn (fun i => (flags i,wires i)),1,pesProducerReturnedSet n j⟩,?_,?_⟩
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

theorem current_pes_tagged_available_names_domain (metadata : String → Option PesTaggedMetadata)
    (keys seeds : List String) (sol : String → Option Bool) (h : PesSolutionAvailable seeds sol) :
    PesSolutionAvailable (pesTaggedAvailableNames metadata keys seeds)
      (pesTaggedReferenceRun metadata keys sol) := by
  induction keys generalizing seeds sol with
  | nil => exact h
  | cons key rest ih =>
    unfold pesTaggedAvailableNames pesTaggedReferenceRun
    rw [List.foldl_cons,List.foldl_cons]
    apply ih
    cases hm : metadata key with
    | none => simpa [hm,pesTaggedReferenceStep] using h
    | some value => simpa [hm] using current_pes_tagged_reference_domain metadata sol key value hm seeds h

structure PesTaggedCall where
  arity : Nat
  flags : Assignment arity
  wires : Fin arity → String
  candidates : Fin (pesProducerWidth arity) → String

structure PesTaggedCallerState where
  dictionary : PesOrderedTaggedDictionary
  used : List String
  counter : Int

def pesTaggedCallerStep (state : PesTaggedCallerState) (call : PesTaggedCall) : PesTaggedCallerState :=
  ⟨pesTaggedFreshDictionary state.dictionary state.used call.candidates call.flags call.wires,
    state.used++List.ofFn (pesFreshAuxLabels state.used call.candidates),
    state.counter+(pesProducerWidth call.arity : Int)⟩

def PesTaggedCallAvailable (state : PesTaggedCallerState) (seeds : List String) (call : PesTaggedCall) : Prop :=
  ∀ i, call.wires i∈pesTaggedAvailableNames state.dictionary.values state.dictionary.keys seeds

def pesTaggedCallerRun (state : PesTaggedCallerState) (calls : List PesTaggedCall) : PesTaggedCallerState :=
  calls.foldl pesTaggedCallerStep state

def PesTaggedCallsAvailable (seeds : List String) : PesTaggedCallerState → List PesTaggedCall → Prop
  | _,[] => True
  | state,call::rest => PesTaggedCallAvailable state seeds call ∧
      PesTaggedCallsAvailable seeds (pesTaggedCallerStep state call) rest

theorem current_pes_tagged_ready_inputs_reserved (state : PesTaggedCallerState) (seeds : List String)
    (h : PesTaggedReady state.dictionary seeds state.used) (call : PesTaggedCall)
    (ha : PesTaggedCallAvailable state seeds call) : ∀ i, call.wires i∈state.used := by
  intro i
  rcases List.mem_append.mp (current_pes_tagged_available_names_bound _ _ _ (call.wires i) (ha i)) with hs | hk
  · exact h.seedsReserved _ hs
  · exact h.keysReserved _ hk

theorem current_pes_tagged_caller_step_ready (state : PesTaggedCallerState) (seeds : List String)
    (h : PesTaggedReady state.dictionary seeds state.used) (call : PesTaggedCall)
    (ha : PesTaggedCallAvailable state seeds call) :
    PesTaggedReady (pesTaggedCallerStep state call).dictionary seeds (pesTaggedCallerStep state call).used := by
  exact current_pes_tagged_fresh_dictionary_ready state.dictionary seeds state.used call.candidates call.flags call.wires h ha

theorem current_pes_tagged_caller_run_ready (state : PesTaggedCallerState) (seeds : List String)
    (calls : List PesTaggedCall) (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesTaggedCallsAvailable seeds state calls) :
    PesTaggedReady (pesTaggedCallerRun state calls).dictionary seeds (pesTaggedCallerRun state calls).used := by
  induction calls generalizing state with
  | nil => exact h
  | cons call rest ih =>
    exact ih (pesTaggedCallerStep state call) (current_pes_tagged_caller_step_ready state seeds h call ha.1) ha.2

theorem current_pes_tagged_caller_run_counter (state : PesTaggedCallerState) (calls : List PesTaggedCall) :
    (pesTaggedCallerRun state calls).counter =
      state.counter+(calls.map (fun call => (pesProducerWidth call.arity : Int))).sum := by
  induction calls generalizing state with
  | nil => simp [pesTaggedCallerRun]
  | cons call rest ih =>
    unfold pesTaggedCallerRun
    rw [List.foldl_cons]
    change (pesTaggedCallerRun (pesTaggedCallerStep state call) rest).counter=_
    rw [ih]
    simp [pesTaggedCallerStep,Int.add_assoc]

theorem current_pes_tagged_caller_run_used_mono (state : PesTaggedCallerState) (calls : List PesTaggedCall) :
    ∀ name∈state.used, name∈(pesTaggedCallerRun state calls).used := by
  induction calls generalizing state with
  | nil => intro name hn;exact hn
  | cons call rest ih =>
    intro name hn
    apply ih (pesTaggedCallerStep state call) name
    exact List.mem_append.mpr (Or.inl hn)

theorem current_pes_tagged_caller_run_reconstruction (state : PesTaggedCallerState) (seeds : List String)
    (calls : List PesTaggedCall) (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesTaggedCallsAvailable seeds state calls) (sol : String → Option Bool)
    (hs : PesSolutionAvailable seeds sol) :
    let final := pesTaggedCallerRun state calls
    ∃ completed, pesTaggedRun final.dictionary.values final.dictionary.keys sol=some completed ∧
      PesTaggedConsistent final.dictionary.values final.dictionary.keys completed ∧
      (∀ name∈seeds, completed name=sol name) ∧
      PesSolutionAvailable
        (pesTaggedAvailableNames final.dictionary.values final.dictionary.keys seeds) completed := by
  dsimp only
  have hr := current_pes_tagged_caller_run_ready state seeds calls h ha
  let final := pesTaggedCallerRun state calls
  obtain ⟨completed,hp,hc,hframe⟩ := current_pes_tagged_ordered_run_consistent final.dictionary.values final.dictionary.keys seeds sol hr.distinct hr.seedDisjoint hr.ordered hs
  refine ⟨completed,hp,hc,hframe,?_⟩
  have he : completed=pesTaggedReferenceRun final.dictionary.values final.dictionary.keys sol :=
    Option.some.inj (hp.symm.trans (current_pes_tagged_ordered_run_exact _ _ seeds sol hr.ordered hs))
  rw [he]
  exact current_pes_tagged_available_names_domain _ _ seeds sol hs

def PesTaggedSubmapKeysGraph {N : Nat} (graph : Fin N → PesReservationObject N)
    (root : Fin N) (keys : List String) : Prop :=
  ∃ keyNodes valueNodes : List (Fin N), graph root = .container (keyNodes++valueNodes) ∧
    ∀ key∈keys, ∃ node∈keyNodes, graph node = .label key

theorem current_pes_tagged_submap_keys_reserved {N : Nat} (graph : Fin N → PesReservationObject N)
    (roots : List (Fin N)) (initial : Finset String) (root : Fin N) (keys : List String)
    (hr : root∈roots) (hg : PesTaggedSubmapKeysGraph graph root keys) :
    ∀ key∈keys, key∈pesCallerReserveMany graph roots initial := by
  obtain ⟨keyNodes,valueNodes,hroot,hkeys⟩ := hg
  intro key hk
  obtain ⟨node,hn,hlabel⟩ := hkeys key hk
  exact current_pes_caller_reserve_many_reachable graph roots initial root node key hr
    (PesReservationReachable.child (PesReservationReachable.root (node := root) (by simp))
      (by simp [hroot,pesReservationChildren,hn])) hlabel

theorem current_pes_tagged_graph_initial_ready {N : Nat} (graph : Fin N → PesReservationObject N)
    (roots : List (Fin N)) (initial : Finset String) (root : Fin N)
    (state : PesOrderedTaggedDictionary) (seeds : List String)
    (hr : root∈roots) (hg : PesTaggedSubmapKeysGraph graph root state.keys)
    (hn : state.keys.Nodup) (hd : ∀ name∈seeds, name∉state.keys)
    (ho : PesTaggedOrder state.values state.keys seeds) (hs : ∀ name∈seeds, name∈initial) :
    PesTaggedReady state seeds (pesCallerReserveMany graph roots initial).toList := by
  refine ⟨hn,hd,ho,?_,?_⟩
  · intro name hm
    exact Finset.mem_toList.mpr (current_pes_caller_reserve_many_mono graph roots initial (hs name hm))
  · intro key hk
    exact Finset.mem_toList.mpr (current_pes_tagged_submap_keys_reserved graph roots initial root state.keys hr hg key hk)

theorem current_pes_tagged_caller_run_old_lookup (state : PesTaggedCallerState) (seeds : List String)
    (calls : List PesTaggedCall) (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesTaggedCallsAvailable seeds state calls) (key : String) (hk : key∈state.used) :
    (pesTaggedCallerRun state calls).dictionary.values key=state.dictionary.values key := by
  induction calls generalizing state with
  | nil => rfl
  | cons call rest ih =>
    change (pesTaggedCallerRun (pesTaggedCallerStep state call) rest).dictionary.values key=_
    rw [ih _ (current_pes_tagged_caller_step_ready state seeds h call ha.1) ha.2
      (List.mem_append.mpr (Or.inl hk))]
    unfold pesTaggedCallerStep pesTaggedFreshDictionary
    rw [current_pes_tagged_allocated_insert_values]
    exact current_pes_tagged_fresh_reserved_frame _ _ state.used call.candidates state.dictionary.values key hk

theorem current_pes_tagged_caller_run_keys_mono (state : PesTaggedCallerState) (seeds : List String)
    (calls : List PesTaggedCall) (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesTaggedCallsAvailable seeds state calls) :
    ∀ key∈state.dictionary.keys, key∈(pesTaggedCallerRun state calls).dictionary.keys := by
  induction calls generalizing state with
  | nil => intro key hk;exact hk
  | cons call rest ih =>
    intro key hk
    apply ih (pesTaggedCallerStep state call)
      (current_pes_tagged_caller_step_ready state seeds h call ha.1) ha.2 key
    change key∈(pesTaggedFreshDictionary state.dictionary state.used call.candidates call.flags call.wires).keys
    unfold pesTaggedFreshDictionary
    rw [current_pes_tagged_allocated_insert_keys _ _ state.used call.candidates state.dictionary h.keysReserved]
    exact List.mem_append.mpr (Or.inl hk)

end CryptoQUBO
