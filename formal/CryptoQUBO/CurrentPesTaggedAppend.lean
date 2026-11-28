module
public import CryptoQUBO.CurrentPesTaggedPrefix
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def pesTaggedCount (value : PesCallerCountMetadata) : PesTaggedMetadata :=
  ⟨value.tag,[],0,value.literals,value.counts⟩

def pesTaggedStored : Sum PesTaggedMetadata PesCallerCountMetadata → PesTaggedMetadata
  | .inl value => value
  | .inr value => pesTaggedCount value

def pesTaggedLift (metadata : String → Option (Sum PesTaggedMetadata PesCallerCountMetadata)) :
    String → Option PesTaggedMetadata := fun key => (metadata key).map pesTaggedStored

def pesTaggedFresh {m : Nat} (C : List (Bool × String)) (covers : Fin m → Finset Nat)
    (names : Fin m → String) (initial : String → Option PesTaggedMetadata) :
    String → Option PesTaggedMetadata :=
  pesTaggedLift (pesFreshMetadata C covers names (fun key => (initial key).map Sum.inl))

theorem current_pes_tagged_lift_initial (initial : String → Option PesTaggedMetadata) :
    pesTaggedLift (fun key => (initial key).map Sum.inl)=initial := by
  funext key
  cases h : initial key <;> simp [pesTaggedLift,pesTaggedStored,h]

theorem current_pes_tagged_fresh_frame {m : Nat} (C : List (Bool × String))
    (covers : Fin m → Finset Nat) (names : Fin m → String)
    (initial : String → Option PesTaggedMetadata) (key : String)
    (h : ∀ j, key≠names j) : pesTaggedFresh C covers names initial key=initial key := by
  unfold pesTaggedFresh pesTaggedLift
  rw [current_pes_fresh_metadata_frame C covers names _ key h]
  cases initial key <;> rfl

theorem current_pes_tagged_fresh_lookup {m : Nat} (C : List (Bool × String))
    (covers : Fin m → Finset Nat) (names : Fin m → String) (hn : Function.Injective names)
    (initial : String → Option PesTaggedMetadata) (j : Fin m) :
    pesTaggedFresh C covers names initial (names j)=some (pesTaggedCount ⟨C,1,covers j⟩) := by
  unfold pesTaggedFresh pesTaggedLift
  rw [current_pes_fresh_metadata_lookup C covers names hn _ j]
  rfl

theorem current_pes_tagged_fresh_reserved_frame {m : Nat} (C : List (Bool × String))
    (covers : Fin m → Finset Nat) (used : List String) (candidates : Fin m → String)
    (initial : String → Option PesTaggedMetadata) (key : String) (hk : key∈used) :
    pesTaggedFresh C covers (pesFreshAuxLabels used candidates) initial key=initial key := by
  apply current_pes_tagged_fresh_frame
  intro j he
  exact current_pes_fresh_aux_disjoint used candidates j (he ▸ hk)

theorem current_pes_tagged_fresh_old_run {m : Nat} (C : List (Bool × String))
    (covers : Fin m → Finset Nat) (used : List String) (candidates : Fin m → String)
    (initial : String → Option PesTaggedMetadata) (keys : List String)
    (hk : ∀ key∈keys, key∈used) (sol : String → Option Bool) :
    pesTaggedRun (pesTaggedFresh C covers (pesFreshAuxLabels used candidates) initial) keys sol =
      pesTaggedRun initial keys sol := by
  apply current_pes_tagged_run_metadata_congr
  intro key hkey
  exact current_pes_tagged_fresh_reserved_frame C covers used candidates initial key (hk key hkey)

theorem current_pes_tagged_count_step (metadata : String → Option (Sum PesTaggedMetadata PesCallerCountMetadata))
    (sol : String → Option Bool) (key : String) (value : PesCallerCountMetadata)
    (hm : metadata key=some (.inr value)) (ht : value.tag=1) :
    pesTaggedStep (pesTaggedLift metadata) sol key=pesAvailableCountStep metadata sol key := by
  have he : (⟨value.literals,1,value.counts⟩ : PesCallerCountMetadata)=value := by
    cases value
    simp_all
  simp only [pesTaggedStep,pesTaggedLift,hm,Option.map_some,pesTaggedStored,pesTaggedCount,
    pesTaggedAvailableValue,ht,Nat.cast_one,Int.reduceEq,↓reduceIte,he,pesAvailableCountStep]
  cases pesAvailableCountValue value sol <;> rfl

theorem current_pes_tagged_count_run (metadata : String → Option (Sum PesTaggedMetadata PesCallerCountMetadata))
    (keys : List String) (sol : String → Option Bool)
    (h : ∀ key∈keys, ∃ value, metadata key=some (.inr value) ∧ value.tag=1) :
    pesTaggedRun (pesTaggedLift metadata) keys sol=pesAvailableCountRun metadata keys sol := by
  induction keys generalizing sol with
  | nil => rfl
  | cons key rest ih =>
    obtain ⟨value,hm,ht⟩ := h key (by simp)
    simp only [pesTaggedRun,pesAvailableCountRun,current_pes_tagged_count_step metadata sol key value hm ht]
    congr 1
    funext next
    exact ih next (fun v hv => h v (by simp [hv]))

theorem current_pes_tagged_fresh_count_run {n : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) (hw : ∀ i, wires i∈used)
    (initial : String → Option PesTaggedMetadata) (sol : String → Option Bool)
    (hs : ∀ i, sol (wires i)=some (original (wires i))) :
    pesTaggedRun
      (pesTaggedFresh (List.ofFn (fun i => (flags i,wires i))) (pesProducerReturnedSet n)
        (pesFreshAuxLabels used candidates) initial)
      (List.ofFn (pesFreshAuxLabels used candidates)) sol =
      some (pesFreshOrderedSolution used candidates flags wires original sol) := by
  unfold pesTaggedFresh
  rw [current_pes_tagged_count_run]
  · exact current_pes_fresh_available_run_inputs used candidates flags wires original hw _ sol hs
  · intro key hk
    obtain ⟨j,rfl⟩ := List.mem_ofFn.mp hk
    exact ⟨⟨List.ofFn (fun i => (flags i,wires i)),1,pesProducerReturnedSet n j⟩,
      current_pes_fresh_metadata_allocated_lookup _ _ used candidates _ j,rfl⟩

theorem current_pes_tagged_fresh_prefix_append {n : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) (hw : ∀ i, wires i∈used)
    (initial : String → Option PesTaggedMetadata) (keys : List String)
    (hk : ∀ key∈keys, key∈used) (seed completed : String → Option Bool)
    (hp : pesTaggedRun initial keys seed=some completed)
    (hi : ∀ i, completed (wires i)=some (original (wires i))) :
    pesTaggedRun
      (pesTaggedFresh (List.ofFn (fun i => (flags i,wires i))) (pesProducerReturnedSet n)
        (pesFreshAuxLabels used candidates) initial)
      (keys++List.ofFn (pesFreshAuxLabels used candidates)) seed =
      some (pesFreshOrderedSolution used candidates flags wires original completed) := by
  rw [current_pes_tagged_run_append,current_pes_tagged_fresh_old_run _ _ used candidates initial keys hk seed,hp]
  exact current_pes_tagged_fresh_count_run used candidates flags wires original hw initial completed hi

-- A typed ordered dictionary records Python's overwrite/append distinction.
structure PesOrderedTaggedDictionary where
  keys : List String
  values : String → Option PesTaggedMetadata

def pesOrderedTaggedInsert (state : PesOrderedTaggedDictionary) (key : String)
    (value : PesTaggedMetadata) : PesOrderedTaggedDictionary :=
  ⟨if key∈state.keys then state.keys else state.keys++[key],
    Function.update state.values key (some value)⟩

def pesOrderedTaggedInsertMany (state : PesOrderedTaggedDictionary)
    (entries : List (String × PesTaggedMetadata)) : PesOrderedTaggedDictionary :=
  entries.foldl (fun s entry => pesOrderedTaggedInsert s entry.1 entry.2) state

theorem current_pes_tagged_insert_overwrite_keys (state : PesOrderedTaggedDictionary)
    (key : String) (value : PesTaggedMetadata) (h : key∈state.keys) :
    (pesOrderedTaggedInsert state key value).keys=state.keys := by
  simp [pesOrderedTaggedInsert,h]

theorem current_pes_tagged_insert_fresh_keys (state : PesOrderedTaggedDictionary)
    (key : String) (value : PesTaggedMetadata) (h : key∉state.keys) :
    (pesOrderedTaggedInsert state key value).keys=state.keys++[key] := by
  simp [pesOrderedTaggedInsert,h]

theorem current_pes_tagged_insert_lookup (state : PesOrderedTaggedDictionary)
    (key : String) (value : PesTaggedMetadata) :
    (pesOrderedTaggedInsert state key value).values key=some value := by
  simp [pesOrderedTaggedInsert]

theorem current_pes_tagged_insert_frame (state : PesOrderedTaggedDictionary)
    (key other : String) (value : PesTaggedMetadata) (h : other≠key) :
    (pesOrderedTaggedInsert state key value).values other=state.values other := by
  simp [pesOrderedTaggedInsert,h]

theorem current_pes_tagged_insert_many_keys (state : PesOrderedTaggedDictionary)
    (entries : List (String × PesTaggedMetadata)) (hn : (entries.map Prod.fst).Nodup)
    (hd : ∀ key∈entries.map Prod.fst, key∉state.keys) :
    (pesOrderedTaggedInsertMany state entries).keys=state.keys++entries.map Prod.fst := by
  induction entries generalizing state with
  | nil => simp [pesOrderedTaggedInsertMany]
  | cons entry rest ih =>
    have he : entry.1∉state.keys := hd entry.1 (by simp)
    have hr : (rest.map Prod.fst).Nodup := (List.nodup_cons.mp hn).2
    have hd' : ∀ key∈rest.map Prod.fst, key∉(pesOrderedTaggedInsert state entry.1 entry.2).keys := by
      intro key hk
      rw [current_pes_tagged_insert_fresh_keys state entry.1 entry.2 he]
      have hne : key≠entry.1 := by
        intro h
        exact (List.nodup_cons.mp hn).1 (h ▸ hk)
      simp [hd key (by simp [hk]),hne]
    simp only [pesOrderedTaggedInsertMany,List.foldl_cons]
    change (pesOrderedTaggedInsertMany (pesOrderedTaggedInsert state entry.1 entry.2) rest).keys=_
    rw [ih _ hr hd',current_pes_tagged_insert_fresh_keys state entry.1 entry.2 he]
    simp

theorem current_pes_tagged_lift_update
    (metadata : String → Option (Sum PesTaggedMetadata PesCallerCountMetadata))
    (key : String) (value : PesCallerCountMetadata) :
    pesTaggedLift (Function.update metadata key (some (.inr value))) =
      Function.update (pesTaggedLift metadata) key (some (pesTaggedCount value)) := by
  funext other
  by_cases h : other=key
  · subst other; simp [pesTaggedLift,pesTaggedStored]
  · simp [pesTaggedLift,pesTaggedStored,h]

theorem current_pes_tagged_insert_many_values (state : PesOrderedTaggedDictionary)
    (entries : List (String × PesTaggedMetadata)) :
    (pesOrderedTaggedInsertMany state entries).values =
      entries.foldl (fun (values : String → Option PesTaggedMetadata) entry => Function.update values entry.1 (some entry.2)) state.values := by
  induction entries generalizing state with
  | nil => rfl
  | cons entry rest ih =>
    unfold pesOrderedTaggedInsertMany
    rw [List.foldl_cons]
    change (pesOrderedTaggedInsertMany (pesOrderedTaggedInsert state entry.1 entry.2) rest).values=_
    rw [ih]
    rfl

def pesTaggedCountEntries {m : Nat} (C : List (Bool × String))
    (covers : Fin m → Finset Nat) (names : Fin m → String) : List (String × PesTaggedMetadata) :=
  List.ofFn (fun j => (names j,pesTaggedCount ⟨C,1,covers j⟩))

theorem current_pes_tagged_count_entries_keys {m : Nat} (C : List (Bool × String))
    (covers : Fin m → Finset Nat) (names : Fin m → String) :
    (pesTaggedCountEntries C covers names).map Prod.fst=List.ofFn names := by
  simp [pesTaggedCountEntries,List.map_ofFn,Function.comp_def]

theorem current_pes_tagged_allocated_insert_keys {m : Nat} (C : List (Bool × String))
    (covers : Fin m → Finset Nat) (used : List String) (candidates : Fin m → String)
    (state : PesOrderedTaggedDictionary) (h : ∀ key∈state.keys, key∈used) :
    (pesOrderedTaggedInsertMany state
      (pesTaggedCountEntries C covers (pesFreshAuxLabels used candidates))).keys =
      state.keys++List.ofFn (pesFreshAuxLabels used candidates) := by
  rw [current_pes_tagged_insert_many_keys]
  · rw [current_pes_tagged_count_entries_keys]
  · rw [current_pes_tagged_count_entries_keys]
    exact List.nodup_ofFn_ofInjective (current_pes_fresh_aux_injective used candidates)
  · rw [current_pes_tagged_count_entries_keys]
    intro key hk hp
    obtain ⟨j,rfl⟩ := List.mem_ofFn.mp hk
    exact current_pes_fresh_aux_disjoint used candidates j (h _ hp)

theorem current_pes_tagged_count_entries_values {m : Nat} (C : List (Bool × String))
    (covers : Fin m → Finset Nat) (names : Fin m → String)
    (initial : String → Option PesTaggedMetadata) :
    (pesTaggedCountEntries C covers names).foldl
      (fun (values : String → Option PesTaggedMetadata) entry => Function.update values entry.1 (some entry.2)) initial =
      pesTaggedFresh C covers names initial := by
  unfold pesTaggedFresh pesFreshMetadata
  have hr : List.range m = List.ofFn (fun i : Fin m => i.val) := by
    simpa using current_pes_packet_range_ofFn m (fun i => i)
  rw [hr]
  unfold pesTaggedCountEntries
  simp only [List.ofFn_eq_map,List.foldl_map,pesFreshMetadataStep,Fin.isLt,↓reduceDIte]
  have hh : ∀ state (i : Fin m),
      pesTaggedLift (Function.update state (names i) (some (.inr ⟨C,1,covers i⟩))) =
      Function.update (pesTaggedLift state) (names i) (some (pesTaggedCount ⟨C,1,covers i⟩)) := by
    intro state i;exact current_pes_tagged_lift_update state (names i) ⟨C,1,covers i⟩
  have hf := List.foldl_hom pesTaggedLift
    (g₁ := fun state (i : Fin m) => Function.update state (names i) (some (.inr ⟨C,1,covers i⟩)))
    (g₂ := fun (state : String → Option PesTaggedMetadata) (i : Fin m) =>
      Function.update state (names i) (some (pesTaggedCount ⟨C,1,covers i⟩)))
    (l := List.finRange m) (init := fun key => (initial key).map Sum.inl)
    (fun state i => (hh state i).symm)
  simpa only [current_pes_tagged_lift_initial] using hf


theorem current_pes_tagged_allocated_insert_values {m : Nat} (C : List (Bool × String))
    (covers : Fin m → Finset Nat) (names : Fin m → String) (state : PesOrderedTaggedDictionary) :
    (pesOrderedTaggedInsertMany state (pesTaggedCountEntries C covers names)).values =
      pesTaggedFresh C covers names state.values := by
  rw [current_pes_tagged_insert_many_values,current_pes_tagged_count_entries_values]

theorem current_pes_tagged_ordered_dictionary_append {n : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) (hw : ∀ i, wires i∈used)
    (state : PesOrderedTaggedDictionary) (hk : ∀ key∈state.keys, key∈used)
    (seed completed : String → Option Bool)
    (hp : pesTaggedRun state.values state.keys seed=some completed)
    (hi : ∀ i, completed (wires i)=some (original (wires i))) :
    let updated := pesOrderedTaggedInsertMany state
      (pesTaggedCountEntries (List.ofFn (fun i => (flags i,wires i))) (pesProducerReturnedSet n)
        (pesFreshAuxLabels used candidates))
    pesTaggedRun updated.values updated.keys seed =
      some (pesFreshOrderedSolution used candidates flags wires original completed) := by
  dsimp only
  rw [current_pes_tagged_allocated_insert_keys _ _ used candidates state hk,
    current_pes_tagged_allocated_insert_values]
  exact current_pes_tagged_fresh_prefix_append used candidates flags wires original hw state.values state.keys hk seed completed hp hi

end CryptoQUBO
