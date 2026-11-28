module
public import CryptoQUBO.CurrentCnfPreludeDictionaryValid
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def ilpFunctionEntries {n m : Nat} (inputs : Fin n → String) (codes : Fin m → Nat)
    (names : Fin m → String) : List (String × PesTaggedMetadata) :=
  List.ofFn (fun j => (names j,cnfTaggedFunctionValue (List.ofFn inputs) (codes j)))

def ilpFunctionDictionary {n m : Nat} (dictionary : PesOrderedTaggedDictionary)
    (inputs : Fin n → String) (codes : Fin m → Nat) (names : Fin m → String) :
    PesOrderedTaggedDictionary :=
  pesOrderedTaggedInsertMany dictionary (ilpFunctionEntries inputs codes names)

theorem current_ilp_insert_many_frame (dictionary : PesOrderedTaggedDictionary)
    (entries : List (String × PesTaggedMetadata)) (key : String)
    (h : key∉entries.map Prod.fst) :
    (pesOrderedTaggedInsertMany dictionary entries).values key=dictionary.values key := by
  induction entries generalizing dictionary with
  | nil => rfl
  | cons entry rest ih =>
    have hn : key≠entry.1 := by intro he;exact h (by simp [he])
    have hr : key∉rest.map Prod.fst := by intro hm;exact h (by simp [hm])
    change (pesOrderedTaggedInsertMany (pesOrderedTaggedInsert dictionary entry.1 entry.2) rest).values key=_
    rw [ih _ hr,current_pes_tagged_insert_frame dictionary entry.1 key entry.2 hn]

theorem current_ilp_insert_many_lookup (dictionary : PesOrderedTaggedDictionary)
    (entries : List (String × PesTaggedMetadata)) (hn : (entries.map Prod.fst).Nodup)
    (entry : String × PesTaggedMetadata) (he : entry∈entries) :
    (pesOrderedTaggedInsertMany dictionary entries).values entry.1=some entry.2 := by
  induction entries generalizing dictionary with
  | nil => simp at he
  | cons first rest ih =>
    have hh := List.nodup_cons.mp hn
    change (pesOrderedTaggedInsertMany (pesOrderedTaggedInsert dictionary first.1 first.2) rest).values entry.1=_
    rcases List.mem_cons.mp he with he | he
    · subst entry
      rw [current_ilp_insert_many_frame _ rest first.1 hh.1,current_pes_tagged_insert_lookup]
    · exact ih _ hh.2 he

theorem current_ilp_function_entries_keys {n m : Nat} (inputs : Fin n → String)
    (codes : Fin m → Nat) (names : Fin m → String) :
    (ilpFunctionEntries inputs codes names).map Prod.fst=List.ofFn names := by
  simp [ilpFunctionEntries,List.map_ofFn,Function.comp_def]

theorem current_ilp_function_dictionary_lookup {n m : Nat} (dictionary : PesOrderedTaggedDictionary)
    (inputs : Fin n → String) (codes : Fin m → Nat) (names : Fin m → String)
    (hn : Function.Injective names) (j : Fin m) :
    (ilpFunctionDictionary dictionary inputs codes names).values (names j)=
      some (cnfTaggedFunctionValue (List.ofFn inputs) (codes j)) := by
  refine current_ilp_insert_many_lookup dictionary (ilpFunctionEntries inputs codes names)
    ?_ (names j,cnfTaggedFunctionValue (List.ofFn inputs) (codes j)) ?_
  · rw [current_ilp_function_entries_keys]
    exact List.nodup_ofFn_ofInjective hn
  · exact List.mem_ofFn.mpr ⟨j,rfl⟩

theorem current_ilp_function_dictionary_keys {n m : Nat} (dictionary : PesOrderedTaggedDictionary)
    (inputs : Fin n → String) (codes : Fin m → Nat) (used : List String)
    (candidates : Fin m → String) (hk : ∀ key∈dictionary.keys,key∈used) :
    (ilpFunctionDictionary dictionary inputs codes (pesFreshAuxLabels used candidates)).keys=
      dictionary.keys++List.ofFn (pesFreshAuxLabels used candidates) := by
  unfold ilpFunctionDictionary
  rw [current_pes_tagged_insert_many_keys]
  · rw [current_ilp_function_entries_keys]
  · rw [current_ilp_function_entries_keys]
    exact List.nodup_ofFn_ofInjective (current_pes_fresh_aux_injective used candidates)
  · rw [current_ilp_function_entries_keys]
    intro key hm hkey
    obtain ⟨j,rfl⟩ := List.mem_ofFn.mp hm
    exact current_pes_fresh_aux_disjoint used candidates j (hk _ hkey)

theorem current_ilp_function_dictionary_frame {n m : Nat} (dictionary : PesOrderedTaggedDictionary)
    (inputs : Fin n → String) (codes : Fin m → Nat) (used : List String)
    (candidates : Fin m → String) (key : String) (hk : key∈used) :
    (ilpFunctionDictionary dictionary inputs codes (pesFreshAuxLabels used candidates)).values key=
      dictionary.values key := by
  apply current_ilp_insert_many_frame
  rw [current_ilp_function_entries_keys]
  intro hm
  obtain ⟨j,he⟩ := List.mem_ofFn.mp hm
  exact current_pes_fresh_aux_disjoint used candidates j (he ▸ hk)

theorem current_ilp_function_dictionary_valid {n m : Nat} (dictionary : PesOrderedTaggedDictionary)
    (inputs : Fin n → String) (codes : Fin m → Nat) (names : Fin m → String)
    (h : cnfPreludeDictionaryValid dictionary) :
    cnfPreludeDictionaryValid (ilpFunctionDictionary dictionary inputs codes names) := by
  apply current_cnf_prelude_dictionary_insert_many dictionary h
  intro entry he
  obtain ⟨j,rfl⟩ := List.mem_ofFn.mp he
  exact Or.inl rfl

end CryptoQUBO
