module
public import CryptoQUBO.CurrentIlpFunctionDictionary
public import CryptoQUBO.CurrentCnfPreludeDictionaryReserved
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_ilp_function_inputs_reserved {n : Nat} (dictionary : PesOrderedTaggedDictionary)
    (seeds used : List String) (inputs : Fin n → String) (h : PesTaggedReady dictionary seeds used)
    (hi : ∀ i,inputs i∈pesTaggedAvailableNames dictionary.values dictionary.keys seeds) :
    ∀ i,inputs i∈used := by
  intro i
  rcases List.mem_append.mp (current_pes_tagged_available_names_bound _ _ _ _ (hi i)) with hs | hk
  · exact h.seedsReserved _ hs
  · exact h.keysReserved _ hk

theorem current_ilp_function_dictionary_ready {n m : Nat} (dictionary : PesOrderedTaggedDictionary)
    (seeds used : List String) (inputs : Fin n → String) (codes : Fin m → Nat)
    (candidates : Fin m → String) (h : PesTaggedReady dictionary seeds used)
    (hi : ∀ i,inputs i∈pesTaggedAvailableNames dictionary.values dictionary.keys seeds) :
    PesTaggedReady (ilpFunctionDictionary dictionary inputs codes (pesFreshAuxLabels used candidates))
      seeds (used++List.ofFn (pesFreshAuxLabels used candidates)) := by
  let updated := ilpFunctionDictionary dictionary inputs codes (pesFreshAuxLabels used candidates)
  have hk : updated.keys=dictionary.keys++List.ofFn (pesFreshAuxLabels used candidates) :=
    current_ilp_function_dictionary_keys dictionary inputs codes used candidates h.keysReserved
  have hm : ∀ key∈dictionary.keys,updated.values key=dictionary.values key := by
    intro key hn
    exact current_ilp_function_dictionary_frame dictionary inputs codes used candidates key (h.keysReserved key hn)
  constructor
  · rw [hk,List.nodup_append]
    refine ⟨h.distinct,List.nodup_ofFn_ofInjective (current_pes_fresh_aux_injective used candidates),?_⟩
    intro key hkey other hf he
    obtain ⟨j,rfl⟩ := List.mem_ofFn.mp hf
    exact current_pes_fresh_aux_disjoint used candidates j (he ▸ h.keysReserved _ hkey)
  · intro name hn
    rw [hk]
    simp only [List.mem_append,not_or]
    refine ⟨h.seedDisjoint name hn,?_⟩
    intro hf
    obtain ⟨j,rfl⟩ := List.mem_ofFn.mp hf
    exact current_pes_fresh_aux_disjoint used candidates j (h.seedsReserved _ hn)
  · rw [hk,current_pes_tagged_order_append]
    constructor
    · exact (current_pes_tagged_order_metadata_congr updated.values dictionary.values dictionary.keys seeds hm).mpr h.ordered
    · rw [current_pes_tagged_available_names_congr updated.values dictionary.values dictionary.keys seeds hm]
      apply current_pes_tagged_fixed_dependencies_order
      intro key hkey
      obtain ⟨j,rfl⟩ := List.mem_ofFn.mp hkey
      refine ⟨cnfTaggedFunctionValue (List.ofFn inputs) (codes j),?_,?_⟩
      · exact current_ilp_function_dictionary_lookup dictionary inputs codes _
          (current_pes_fresh_aux_injective used candidates) j
      · intro name hn
        simp only [pesTaggedDependencies,cnfTaggedFunctionValue,Int.reduceEq,↓reduceIte] at hn
        obtain ⟨i,he⟩ := List.mem_ofFn.mp hn
        exact he ▸ hi i
  · intro name hn;exact List.mem_append.mpr (Or.inl (h.seedsReserved name hn))
  · intro key hn
    rw [hk] at hn
    rcases List.mem_append.mp hn with ho | hf
    · exact List.mem_append.mpr (Or.inl (h.keysReserved key ho))
    · exact List.mem_append.mpr (Or.inr hf)

theorem current_ilp_function_dictionary_reserved {n m : Nat} (dictionary : PesOrderedTaggedDictionary)
    (seeds used : List String) (inputs : Fin n → String) (codes : Fin m → Nat)
    (candidates : Fin m → String) (h : PesTaggedReady dictionary seeds used)
    (hv : cnfPreludeDictionaryValid dictionary)
    (hi : ∀ i,inputs i∈pesTaggedAvailableNames dictionary.values dictionary.keys seeds) :
    cnfPreludeTaggedReserved (used++List.ofFn (pesFreshAuxLabels used candidates))
      (ilpFunctionDictionary dictionary inputs codes (pesFreshAuxLabels used candidates)).values := by
  exact current_cnf_prelude_ready_reserved
    ⟨ilpFunctionDictionary dictionary inputs codes (pesFreshAuxLabels used candidates),
      used++List.ofFn (pesFreshAuxLabels used candidates),0⟩ seeds
    (current_ilp_function_dictionary_ready dictionary seeds used inputs codes candidates h hi)
    (current_ilp_function_dictionary_valid dictionary inputs codes _ hv)

end CryptoQUBO
