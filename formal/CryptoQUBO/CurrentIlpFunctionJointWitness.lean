module
public import CryptoQUBO.CurrentIlpFreshStep
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def ilpFunctionBits {n m : Nat} (codes : Fin m → Nat) (u : Assignment n) : Assignment m :=
  fun j => Nat.testBit (codes j) (cnfNaryTruthIndex n u)

def IlpFunctionProvider {n m : Nat} (q : Quadratic (n+m)) (codes : Fin m → Nat)
    (relation : Assignment n → Prop) : Prop :=
  (∀ u z,0≤q.eval (olderSynthesisJoin u z)) ∧
  (∀ u z,q.eval (olderSynthesisJoin u z)=0 → relation u) ∧
  (∀ u,relation u → q.eval (olderSynthesisJoin u (ilpFunctionBits codes u))=0)

theorem current_ilp_function_value {n : Nat} (inputs : Fin n → String) (code : Nat)
    (x : String → Bool) :
    pesTaggedValue (cnfTaggedFunctionValue (List.ofFn inputs) code) x=
      some (Nat.testBit code (cnfNaryTruthIndex n (x ∘ inputs))) := by
  rw [current_cnf_tagged_function_value (List.ofFn inputs,0,code) rfl]
  simp only [cnfNaryMetadataEval,↓reduceIte,current_cnf_nary_truth_named_index,
    Nat.testBit_eq_decide_div_mod_eq]

theorem current_ilp_function_dictionary_consistent {n m : Nat} (dictionary : PesOrderedTaggedDictionary)
    (used : List String) (inputs : Fin n → String) (codes : Fin m → Nat)
    (candidates : Fin m → String) (original : String → Bool)
    (hi : ∀ i,inputs i∈used) (hr : cnfPreludeTaggedReserved used dictionary.values)
    (hc : cnfPreludeTaggedConsistent dictionary.values original) :
    cnfPreludeTaggedConsistent
      (ilpFunctionDictionary dictionary inputs codes (pesFreshAuxLabels used candidates)).values
      (pesFreshNamedExtend used candidates original (ilpFunctionBits codes (original ∘ inputs))) := by
  let x := pesFreshNamedExtend used candidates original (ilpFunctionBits codes (original ∘ inputs))
  have hf : ∀ name∈used,x name=original name :=
    current_pes_fresh_named_extend_used used candidates original _
  have hp : x ∘ inputs=original ∘ inputs := funext (fun i => hf _ (hi i))
  have hold := current_cnf_prelude_tagged_consistency_frame used dictionary.values hr x original hf hc
  intro name value hv
  by_cases hn : name∈List.ofFn (pesFreshAuxLabels used candidates)
  · obtain ⟨j,rfl⟩ := List.mem_ofFn.mp hn
    have he := current_ilp_function_dictionary_lookup dictionary inputs codes _
      (current_pes_fresh_aux_injective used candidates) j
    rw [he] at hv
    cases hv
    rw [current_ilp_function_value,hp]
    exact congrArg some (current_pes_fresh_named_extend_aux used candidates original
      (ilpFunctionBits codes (original ∘ inputs)) j).symm
  · have he : (ilpFunctionDictionary dictionary inputs codes (pesFreshAuxLabels used candidates)).values name=
        dictionary.values name := by
      apply current_ilp_insert_many_frame
      rwa [current_ilp_function_entries_keys]
    exact hold name value (he ▸ hv)

theorem current_ilp_function_provider_lower {n m N : Nat} (names : Fin N ↪o String)
    (initial : PesNamedSparseState String) (q : Quadratic (n+m)) (codes : Fin m → Nat)
    (relation : Assignment n → Prop) (inputs : Fin n → String) (aux : Fin m → String)
    (hi : ∀ i,∃ v,names v=inputs i) (ha : ∀ j,∃ v,names v=aux j)
    (hp : IlpFunctionProvider q codes relation) (x : String → Bool) :
    pesNamedFiniteEnergy names initial x≤
      pesNamedFiniteEnergy names (pesNamedEmissionEventRun initial (ilpSourceNamedEvents q inputs aux)) x ∧
    (pesNamedFiniteEnergy names (pesNamedEmissionEventRun initial (ilpSourceNamedEvents q inputs aux)) x=
      pesNamedFiniteEnergy names initial x → relation (x ∘ inputs)) := by
  rw [current_ilp_source_named_events_energy names initial q inputs aux hi ha x]
  constructor
  · exact le_add_of_nonneg_right (hp.1 _ _)
  · intro he
    apply hp.2.1 (x ∘ inputs) (x ∘ aux)
    exact (add_left_cancel (a:=pesNamedFiniteEnergy names initial x) (he.trans (add_zero _).symm))

theorem current_ilp_function_joint_witness {n m N : Nat} (names : Fin N ↪o String)
    (state : PesTaggedCallerState) (inputs : Fin n → String) (codes : Fin m → Nat)
    (candidates : Fin m → String) (q : Quadratic (n+m)) (relation : Assignment n → Prop)
    (initial : PesNamedSparseState String) (original : String → Bool)
    (hi : ∀ i,inputs i∈state.used) (hic : ∀ i,∃ v,names v=inputs i)
    (hac : ∀ j,∃ v,names v=pesFreshAuxLabels state.used candidates j)
    (hs : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈state.used ∧ v∈state.used)
    (hr : cnfPreludeTaggedReserved state.used state.dictionary.values)
    (hc : cnfPreludeTaggedConsistent state.dictionary.values original)
    (hp : IlpFunctionProvider q codes relation) (hrel : relation (original ∘ inputs)) :
    ∃ x : String → Bool,(∀ name∈state.used,x name=original name) ∧
      cnfPreludeTaggedConsistent (ilpFreshCallerStep state inputs codes candidates).dictionary.values x ∧
      pesNamedFiniteEnergy names (ilpFreshSparseStep state inputs q candidates initial) x=
        pesNamedFiniteEnergy names initial original := by
  let bits := ilpFunctionBits codes (original ∘ inputs)
  let x := pesFreshNamedExtend state.used candidates original bits
  have hf : ∀ name∈state.used,x name=original name :=
    current_pes_fresh_named_extend_used state.used candidates original bits
  have hinput : (fun i => x (inputs i))=original ∘ inputs := funext (fun i => hf _ (hi i))
  have haux : (fun j => x (pesFreshAuxLabels state.used candidates j))=bits :=
    funext (fun j => current_pes_fresh_named_extend_aux state.used candidates original bits j)
  refine ⟨x,hf,current_ilp_function_dictionary_consistent state.dictionary state.used inputs codes candidates original hi hr hc,?_⟩
  rw [ilpFreshSparseStep,current_ilp_source_named_events_energy names initial q inputs _ hic hac x,
    hinput,haux,hp.2.2 _ hrel,add_zero]
  exact current_pes_named_initial_energy_frame _ initial state.used x original hs hf

end CryptoQUBO
