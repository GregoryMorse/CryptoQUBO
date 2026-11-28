module
public import CryptoQUBO.CurrentIlpFunctionReady
public import CryptoQUBO.CurrentIlpNamedEmission
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def ilpFreshCallerStep {n m : Nat} (state : PesTaggedCallerState)
    (inputs : Fin n → String) (codes : Fin m → Nat) (candidates : Fin m → String) :
    PesTaggedCallerState :=
  ⟨ilpFunctionDictionary state.dictionary inputs codes (pesFreshAuxLabels state.used candidates),
    state.used++List.ofFn (pesFreshAuxLabels state.used candidates),state.counter+(m : Int)⟩

def ilpFreshSparseStep {n m : Nat} (state : PesTaggedCallerState) (inputs : Fin n → String)
    (q : Quadratic (n+m)) (candidates : Fin m → String) (initial : PesNamedSparseState String) :
    PesNamedSparseState String :=
  pesNamedEmissionEventRun initial (ilpSourceNamedEvents q inputs (pesFreshAuxLabels state.used candidates))

theorem current_ilp_fresh_step_fields {n m : Nat} (state : PesTaggedCallerState)
    (inputs : Fin n → String) (codes : Fin m → Nat) (candidates : Fin m → String) :
    (ilpFreshCallerStep state inputs codes candidates).counter=state.counter+(m : Int) ∧
    (ilpFreshCallerStep state inputs codes candidates).used=
      state.used++List.ofFn (pesFreshAuxLabels state.used candidates) := ⟨rfl,rfl⟩

theorem current_ilp_fresh_step_ready {n m : Nat} (state : PesTaggedCallerState)
    (seeds : List String) (inputs : Fin n → String) (codes : Fin m → Nat)
    (candidates : Fin m → String) (h : PesTaggedReady state.dictionary seeds state.used)
    (hi : ∀ i,inputs i∈pesTaggedAvailableNames state.dictionary.values state.dictionary.keys seeds) :
    PesTaggedReady (ilpFreshCallerStep state inputs codes candidates).dictionary seeds
      (ilpFreshCallerStep state inputs codes candidates).used :=
  current_ilp_function_dictionary_ready state.dictionary seeds state.used inputs codes candidates h hi

theorem current_ilp_fresh_step_frame {n m : Nat} (state : PesTaggedCallerState)
    (inputs : Fin n → String) (codes : Fin m → Nat) (candidates : Fin m → String)
    (name : String) (hn : name∈state.used) :
    (ilpFreshCallerStep state inputs codes candidates).dictionary.values name=state.dictionary.values name :=
  current_ilp_function_dictionary_frame state.dictionary inputs codes state.used candidates name hn

theorem current_ilp_fresh_step_store {n m : Nat} (state : PesTaggedCallerState)
    (inputs : Fin n → String) (q : Quadratic (n+m)) (candidates : Fin m → String)
    (initial : PesNamedSparseState String) (hi : ∀ i,inputs i∈state.used)
    (hc : cnfSparseCanonical initial.entries)
    (hs : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈state.used ∧ v∈state.used) :
    cnfSparseCanonical (ilpFreshSparseStep state inputs q candidates initial).entries ∧
    ∀ u v,((ilpFreshSparseStep state inputs q candidates initial).entries (u,v)).getD 0≠0 →
      u∈state.used++List.ofFn (pesFreshAuxLabels state.used candidates) ∧
      v∈state.used++List.ofFn (pesFreshAuxLabels state.used candidates) := by
  refine ⟨current_ilp_source_events_canonical q inputs _ initial hc,?_⟩
  apply current_ilp_source_events_support
  · intro i;exact List.mem_append.mpr (Or.inl (hi i))
  · intro j;exact List.mem_append.mpr (Or.inr (List.mem_ofFn.mpr ⟨j,rfl⟩))
  · intro u v hn
    obtain ⟨hu,hv⟩ := hs u v hn
    exact ⟨List.mem_append.mpr (Or.inl hu),List.mem_append.mpr (Or.inl hv)⟩

end CryptoQUBO
