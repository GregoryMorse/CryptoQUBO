module
public import CryptoQUBO.CurrentIlpFunctionJointWitness
public import CryptoQUBO.CurrentCnfPreludeIncomingState
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def MixedPreludeOperation : Type :=
  Sum PesLiteralCallerOperation (Σ n : Nat,Σ m : Nat,
    (Fin n → String) × (Fin m → Nat) × (Fin m → String) × Quadratic (n+m))

def mixedPreludeCallerStep (state : PesTaggedCallerState) : MixedPreludeOperation → PesTaggedCallerState
  | .inl op => pesLiteralCallerStep state op
  | .inr ⟨_,_,inputs,codes,candidates,_⟩ => ilpFreshCallerStep state inputs codes candidates

def mixedPreludeNumericMapStep (base : Nat) (state : PesTaggedCallerState)
    (vm : Nat → Option String) : MixedPreludeOperation → Nat → Option String
  | .inl op => cnfPreludeNumericMapStep base state vm op
  | .inr _ => vm

def mixedPreludeSparseStep (state : PesTaggedCallerState) (initial : PesNamedSparseState String) :
    MixedPreludeOperation → PesNamedSparseState String
  | .inl (.equality _ _ _) => initial
  | .inl (.nf call) => pesLiteralNfNamedEmit (state,call) initial
  | .inr ⟨_,_,inputs,_,candidates,q⟩ => ilpFreshSparseStep state inputs q candidates initial

def mixedPreludeCounterDelta : MixedPreludeOperation → Int
  | .inl op => pesLiteralCallerCounterDelta op
  | .inr ⟨_,m,_⟩ => (m : Int)

def MixedPreludeAvailable (seeds : List String) (state : PesTaggedCallerState) :
    MixedPreludeOperation → Prop
  | .inl op => PesLiteralCallerAvailable seeds state op
  | .inr ⟨_,_,inputs,_,_,_⟩ =>
      ∀ i,inputs i∈pesTaggedAvailableNames state.dictionary.values state.dictionary.keys seeds

theorem current_mixed_prelude_step_counter (state : PesTaggedCallerState) (op : MixedPreludeOperation) :
    (mixedPreludeCallerStep state op).counter=state.counter+mixedPreludeCounterDelta op := by
  rcases op with op | ⟨n,m,inputs,codes,candidates,q⟩
  · exact current_pes_literal_step_counter state op
  · rfl

theorem current_mixed_prelude_step_counter_mono (state : PesTaggedCallerState) (op : MixedPreludeOperation) :
    state.counter≤(mixedPreludeCallerStep state op).counter := by
  rcases op with op | ⟨n,m,inputs,codes,candidates,q⟩
  · exact current_cnf_prelude_counter_mono state op
  · change state.counter≤state.counter+(m : Int)
    omega

theorem current_mixed_prelude_step_used_mono (state : PesTaggedCallerState) (op : MixedPreludeOperation) :
    ∀ name∈state.used,name∈(mixedPreludeCallerStep state op).used := by
  rcases op with op | ⟨n,m,inputs,codes,candidates,q⟩
  · exact current_pes_literal_step_used_mono state op
  · intro name hn
    exact List.mem_append_left _ hn

theorem current_mixed_prelude_step_ready (state : PesTaggedCallerState) (seeds : List String)
    (op : MixedPreludeOperation) (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : MixedPreludeAvailable seeds state op) :
    PesTaggedReady (mixedPreludeCallerStep state op).dictionary seeds (mixedPreludeCallerStep state op).used := by
  rcases op with op | ⟨n,m,inputs,codes,candidates,q⟩
  · exact current_pes_literal_step_ready state seeds op h ha
  · exact current_ilp_fresh_step_ready state seeds inputs codes candidates h ha

theorem current_mixed_prelude_step_valid (state : PesTaggedCallerState) (op : MixedPreludeOperation)
    (h : cnfPreludeDictionaryValid state.dictionary) :
    cnfPreludeDictionaryValid (mixedPreludeCallerStep state op).dictionary := by
  rcases op with op | ⟨n,m,inputs,codes,candidates,q⟩
  · exact current_cnf_prelude_dictionary_step state op h
  · exact current_ilp_function_dictionary_valid state.dictionary inputs codes _ h

theorem current_mixed_prelude_step_frame (state : PesTaggedCallerState) (op : MixedPreludeOperation)
    (name : String) (hn : name∈state.used) :
    (mixedPreludeCallerStep state op).dictionary.values name=state.dictionary.values name := by
  rcases op with op | ⟨n,m,inputs,codes,candidates,q⟩
  · cases op with
    | equality C limit candidate =>
      apply current_pes_tagged_insert_frame
      intro he
      exact current_pes_fresh_unused state.used candidate (he ▸ hn)
    | nf call =>
      have hv := current_pes_tagged_allocated_insert_values
        (List.ofFn (fun i => (call.flags i,call.wires i))) (pesProducerReturnedSet call.arity)
        (pesFreshAuxLabels state.used call.candidates) state.dictionary
      change (pesTaggedFreshDictionary state.dictionary state.used call.candidates call.flags call.wires).values name=_
      unfold pesTaggedFreshDictionary
      rw [hv]
      exact current_pes_tagged_fresh_reserved_frame _ _ state.used call.candidates
        state.dictionary.values name hn
  · exact current_ilp_fresh_step_frame state inputs codes candidates name hn

end CryptoQUBO
