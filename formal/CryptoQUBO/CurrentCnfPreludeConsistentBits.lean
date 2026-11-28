module
public import CryptoQUBO.CurrentCnfPreludeSourceExecution
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_prelude_nf_consistent_bits (state : PesTaggedCallerState)
    (seeds : List String) (call : PesTaggedCall) (h : PesTaggedReady state.dictionary seeds state.used)
    (sol : String → Option Bool)
    (hc : PesTaggedConsistent (pesLiteralCallerStep state (.nf call)).dictionary.values
      (pesLiteralCallerStep state (.nf call)).dictionary.keys sol) :
    ∀ j,(sol (pesFreshAuxLabels state.used call.candidates j)).getD false=
      decide (population call.arity (fun i => Bool.xor ((sol (call.wires i)).getD false) (call.flags i))∈
        pesProducerReturnedSet call.arity j) := by
  intro j
  let payload := pesTaggedCount ⟨List.ofFn (fun i => (call.flags i,call.wires i)),1,pesProducerReturnedSet call.arity j⟩
  have hk : pesFreshAuxLabels state.used call.candidates j∈
      (pesLiteralCallerStep state (.nf call)).dictionary.keys := by
    change _∈(pesOrderedTaggedInsertMany state.dictionary _).keys
    rw [current_pes_tagged_allocated_insert_keys _ _ _ _ _ h.keysReserved]
    exact List.mem_append_right _ (List.mem_ofFn.mpr ⟨j,rfl⟩)
  have hm : (pesLiteralCallerStep state (.nf call)).dictionary.values
      (pesFreshAuxLabels state.used call.candidates j)=some payload := by
    change (pesOrderedTaggedInsertMany state.dictionary _).values _=some payload
    rw [current_pes_tagged_allocated_insert_values]
    exact current_pes_tagged_fresh_lookup _ _ _ (current_pes_fresh_aux_injective _ _) _ j
  have hv := hc _ hk payload hm (Or.inr rfl)
  change sol (pesFreshAuxLabels state.used call.candidates j)=
    some (decide (pesCallerSignedCount (List.ofFn (fun i => (call.flags i,call.wires i)))
      (fun name => (sol name).getD false)∈pesProducerReturnedSet call.arity j)) at hv
  rw [hv]
  simp only [Option.getD_some,current_pes_reconstruction_count_population]

theorem current_cnf_prelude_recorded_consistent_bits (state : PesTaggedCallerState)
    (seeds : List String) (operations : List PesLiteralCallerOperation)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations) (sol : String → Option Bool)
    (hc : PesTaggedConsistent (pesLiteralCallerRun state operations).dictionary.values
      (pesLiteralCallerRun state operations).dictionary.keys sol) :
    ∀ entry∈pesLiteralRecordedNfCalls state operations,∀ j,
      (sol (pesFreshAuxLabels entry.1.used entry.2.candidates j)).getD false=
        decide (population entry.2.arity
          (fun i => Bool.xor ((sol (entry.2.wires i)).getD false) (entry.2.flags i))∈
          pesProducerReturnedSet entry.2.arity j) := by
  induction operations generalizing state with
  | nil => simp [pesLiteralRecordedNfCalls]
  | cons op rest ih =>
    have hn := current_pes_literal_step_ready state seeds op h ha.1
    have hcN := current_pes_literal_final_consistent_initial (pesLiteralCallerStep state op)
      seeds rest hn ha.2 sol hc
    intro entry he j
    cases op with
    | equality C limit candidate => exact ih _ hn ha.2 hc entry he j
    | nf call =>
      rcases List.mem_cons.mp he with rfl | he
      · exact current_cnf_prelude_nf_consistent_bits state seeds call h sol hcN j
      · exact ih _ hn ha.2 hc entry he j

end CryptoQUBO
