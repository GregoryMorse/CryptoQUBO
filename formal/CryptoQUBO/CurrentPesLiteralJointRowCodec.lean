module
public import CryptoQUBO.CurrentPesLiteralParityJointWitness
public import CryptoQUBO.CurrentPesParityProjection
public import CryptoQUBO.CurrentPesLiteralDictionaryParityBridge
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_pes_literal_joint_call_input_row {N : Nat} (names : Fin N → String)
    (entry : PesTaggedCallerState × PesTaggedCall) (hp : 1≤entry.2.arity)
    (hw : ∀ i, ∃ v, names v=entry.2.wires i)
    (ha : ∀ j, ∃ v, names v=pesFreshAuxLabels entry.1.used entry.2.candidates j) :
    pesJointInputRow names (pesLiteralJointCall names entry hp hw ha)=
      List.ofFn (fun i => (entry.2.flags i,entry.2.wires i)) := by
  rcases entry with ⟨state,⟨arity,flags,wires,candidates⟩⟩
  cases arity with
  | zero => simp at hp
  | succ k =>
    apply congrArg List.ofFn
    funext i
    exact congrArg (fun name => (flags i,name)) (Classical.choose_spec (hw i))

theorem current_pes_literal_recorded_input_rows (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) :
    (pesLiteralRecordedNfCalls state operations).map
      (fun entry => List.ofFn (fun i => (entry.2.flags i,entry.2.wires i)))=
      pesLiteralNfRows operations := by
  induction operations generalizing state with
  | nil => rfl
  | cons op rest ih =>
    cases op <;> simp [pesLiteralRecordedNfCalls,pesLiteralNfRows,ih]

theorem current_pes_literal_joint_calls_input_rows (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) (seeds : List String)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations)
    (hp : PesLiteralOperationsPositive operations) :
    List.ofFn (fun i => pesJointInputRow (pesLiteralPhysicalInventoryNames state operations)
      (pesLiteralJointCalls state operations seeds h ha hp i))=pesLiteralNfRows operations := by
  have he : (fun i => pesJointInputRow (pesLiteralPhysicalInventoryNames state operations)
      (pesLiteralJointCalls state operations seeds h ha hp i))=
      (fun i => List.ofFn (fun j =>
        (((pesLiteralRecordedNfCalls state operations).get i).2.flags j,
          ((pesLiteralRecordedNfCalls state operations).get i).2.wires j))) := by
    funext i
    exact current_pes_literal_joint_call_input_row _ _ _ _ _
  rw [he]
  change List.ofFn ((fun entry : PesTaggedCallerState × PesTaggedCall =>
    List.ofFn (fun j => (entry.2.flags j,entry.2.wires j))) ∘
      (pesLiteralRecordedNfCalls state operations).get)=_
  rw [←List.map_ofFn,List.ofFn_get,current_pes_literal_recorded_input_rows]

theorem current_pes_literal_nf_rows_relations (operations : List PesLiteralCallerOperation)
    (x : String → Bool) :
    (∀ row∈pesLiteralNfRows operations,pesCallerSignedCount row x%2=1) ↔
      ∀ op∈operations,PesLiteralNfRelation x op := by
  induction operations with
  | nil => simp [pesLiteralNfRows]
  | cons op rest ih =>
    cases op with
    | equality C limit candidate => simpa [pesLiteralNfRows,PesLiteralNfRelation] using ih
    | nf call =>
      have hc := current_pes_reconstruction_count_population call.flags call.wires x
      simpa [pesLiteralNfRows,PesLiteralNfRelation,hc] using and_congr Iff.rfl ih

theorem current_pes_literal_joint_calls_relations (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) (seeds : List String)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations)
    (hp : PesLiteralOperationsPositive operations) (x : String → Bool) :
    (∀ i,PesJointNfRelation (pesLiteralPhysicalInventoryNames state operations)
      (pesLiteralJointCalls state operations seeds h ha hp i) x) ↔
      ∀ op∈operations,PesLiteralNfRelation x op := by
  rw [current_pes_parity_trace_joint_relations _ _ _
    (current_pes_literal_joint_calls_input_rows state operations seeds h ha hp),
    current_pes_literal_nf_rows_relations]

-- This attaches the exact physical call codec to the existing dictionary proof.
-- No consistency of an arbitrary physical assignment is assumed in soundness.
theorem current_pes_literal_joint_reconstructed_original_relation (limit : Nat)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    (seeds : List String) {state : PesTaggedCallerState} {C : List (Bool × String)}
    {operations : List PesLiteralCallerOperation}
    (trace : PesLiteralParityTrace limit eqCandidate nfCandidate state C operations)
    (hl : 1≤limit) (h : PesTaggedReady state.dictionary seeds state.used)
    (hi : ∀ p∈C,p.2∈pesTaggedAvailableNames state.dictionary.values state.dictionary.keys seeds)
    (hp : PesLiteralOperationsPositive operations) (sol : String → Option Bool)
    (hc : PesTaggedConsistent (pesLiteralCallerRun state operations).dictionary.values
      (pesLiteralCallerRun state operations).dictionary.keys sol) :
    (∀ i,PesJointNfRelation (pesLiteralPhysicalInventoryNames state operations)
      (pesLiteralJointCalls state operations seeds h
        (current_pes_parity_trace_available limit eqCandidate nfCandidate seeds trace h hi) hp i)
      (fun name => (sol name).getD false)) ↔
      pesCallerSignedCount C (fun name => (sol name).getD false)%2=1 := by
  rw [current_pes_literal_joint_calls_relations]
  exact current_pes_literal_reconstructed_parity_relation limit eqCandidate nfCandidate
    seeds trace hl h hi sol hc

end CryptoQUBO
