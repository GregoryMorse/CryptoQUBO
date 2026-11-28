module
public import CryptoQUBO.CurrentPesNamedEmissionEvents
public import CryptoQUBO.CurrentPesLiteralOriginalRowEnergy
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def pesLiteralNfNamedEvents (entry : PesTaggedCallerState × PesTaggedCall) :
    List (PesNamedEmissionEvent String) :=
  pesNamedEmissionEvents (pesProducerActualCoefficients entry.2.arity)
    entry.2.flags entry.2.wires (pesFreshAuxLabels entry.1.used entry.2.candidates)

def pesLiteralNfNamedEmit (entry : PesTaggedCallerState × PesTaggedCall)
    (initial : PesNamedSparseState String) : PesNamedSparseState String :=
  pesNamedEmissionEventRun initial (pesLiteralNfNamedEvents entry)

def pesLiteralNamedSparseRun : PesTaggedCallerState → List PesLiteralCallerOperation →
    PesNamedSparseState String → PesNamedSparseState String
  | _,[],initial => initial
  | state,op::rest,initial =>
    let next := match op with
      | .equality _ _ _ => initial
      | .nf call => pesLiteralNfNamedEmit (state,call) initial
    pesLiteralNamedSparseRun (pesLiteralCallerStep state op) rest next

theorem current_pes_literal_named_sparse_recorded (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) (initial : PesNamedSparseState String) :
    pesLiteralNamedSparseRun state operations initial=
      (pesLiteralRecordedNfCalls state operations).foldl
        (fun sparse entry => pesLiteralNfNamedEmit entry sparse) initial := by
  induction operations generalizing state initial with
  | nil => rfl
  | cons op rest ih =>
    cases op <;> simp [pesLiteralNamedSparseRun,pesLiteralRecordedNfCalls,ih]

theorem current_pes_literal_joint_call_named_emit {N : Nat} (names : Fin N → String)
    (entry : PesTaggedCallerState × PesTaggedCall) (hp : 1≤entry.2.arity)
    (hw : ∀ i,∃ v,names v=entry.2.wires i)
    (ha : ∀ j,∃ v,names v=pesFreshAuxLabels entry.1.used entry.2.candidates j)
    (initial : PesNamedSparseState String) :
    pesNamedEmit names initial (pesJointNfTerms (pesLiteralJointCall names entry hp hw ha))=
      pesLiteralNfNamedEmit entry initial := by
  rcases entry with ⟨state,⟨arity,flags,wires,candidates⟩⟩
  cases arity with
  | zero => simp at hp
  | succ k =>
    have hw' : (fun i => names (Classical.choose (hw i)))=wires :=
      funext (fun i => Classical.choose_spec (hw i))
    have ha' : (fun j => names (Classical.choose (ha j)))=pesFreshAuxLabels state.used candidates :=
      funext (fun j => Classical.choose_spec (ha j))
    change pesNamedEmit names initial (pesEmissionTerms (pesProducerActualCoefficients (k+1))
      flags (fun i => Classical.choose (hw i)) (fun j => Classical.choose (ha j)))=_
    rw [←current_pes_named_emission_store_exact]
    change pesNamedEmissionEventRun initial
      (pesNamedEmissionEvents (pesProducerActualCoefficients (k+1)) flags
        (fun i => names (Classical.choose (hw i))) (fun j => names (Classical.choose (ha j))))=_
    rw [hw',ha']
    rfl

theorem current_pes_literal_joint_named_sparse_run (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) (seeds : List String)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations)
    (hp : PesLiteralOperationsPositive operations) (initial : PesNamedSparseState String) :
    pesJointNfRun (pesLiteralPhysicalInventoryNames state operations) initial
      (List.ofFn (pesLiteralJointCalls state operations seeds h ha hp))=
      pesLiteralNamedSparseRun state operations initial := by
  let names := pesLiteralPhysicalInventoryNames state operations
  let calls := pesLiteralJointCalls state operations seeds h ha hp
  let entries := pesLiteralRecordedNfCalls state operations
  have hm : (List.ofFn calls).map (fun call => fun sparse : PesNamedSparseState String =>
      pesNamedEmit names sparse (pesJointNfTerms call))=
      entries.map (fun entry => fun sparse => pesLiteralNfNamedEmit entry sparse) := by
    rw [List.map_ofFn]
    change List.ofFn (fun i => fun sparse : PesNamedSparseState String =>
      pesNamedEmit names sparse (pesJointNfTerms (calls i))) = _
    have he : (fun i => (fun sparse : PesNamedSparseState String =>
        pesNamedEmit names sparse (pesJointNfTerms (calls i))))=
        ((fun entry => fun sparse => pesLiteralNfNamedEmit entry sparse) ∘ entries.get) := by
      funext i sparse
      exact current_pes_literal_joint_call_named_emit _ _ _ _ _ sparse
    rw [he,←List.map_ofFn,List.ofFn_get]
  have hf := congrArg (fun fs : List (PesNamedSparseState String → PesNamedSparseState String) =>
    fs.foldl (fun sparse f => f sparse) initial) hm
  rw [current_pes_literal_named_sparse_recorded]
  exact (by simpa only [List.foldl_map, pesJointNfRun, names, calls, entries] using hf)

-- This cursor/store transition executes the literal operation list in order.
def pesLiteralNamedCallerStep (cursor : PesTaggedCallerState × PesNamedSparseState String)
    (op : PesLiteralCallerOperation) : PesTaggedCallerState × PesNamedSparseState String :=
  (pesLiteralCallerStep cursor.1 op,match op with
    | .equality _ _ _ => cursor.2
    | .nf call => pesLiteralNfNamedEmit (cursor.1,call) cursor.2)

def pesLiteralNamedCallerRun (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) (initial : PesNamedSparseState String) :
    PesTaggedCallerState × PesNamedSparseState String :=
  operations.foldl pesLiteralNamedCallerStep (state,initial)

theorem current_pes_literal_named_caller_run (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) (initial : PesNamedSparseState String) :
    pesLiteralNamedCallerRun state operations initial=
      (pesLiteralCallerRun state operations,pesLiteralNamedSparseRun state operations initial) := by
  induction operations generalizing state initial with
  | nil => rfl
  | cons op rest ih =>
    cases op <;> simpa only [pesLiteralNamedCallerRun,pesLiteralCallerRun,List.foldl_cons,
      pesLiteralNamedCallerStep,pesLiteralNamedSparseRun] using ih (pesLiteralCallerStep state _) _

theorem current_pes_literal_named_caller_counter (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) (initial : PesNamedSparseState String) :
    (pesLiteralNamedCallerRun state operations initial).1.counter=
      state.counter+(operations.map pesLiteralCallerCounterDelta).sum := by
  rw [current_pes_literal_named_caller_run]
  exact current_pes_literal_run_counter state operations

end CryptoQUBO
