module
public import CryptoQUBO.CurrentPesParityLoop
public import CryptoQUBO.CurrentPesJointCallerEnergy
public import Mathlib.Data.Finset.Sort
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Draft outside the public root. Record each NF call with the actual state at
-- its invocation, retaining equality allocations and the source traversal order.
def pesLiteralRecordedNfCalls : PesTaggedCallerState → List PesLiteralCallerOperation →
    List (PesTaggedCallerState × PesTaggedCall)
  | _,[] => []
  | state,op::rest =>
    let tail := pesLiteralRecordedNfCalls (pesLiteralCallerStep state op) rest
    match op with
    | .equality _ _ _ => tail
    | .nf call => (state,call)::tail

-- No externally supplied name inventory: every wire and newly allocated NF
-- auxiliary is in the final used-name registry of the literal caller itself.
theorem current_pes_literal_recorded_nf_reserved (seeds : List String)
    (state : PesTaggedCallerState) (operations : List PesLiteralCallerOperation) :
    PesTaggedReady state.dictionary seeds state.used →
    PesLiteralCallerOperationsAvailable seeds state operations →
    ∀ entry∈pesLiteralRecordedNfCalls state operations,
      (∀ i, entry.2.wires i∈(pesLiteralCallerRun state operations).used) ∧
      (∀ j, pesFreshAuxLabels entry.1.used entry.2.candidates j∈
        (pesLiteralCallerRun state operations).used) := by
  induction operations generalizing state with
  | nil =>
    intro h ha entry hc
    simp only [pesLiteralRecordedNfCalls,List.not_mem_nil] at hc
  | cons op rest ih =>
    intro h ha entry hc
    have nextReady := current_pes_literal_step_ready state seeds op h ha.1
    have tail := ih (pesLiteralCallerStep state op) nextReady ha.2
    cases op with
    | equality C limit candidate =>
      exact tail entry hc
    | nf call =>
      change entry∈(state,call)::pesLiteralRecordedNfCalls
        (pesLiteralCallerStep state (.nf call)) rest at hc
      rcases List.mem_cons.mp hc with rfl | hc
      · constructor
        · intro i
          apply current_pes_literal_run_used_mono (pesLiteralCallerStep state (.nf call)) rest
          exact current_pes_literal_step_used_mono state (.nf call) _
            (current_pes_tagged_ready_inputs_reserved state seeds h call ha.1 i)
        · intro j
          apply current_pes_literal_run_used_mono (pesLiteralCallerStep state (.nf call)) rest
          change pesFreshAuxLabels state.used call.candidates j∈
            state.used++List.ofFn (pesFreshAuxLabels state.used call.candidates)
          exact List.mem_append_right _ (List.mem_ofFn.mpr ⟨j,rfl⟩)
      · exact tail entry hc

def pesLiteralPhysicalInventory (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) : Finset String :=
  (pesLiteralCallerRun state operations).used.toFinset

noncomputable def pesLiteralPhysicalInventoryNames (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) :
    Fin (pesLiteralPhysicalInventory state operations).card ↪o String :=
  (pesLiteralPhysicalInventory state operations).orderEmbOfFin rfl

theorem current_pes_literal_inventory_covers (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) (name : String)
    (hn : name∈(pesLiteralCallerRun state operations).used) :
    ∃ i, pesLiteralPhysicalInventoryNames state operations i=name := by
  have hm : name∈pesLiteralPhysicalInventory state operations := by
    simpa only [pesLiteralPhysicalInventory,List.mem_toFinset] using hn
  have hr : name∈Set.range (pesLiteralPhysicalInventoryNames state operations) := by
    simpa only [pesLiteralPhysicalInventoryNames,Finset.range_orderEmbOfFin,Finset.mem_coe] using hm
  exact hr

-- This discharges the finite-ordered-name representation premise for every
-- extracted call. It does not yet prove heap codecs or the whole sparse run.
theorem current_pes_literal_recorded_nf_inventory (seeds : List String)
    (state : PesTaggedCallerState) (operations : List PesLiteralCallerOperation)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations)
    (entry : PesTaggedCallerState × PesTaggedCall)
    (hc : entry∈pesLiteralRecordedNfCalls state operations) :
    (∀ i, ∃ v, pesLiteralPhysicalInventoryNames state operations v=entry.2.wires i) ∧
    (∀ j, ∃ v, pesLiteralPhysicalInventoryNames state operations v=
      pesFreshAuxLabels entry.1.used entry.2.candidates j) := by
  have bounds := current_pes_literal_recorded_nf_reserved seeds state operations h ha entry hc
  exact ⟨fun i => current_pes_literal_inventory_covers state operations _ (bounds.1 i),
    fun j => current_pes_literal_inventory_covers state operations _ (bounds.2 j)⟩

def PesLiteralOperationsPositive (operations : List PesLiteralCallerOperation) : Prop :=
  ∀ op∈operations, match op with
    | .equality _ _ _ => True
    | .nf call => 1≤call.arity

-- A nonempty source XOR row remains nonempty after each split: its residual
-- contains the equality literal. This derives the actual NF producer domain.
theorem current_pes_literal_parity_trace_positive (limit : Nat)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    {state : PesTaggedCallerState} {C : List (Bool × String)}
    {operations : List PesLiteralCallerOperation}
    (trace : PesLiteralParityTrace limit eqCandidate nfCandidate state C operations) :
    1≤C.length → PesLiteralOperationsPositive operations := by
  induction trace with
  | stop state C hstop =>
    intro hn op hop
    have he : op=.nf (pesLiteralNfCall C (nfCandidate C.length state.counter)) :=
      List.mem_singleton.mp hop
    subst op
    exact hn
  | split state C rest hloop tail ih =>
    intro hn op hop
    rcases List.mem_append.mp hop with head | rest
    · simp only [pesLiteralLoopPair,pesLiteralSplitPair,List.mem_cons,List.not_mem_nil,or_false] at head
      rcases head with rfl | rfl
      · trivial
      · change 1≤(C.take (limit-1)).length+1
        omega
    · apply ih _ op rest
      simp [pesLiteralLoopResidual]

theorem current_pes_literal_recorded_nf_positive (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) :
    PesLiteralOperationsPositive operations →
    ∀ entry∈pesLiteralRecordedNfCalls state operations, 1≤entry.2.arity := by
  induction operations generalizing state with
  | nil =>
    intro h entry hc
    simp only [pesLiteralRecordedNfCalls,List.not_mem_nil] at hc
  | cons op rest ih =>
    intro h entry hc
    have hr : PesLiteralOperationsPositive rest :=
      fun next hn => h next (List.mem_cons_of_mem _ hn)
    cases op with
    | equality C limit candidate => exact ih _ hr entry hc
    | nf call =>
      change entry∈(state,call)::pesLiteralRecordedNfCalls
        (pesLiteralCallerStep state (.nf call)) rest at hc
      rcases List.mem_cons.mp hc with rfl | hc
      · exact h (.nf call) (List.mem_cons_self)
      · exact ih _ hr entry hc

-- The representation conversion chooses indices only after caller-derived
-- coverage is established; the proof statements below retain exact labels.
noncomputable def pesLiteralJointCall {N : Nat} (names : Fin N → String)
    (entry : PesTaggedCallerState × PesTaggedCall) (hp : 1≤entry.2.arity)
    (hw : ∀ i, ∃ v, names v=entry.2.wires i)
    (ha : ∀ j, ∃ v, names v=pesFreshAuxLabels entry.1.used entry.2.candidates j) :
    PesJointNfCall N := by
  classical
  rcases entry with ⟨state,⟨arity,flags,wires,candidates⟩⟩
  cases arity with
  | zero => simp at hp
  | succ k => exact ⟨k,flags,fun i => Classical.choose (hw i),fun j => Classical.choose (ha j)⟩

theorem current_pes_literal_joint_call_arity {N : Nat} (names : Fin N → String)
    (entry : PesTaggedCallerState × PesTaggedCall) (hp : 1≤entry.2.arity)
    (hw : ∀ i, ∃ v, names v=entry.2.wires i)
    (ha : ∀ j, ∃ v, names v=pesFreshAuxLabels entry.1.used entry.2.candidates j) :
    (pesLiteralJointCall names entry hp hw ha).k+1=entry.2.arity := by
  rcases entry with ⟨state,⟨arity,flags,wires,candidates⟩⟩
  cases arity with
  | zero => simp at hp
  | succ k => rfl

theorem current_pes_literal_joint_call_relation {N : Nat} (names : Fin N → String)
    (entry : PesTaggedCallerState × PesTaggedCall) (hp : 1≤entry.2.arity)
    (hw : ∀ i, ∃ v, names v=entry.2.wires i)
    (ha : ∀ j, ∃ v, names v=pesFreshAuxLabels entry.1.used entry.2.candidates j)
    (x : String → Bool) :
    PesJointNfRelation names (pesLiteralJointCall names entry hp hw ha) x ↔
      population entry.2.arity (fun i => Bool.xor (x (entry.2.wires i)) (entry.2.flags i))%2=1 := by
  rcases entry with ⟨state,⟨arity,flags,wires,candidates⟩⟩
  cases arity with
  | zero => simp at hp
  | succ k =>
    have hi : ∀ i, names (Classical.choose (hw i))=wires i := fun i => Classical.choose_spec (hw i)
    change population (k+1) (fun i => Bool.xor (x (names (Classical.choose (hw i)))) (flags i))%2=1 ↔ _
    simp_rw [hi]

theorem current_pes_literal_joint_call_penalty {N : Nat} (names : Fin N → String)
    (entry : PesTaggedCallerState × PesTaggedCall) (hp : 1≤entry.2.arity)
    (hw : ∀ i, ∃ v, names v=entry.2.wires i)
    (ha : ∀ j, ∃ v, names v=pesFreshAuxLabels entry.1.used entry.2.candidates j)
    (x : String → Bool) :
    pesJointNfPenalty names (pesLiteralJointCall names entry hp hw ha) x=
      pesProducerActualEnergy entry.2.arity
        (population entry.2.arity (fun i => Bool.xor (x (entry.2.wires i)) (entry.2.flags i)))
        (fun j => x (pesFreshAuxLabels entry.1.used entry.2.candidates j)) := by
  rcases entry with ⟨state,⟨arity,flags,wires,candidates⟩⟩
  cases arity with
  | zero => simp at hp
  | succ k =>
    have hi : ∀ i, names (Classical.choose (hw i))=wires i := fun i => Classical.choose_spec (hw i)
    have hj : ∀ j, names (Classical.choose (ha j))=pesFreshAuxLabels state.used candidates j :=
      fun j => Classical.choose_spec (ha j)
    change pesProducerActualEnergy (k+1)
      (population (k+1) (fun i => Bool.xor (x (names (Classical.choose (hw i)))) (flags i)))
      (fun j => x (names (Classical.choose (ha j))))=_
    simp_rw [hi,hj]

end CryptoQUBO
