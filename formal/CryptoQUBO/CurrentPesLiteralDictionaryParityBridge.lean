module
-- Private uncompiled draft. Public dependency is the queued parity bridge.
public import CryptoQUBO.CurrentPesLiteralTraceParityBridge
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Reservation protects every existing dictionary lookup, including equality
-- entries, against both equality allocation and all NF auxiliary allocations.
theorem current_pes_literal_step_old_lookup (state : PesTaggedCallerState)
    (seeds : List String) (op : PesLiteralCallerOperation)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerAvailable seeds state op) (key : String) (hk : key∈state.used) :
    (pesLiteralCallerStep state op).dictionary.values key=state.dictionary.values key := by
  cases op with
  | equality C limit candidate =>
    apply current_pes_tagged_insert_frame
    intro he
    exact current_pes_fresh_unused state.used candidate (he ▸ hk)
  | nf call =>
    simpa [pesTaggedCallerRun,pesLiteralCallerStep] using
      current_pes_tagged_caller_run_old_lookup state seeds [call] h ⟨ha,True.intro⟩ key hk

theorem current_pes_literal_run_old_lookup (state : PesTaggedCallerState)
    (seeds : List String) (operations : List PesLiteralCallerOperation)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations)
    (key : String) (hk : key∈state.used) :
    (pesLiteralCallerRun state operations).dictionary.values key=state.dictionary.values key := by
  induction operations generalizing state with
  | nil => rfl
  | cons op rest ih =>
    change (pesLiteralCallerRun (pesLiteralCallerStep state op) rest).dictionary.values key=_
    rw [ih _ (current_pes_literal_step_ready state seeds op h ha.1) ha.2
      (current_pes_literal_step_used_mono state op key hk)]
    exact current_pes_literal_step_old_lookup state seeds op h ha.1 key hk

theorem current_pes_literal_step_keys_mono (state : PesTaggedCallerState)
    (seeds : List String) (op : PesLiteralCallerOperation)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerAvailable seeds state op) :
    ∀ key∈state.dictionary.keys, key∈(pesLiteralCallerStep state op).dictionary.keys := by
  cases op with
  | equality C limit candidate =>
    intro key hk
    have hf : pesFreshName state.used candidate∉state.dictionary.keys :=
      fun hm => current_pes_fresh_unused state.used candidate (h.keysReserved _ hm)
    change key∈(pesOrderedTaggedInsert state.dictionary _ _).keys
    rw [current_pes_tagged_insert_fresh_keys _ _ _ hf]
    exact List.mem_append.mpr (Or.inl hk)
  | nf call =>
    simpa [pesTaggedCallerRun,pesLiteralCallerStep] using
      current_pes_tagged_caller_run_keys_mono state seeds [call] h ⟨ha,True.intro⟩

theorem current_pes_literal_run_keys_mono (state : PesTaggedCallerState)
    (seeds : List String) (operations : List PesLiteralCallerOperation)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations) :
    ∀ key∈state.dictionary.keys, key∈(pesLiteralCallerRun state operations).dictionary.keys := by
  induction operations generalizing state with
  | nil => intro key hk;exact hk
  | cons op rest ih =>
    intro key hk
    exact ih (pesLiteralCallerStep state op)
      (current_pes_literal_step_ready state seeds op h ha.1) ha.2 key
      (current_pes_literal_step_keys_mono state seeds op h ha.1 key hk)

-- A consistent final dictionary restricts to the same metadata equations at
-- every earlier cursor; no assumption of consistent intermediate solutions.
theorem current_pes_literal_final_consistent_initial (state : PesTaggedCallerState)
    (seeds : List String) (operations : List PesLiteralCallerOperation)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations)
    (sol : String → Option Bool)
    (hc : PesTaggedConsistent (pesLiteralCallerRun state operations).dictionary.values
      (pesLiteralCallerRun state operations).dictionary.keys sol) :
    PesTaggedConsistent state.dictionary.values state.dictionary.keys sol := by
  intro key hk value hm hr
  apply hc key (current_pes_literal_run_keys_mono state seeds operations h ha key hk) value
  · rw [current_pes_literal_run_old_lookup state seeds operations h ha key (h.keysReserved key hk)]
    exact hm
  · exact hr

def PesLiteralEqualityPositive : PesLiteralCallerOperation → Prop
  | .equality _ limit _ => 1≤limit
  | .nf _ => True

theorem current_pes_literal_consistent_equality_step (state : PesTaggedCallerState)
    (seeds : List String) (C : List (Bool × String)) (limit : Nat) (candidate : String)
    (h : PesTaggedReady state.dictionary seeds state.used) (hl : 1≤limit)
    (sol : String → Option Bool)
    (hc : PesTaggedConsistent
      (pesLiteralCallerStep state (.equality C limit candidate)).dictionary.values
      (pesLiteralCallerStep state (.equality C limit candidate)).dictionary.keys sol) :
    PesLiteralEqualityRelation state (fun name => (sol name).getD false)
      (.equality C limit candidate) := by
  let name := pesFreshName state.used candidate
  have hf : name∉state.dictionary.keys :=
    fun hm => current_pes_fresh_unused state.used candidate (h.keysReserved _ hm)
  have hk : name∈(pesLiteralCallerStep state (.equality C limit candidate)).dictionary.keys := by
    change name∈(pesOrderedTaggedInsert state.dictionary name _).keys
    rw [current_pes_tagged_insert_fresh_keys _ _ _ hf]
    simp
  have hm : (pesLiteralCallerStep state (.equality C limit candidate)).dictionary.values name=
      some (pesSplitEqualityPayload C limit) := current_pes_tagged_insert_lookup _ _ _
  have hv := hc name hk (pesSplitEqualityPayload C limit) hm
    (by simp [pesTaggedRecognized,pesSplitEqualityPayload])
  rw [current_pes_split_payload_value C limit _ hl] at hv
  change (sol name).getD false=decide _
  rw [hv]
  rfl

theorem current_pes_literal_final_consistent_equality_trace (state : PesTaggedCallerState)
    (seeds : List String) (operations : List PesLiteralCallerOperation)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations)
    (hl : ∀ op∈operations, PesLiteralEqualityPositive op)
    (sol : String → Option Bool)
    (hc : PesTaggedConsistent (pesLiteralCallerRun state operations).dictionary.values
      (pesLiteralCallerRun state operations).dictionary.keys sol) :
    PesLiteralEqualityTrace (fun name => (sol name).getD false) state operations := by
  induction operations generalizing state with
  | nil => trivial
  | cons op rest ih =>
    have hn := current_pes_literal_step_ready state seeds op h ha.1
    have hnext : PesTaggedConsistent (pesLiteralCallerStep state op).dictionary.values
        (pesLiteralCallerStep state op).dictionary.keys sol :=
      current_pes_literal_final_consistent_initial (pesLiteralCallerStep state op) seeds rest hn ha.2 sol hc
    constructor
    · cases op with
      | equality C limit candidate =>
        exact current_pes_literal_consistent_equality_step state seeds C limit candidate h
          (hl _ (List.mem_cons_self)) sol hnext
      | nf call => trivial
    · exact ih _ hn ha.2 (fun op hop => hl op (List.mem_cons_of_mem _ hop)) hc

theorem current_pes_literal_parity_trace_equality_positive (limit : Nat)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    {state : PesTaggedCallerState} {C : List (Bool × String)}
    {operations : List PesLiteralCallerOperation}
    (trace : PesLiteralParityTrace limit eqCandidate nfCandidate state C operations)
    (hl : 1≤limit) : ∀ op∈operations, PesLiteralEqualityPositive op := by
  induction trace with
  | stop state C hstop =>
    intro op hop
    have he : op=.nf (pesLiteralNfCall C (nfCandidate C.length state.counter)) := by simpa using hop
    subst op
    trivial
  | split state C rest hloop tail ih =>
    intro op hop
    rcases List.mem_append.mp hop with head | rest
    · simp only [pesLiteralLoopPair,pesLiteralSplitPair,List.mem_cons,List.not_mem_nil,or_false] at head
      rcases head with rfl | rfl
      · exact hl
      · trivial
    · exact ih op rest

-- Exact original-row equivalence for the actual final reconstruction's total
-- Boolean reading. All equalities are now derived from dictionary consistency.
theorem current_pes_literal_reconstructed_parity_relation (limit : Nat)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    (seeds : List String) {state : PesTaggedCallerState} {C : List (Bool × String)}
    {operations : List PesLiteralCallerOperation}
    (trace : PesLiteralParityTrace limit eqCandidate nfCandidate state C operations)
    (hl : 1≤limit) (h : PesTaggedReady state.dictionary seeds state.used)
    (hi : ∀ p∈C, p.2∈pesTaggedAvailableNames state.dictionary.values state.dictionary.keys seeds)
    (sol : String → Option Bool)
    (hc : PesTaggedConsistent (pesLiteralCallerRun state operations).dictionary.values
      (pesLiteralCallerRun state operations).dictionary.keys sol) :
    (∀ op∈operations, PesLiteralNfRelation (fun name => (sol name).getD false) op) ↔
      pesCallerSignedCount C (fun name => (sol name).getD false)%2=1 := by
  apply current_pes_literal_parity_trace_original_relation limit eqCandidate nfCandidate trace
  exact current_pes_literal_final_consistent_equality_trace state seeds operations h
    (current_pes_parity_trace_available limit eqCandidate nfCandidate seeds trace h hi)
    (current_pes_literal_parity_trace_equality_positive limit eqCandidate nfCandidate trace hl) sol hc

-- The existing actual reconstruction theorem supplies the consistency premise;
-- this corollary attaches row equivalence to that very returned assignment.
theorem current_pes_literal_reconstruction_original_relation (limit : Nat)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    (seeds : List String) {state : PesTaggedCallerState} {C : List (Bool × String)}
    {operations : List PesLiteralCallerOperation}
    (trace : PesLiteralParityTrace limit eqCandidate nfCandidate state C operations)
    (hl : 1≤limit) (h : PesTaggedReady state.dictionary seeds state.used)
    (hi : ∀ p∈C, p.2∈pesTaggedAvailableNames state.dictionary.values state.dictionary.keys seeds)
    (sol : String → Option Bool) (hs : PesSolutionAvailable seeds sol) :
    let final := pesLiteralCallerRun state operations
    ∃ completed, pesTaggedRun final.dictionary.values final.dictionary.keys sol=some completed ∧
      PesTaggedConsistent final.dictionary.values final.dictionary.keys completed ∧
      (∀ name∈seeds, completed name=sol name) ∧
      PesSolutionAvailable
        (pesTaggedAvailableNames final.dictionary.values final.dictionary.keys seeds) completed ∧
      ((∀ op∈operations, PesLiteralNfRelation (fun name => (completed name).getD false) op) ↔
        pesCallerSignedCount C (fun name => (completed name).getD false)%2=1) := by
  obtain ⟨completed,hr,hc,hframe,ha⟩ :=
    (current_pes_parity_trace_complete_reconstruction limit eqCandidate nfCandidate seeds trace h hi sol hs).2
  exact ⟨completed,hr,hc,hframe,ha,
    current_pes_literal_reconstructed_parity_relation limit eqCandidate nfCandidate seeds trace hl h hi completed hc⟩

end CryptoQUBO
