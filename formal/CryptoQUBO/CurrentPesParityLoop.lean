module
public import CryptoQUBO.CurrentPesLiteralCallerTrace
public import CryptoQUBO.CurrentPesCallerSplit
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def pesLiteralLoopPair (state : PesTaggedCallerState) (C : List (Bool × String)) (limit : Nat)
    (eqCandidate : Int → String) (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String) :
    List PesLiteralCallerOperation :=
  pesLiteralSplitPair state C limit (eqCandidate state.counter)
    (nfCandidate ((C.take (limit-1)).length+1) (state.counter+1))

def pesLiteralLoopResidual (state : PesTaggedCallerState) (C : List (Bool × String))
    (limit : Nat) (eqCandidate : Int → String) : List (Bool × String) :=
  C.drop (limit-1)++[(false,pesFreshName state.used (eqCandidate state.counter))]

inductive PesLiteralParityTrace (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String) :
    PesTaggedCallerState → List (Bool × String) → List PesLiteralCallerOperation → Prop where
  | stop (state : PesTaggedCallerState) (C : List (Bool × String)) (h : C.length≤limit) :
    PesLiteralParityTrace limit eqCandidate nfCandidate state C
      [.nf (pesLiteralNfCall C (nfCandidate C.length state.counter))]
  | split (state : PesTaggedCallerState) (C : List (Bool × String))
      (rest : List PesLiteralCallerOperation) (h : limit<C.length)
      (tail : PesLiteralParityTrace limit eqCandidate nfCandidate
        (pesLiteralCallerRun state (pesLiteralLoopPair state C limit eqCandidate nfCandidate))
        (pesLiteralLoopResidual state C limit eqCandidate) rest) :
    PesLiteralParityTrace limit eqCandidate nfCandidate state C
      (pesLiteralLoopPair state C limit eqCandidate nfCandidate++rest)

theorem current_pes_parity_trace_exists (limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String) (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    (state : PesTaggedCallerState) (C : List (Bool × String)) :
    ∃ operations, PesLiteralParityTrace limit eqCandidate nfCandidate state C operations := by
  have build : ∀ n, ∀ state C, C.length=n →
      ∃ operations, PesLiteralParityTrace limit eqCandidate nfCandidate state C operations := by
    intro n
    induction n using Nat.strong_induction_on with
    | h n ih =>
      intro state C hn
      by_cases h : limit<C.length
      · let residual := pesLiteralLoopResidual state C limit eqCandidate
        have hd : residual.length<n := by
          simp only [residual,pesLiteralLoopResidual,List.length_append,List.length_drop,List.length_singleton]
          omega
        obtain ⟨rest,ht⟩ := ih residual.length hd
          (pesLiteralCallerRun state (pesLiteralLoopPair state C limit eqCandidate nfCandidate)) residual rfl
        exact ⟨_,PesLiteralParityTrace.split state C rest h ht⟩
      · exact ⟨_,PesLiteralParityTrace.stop state C (by omega)⟩
  exact build C.length state C rfl

theorem current_pes_literal_operations_available_append (seeds : List String)
    (state : PesTaggedCallerState) (first rest : List PesLiteralCallerOperation) :
    PesLiteralCallerOperationsAvailable seeds state (first++rest) ↔
      PesLiteralCallerOperationsAvailable seeds state first ∧
        PesLiteralCallerOperationsAvailable seeds (pesLiteralCallerRun state first) rest := by
  induction first generalizing state with
  | nil => simp [PesLiteralCallerOperationsAvailable,pesLiteralCallerRun]
  | cons op first ih =>
    simp only [List.cons_append,PesLiteralCallerOperationsAvailable,ih]
    change (_ ∧ _ ∧ _) ↔ (_ ∧ _) ∧ _
    exact and_assoc.symm

theorem current_pes_parity_trace_available (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    (seeds : List String) {state : PesTaggedCallerState} {C : List (Bool × String)}
    {operations : List PesLiteralCallerOperation}
    (trace : PesLiteralParityTrace limit eqCandidate nfCandidate state C operations) :
    PesTaggedReady state.dictionary seeds state.used →
    (∀ p∈C, p.2∈pesTaggedAvailableNames state.dictionary.values state.dictionary.keys seeds) →
    PesLiteralCallerOperationsAvailable seeds state operations := by
  induction trace with
  | stop state C hstop =>
    intro h hi
    exact ⟨current_pes_literal_nf_available state seeds C _ hi,by trivial⟩
  | split state C rest hloop tail ih =>
    intro h hi
    have ha : PesLiteralCallerOperationsAvailable seeds state
        (pesLiteralLoopPair state C limit eqCandidate nfCandidate) :=
      current_pes_literal_split_pair_available state seeds C limit _ _ h hi
    rw [current_pes_literal_operations_available_append]
    refine ⟨ha,?_⟩
    apply ih (current_pes_literal_run_ready state seeds _ h ha)
    exact current_pes_literal_split_residual_available state seeds C limit _ _ h hi

theorem current_pes_parity_trace_complete_reconstruction (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    (seeds : List String) {state : PesTaggedCallerState} {C : List (Bool × String)}
    {operations : List PesLiteralCallerOperation}
    (trace : PesLiteralParityTrace limit eqCandidate nfCandidate state C operations)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (hi : ∀ p∈C, p.2∈pesTaggedAvailableNames state.dictionary.values state.dictionary.keys seeds)
    (sol : String → Option Bool) (hs : PesSolutionAvailable seeds sol) :
    let final := pesLiteralCallerRun state operations
    final.counter=state.counter+(operations.map pesLiteralCallerCounterDelta).sum ∧
    ∃ completed, pesTaggedRun final.dictionary.values final.dictionary.keys sol=some completed ∧
      PesTaggedConsistent final.dictionary.values final.dictionary.keys completed ∧
      (∀ name∈seeds, completed name=sol name) ∧
      PesSolutionAvailable
        (pesTaggedAvailableNames final.dictionary.values final.dictionary.keys seeds) completed := by
  exact ⟨current_pes_literal_run_counter state operations,
    current_pes_literal_run_reconstruction state seeds operations h
      (current_pes_parity_trace_available limit eqCandidate nfCandidate seeds trace h hi) sol hs⟩

end CryptoQUBO
