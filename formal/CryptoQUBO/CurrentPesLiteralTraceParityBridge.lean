module
public import CryptoQUBO.CurrentPesParityLoop
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Draft source bridge, outside the public root until checked. Equality steps
-- have exactly the tag1 odd-prefix semantics in caller_fresh.py:108-115.
def PesLiteralEqualityRelation (state : PesTaggedCallerState) (x : String → Bool) :
    PesLiteralCallerOperation → Prop
  | .equality C limit candidate =>
    x (pesFreshName state.used candidate)=decide (pesCallerSignedCount (C.take (limit-1)) x%2=1)
  | .nf _ => True

def PesLiteralEqualityTrace (x : String → Bool) :
    PesTaggedCallerState → List PesLiteralCallerOperation → Prop
  | _,[] => True
  | state,op::rest => PesLiteralEqualityRelation state x op ∧
    PesLiteralEqualityTrace x (pesLiteralCallerStep state op) rest

def PesLiteralNfRelation (x : String → Bool) : PesLiteralCallerOperation → Prop
  | .equality _ _ _ => True
  | .nf call =>
    population call.arity (fun i => Bool.xor (x (call.wires i)) (call.flags i))%2=1

theorem current_pes_literal_nf_call_population (C : List (Bool × String))
    (candidates : Fin (pesProducerWidth C.length) → String) (x : String → Bool) :
    population (pesLiteralNfCall C candidates).arity
      (fun i => Bool.xor (x ((pesLiteralNfCall C candidates).wires i))
        ((pesLiteralNfCall C candidates).flags i))=pesCallerSignedCount C x := by
  have h := current_pes_reconstruction_count_population
    (pesLiteralNfCall C candidates).flags (pesLiteralNfCall C candidates).wires x
  have hl : List.ofFn (fun i => ((pesLiteralNfCall C candidates).flags i,
      (pesLiteralNfCall C candidates).wires i))=C := by
    simp [pesLiteralNfCall]
  rw [hl] at h
  exact h.symm

theorem current_pes_literal_nf_call_relation (C : List (Bool × String))
    (candidates : Fin (pesProducerWidth C.length) → String) (x : String → Bool) :
    PesLiteralNfRelation x (.nf (pesLiteralNfCall C candidates)) ↔
      pesCallerSignedCount C x%2=1 := by
  change _%2=1 ↔ _
  rw [current_pes_literal_nf_call_population]

theorem current_pes_literal_equality_trace_append (x : String → Bool)
    (state : PesTaggedCallerState) (first rest : List PesLiteralCallerOperation) :
    PesLiteralEqualityTrace x state (first++rest) ↔
      PesLiteralEqualityTrace x state first ∧
        PesLiteralEqualityTrace x (pesLiteralCallerRun state first) rest := by
  induction first generalizing state with
  | nil => simp [PesLiteralEqualityTrace,pesLiteralCallerRun]
  | cons op first ih =>
    simp only [List.cons_append,PesLiteralEqualityTrace,ih]
    exact and_assoc.symm

-- All intermediate NF rows are odd automatically when equality wires hold
-- their exact source-defined prefix parity. The final residual is odd exactly
-- when the original signed row is odd. Aliases and empty rows are retained.
theorem current_pes_literal_parity_trace_original_relation (limit : Nat)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    {state : PesTaggedCallerState} {C : List (Bool × String)}
    {operations : List PesLiteralCallerOperation}
    (trace : PesLiteralParityTrace limit eqCandidate nfCandidate state C operations)
    (x : String → Bool) :
    PesLiteralEqualityTrace x state operations →
      ((∀ op∈operations, PesLiteralNfRelation x op) ↔ pesCallerSignedCount C x%2=1) := by
  induction trace with
  | stop state C hstop =>
    intro heq
    simpa only [List.mem_singleton,forall_eq] using
      current_pes_literal_nf_call_relation C (nfCandidate C.length state.counter) x
  | split state C rest hloop tail ih =>
    intro heq
    obtain ⟨headEq,restEq⟩ := (current_pes_literal_equality_trace_append x state _ rest).mp heq
    have he : x (pesFreshName state.used (eqCandidate state.counter))=
        decide (pesCallerSignedCount (C.take (limit-1)) x%2=1) := headEq.1
    have hp : pesCallerSignedCount
        ((true,pesFreshName state.used (eqCandidate state.counter))::C.take (limit-1)) x%2=1 :=
      current_pes_split_equality_nf_odd _ _ _ he
    have hh : ∀ op∈pesLiteralLoopPair state C limit eqCandidate nfCandidate,
        PesLiteralNfRelation x op := by
      intro op hop
      simp only [pesLiteralLoopPair,pesLiteralSplitPair,List.mem_cons,List.not_mem_nil,or_false] at hop
      rcases hop with rfl | rfl
      · trivial
      · exact (current_pes_literal_nf_call_relation _ _ x).mpr hp
    have hr : pesCallerSignedCount (pesLiteralLoopResidual state C limit eqCandidate) x%2=
        pesCallerSignedCount C x%2 := by
      dsimp only [pesLiteralLoopResidual]
      rw [current_pes_split_equality_residual _ _ _ _ he,List.take_append_drop]
    have ht := ih restEq
    rw [hr] at ht
    constructor
    · intro hall
      exact ht.mp (fun op hop => hall op (List.mem_append_right _ hop))
    · intro hc op hop
      rcases List.mem_append.mp hop with head | rest
      · exact hh op head
      · exact ht.mpr hc op rest

end CryptoQUBO
