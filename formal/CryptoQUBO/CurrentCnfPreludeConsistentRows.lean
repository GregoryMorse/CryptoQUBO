module
public import CryptoQUBO.CurrentCnfPreludeConsistentEnergy
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_prelude_small_limit_stop (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    {state : PesTaggedCallerState} {C : List (Bool × String)} {operations : List PesLiteralCallerOperation}
    (trace : PesLiteralParityTrace limit eqCandidate nfCandidate state C operations)
    (hl : limit≤2) : C.length≤limit := by
  induction trace with
  | stop state C hstop => exact hstop
  | split state C rest hloop tail ih =>
    simp only [pesLiteralLoopResidual,List.length_append,List.length_drop,List.length_singleton] at ih
    omega

theorem current_cnf_prelude_trace_equality_positive (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    {state : PesTaggedCallerState} {C : List (Bool × String)} {operations : List PesLiteralCallerOperation}
    (trace : PesLiteralParityTrace limit eqCandidate nfCandidate state C operations) :
    ∀ op∈operations,PesLiteralEqualityPositive op := by
  induction trace with
  | stop state C hstop =>
    intro op ho
    have he := List.mem_singleton.mp ho
    subst op
    trivial
  | split state C rest hloop tail ih =>
    have hl : 1≤limit := by
      by_contra hn
      have hs := current_cnf_prelude_small_limit_stop limit eqCandidate nfCandidate
        (PesLiteralParityTrace.split state C rest hloop tail) (by omega)
      omega
    intro op ho
    rcases List.mem_append.mp ho with hh | ht
    · simp only [pesLiteralLoopPair,pesLiteralSplitPair,List.mem_cons,List.not_mem_nil,or_false] at hh
      rcases hh with rfl | rfl
      · exact hl
      · trivial
    · exact ih op ht

theorem current_cnf_prelude_family_equality_positive (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    {state : PesTaggedCallerState} {rows : List (List (Bool × String))} {operations : List PesLiteralCallerOperation}
    (trace : PesLiteralParityFamilyTrace limit eqCandidate nfCandidate state rows operations) :
    ∀ op∈operations,PesLiteralEqualityPositive op := by
  induction trace with
  | nil state => simp
  | cons state C rows first rest head tail ih =>
    intro op ho
    rcases List.mem_append.mp ho with hh | ht
    · exact current_cnf_prelude_trace_equality_positive limit eqCandidate nfCandidate head op hh
    · exact ih op ht

theorem current_cnf_prelude_family_equality_relations (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    {state : PesTaggedCallerState} {rows : List (List (Bool × String))} {operations : List PesLiteralCallerOperation}
    (trace : PesLiteralParityFamilyTrace limit eqCandidate nfCandidate state rows operations)
    (x : String → Bool) (he : PesLiteralEqualityTrace x state operations) :
    (∀ op∈operations,PesLiteralNfRelation x op) ↔ ∀ row∈rows,pesCallerSignedCount row x%2=1 := by
  induction trace with
  | nil state => simp
  | cons state C rows first rest head tail ih =>
    obtain ⟨he1,he2⟩ := (current_pes_literal_equality_trace_append x state first rest).mp he
    have hh := current_pes_literal_parity_trace_original_relation limit eqCandidate nfCandidate head x he1
    have ht := ih he2
    constructor
    · intro ho row hr
      rcases List.mem_cons.mp hr with rfl | hr
      · exact hh.mp (fun op hm => ho op (List.mem_append_left _ hm))
      · exact ht.mp (fun op hm => ho op (List.mem_append_right _ hm)) row hr
    · intro ho op hm
      rcases List.mem_append.mp hm with hf | hr
      · exact hh.mpr (ho C (List.mem_cons_self)) op hf
      · exact ht.mpr (fun row hr => ho row (List.mem_cons_of_mem _ hr)) op hr

theorem current_cnf_prelude_family_consistent_relations (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    {state : PesTaggedCallerState} {rows : List (List (Bool × String))} {operations : List PesLiteralCallerOperation}
    (trace : PesLiteralParityFamilyTrace limit eqCandidate nfCandidate state rows operations)
    (seeds : List String) (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations) (sol : String → Option Bool)
    (hc : PesTaggedConsistent (pesLiteralCallerRun state operations).dictionary.values
      (pesLiteralCallerRun state operations).dictionary.keys sol) :
    (∀ op∈operations,PesLiteralNfRelation (fun name => (sol name).getD false) op) ↔
      ∀ row∈rows,pesCallerSignedCount row (fun name => (sol name).getD false)%2=1 := by
  exact current_cnf_prelude_family_equality_relations limit eqCandidate nfCandidate trace _
    (current_pes_literal_final_consistent_equality_trace state seeds operations h ha
      (current_cnf_prelude_family_equality_positive limit eqCandidate nfCandidate trace) sol hc)

end CryptoQUBO
