module
public import CryptoQUBO.CurrentPesLiteralParityFamily
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_pes_literal_family_trace_exists (limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    (state : PesTaggedCallerState) (rows : List (List (Bool × String))) :
    ∃ operations,PesLiteralParityFamilyTrace limit eqCandidate nfCandidate state rows operations := by
  induction rows generalizing state with
  | nil => exact ⟨[],.nil state⟩
  | cons C rows ih =>
    obtain ⟨first,hh⟩ := current_pes_parity_trace_exists limit hl eqCandidate nfCandidate state C
    obtain ⟨rest,ht⟩ := ih (pesLiteralCallerRun state first)
    exact ⟨first++rest,.cons state C rows first rest hh ht⟩

theorem current_pes_literal_family_positive (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    {state : PesTaggedCallerState} {rows : List (List (Bool × String))}
    {operations : List PesLiteralCallerOperation}
    (trace : PesLiteralParityFamilyTrace limit eqCandidate nfCandidate state rows operations)
    (hn : ∀ row∈rows,1≤row.length) : PesLiteralOperationsPositive operations := by
  induction trace with
  | nil state => intro op ho; simp at ho
  | cons state C rows first rest head tail ih =>
    have hh := current_pes_literal_parity_trace_positive limit eqCandidate nfCandidate head
      (hn C (List.mem_cons_self))
    have ht := ih (fun row hr => hn row (List.mem_cons_of_mem _ hr))
    intro op hop
    rcases List.mem_append.mp hop with before | after
    · exact hh op before
    · exact ht op after

theorem current_pes_literal_run_available_mono (seeds : List String) (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations) :
    ∀ name∈pesTaggedAvailableNames state.dictionary.values state.dictionary.keys seeds,
      name∈pesTaggedAvailableNames (pesLiteralCallerRun state operations).dictionary.values
        (pesLiteralCallerRun state operations).dictionary.keys seeds := by
  induction operations generalizing state with
  | nil => intro name hn; exact hn
  | cons op rest ih =>
    intro name hn
    exact ih (pesLiteralCallerStep state op)
      (current_pes_literal_step_ready state seeds op h ha.1) ha.2 name
      (current_pes_literal_step_cursor_mono state seeds op h name hn)

theorem current_pes_literal_family_available (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    {state : PesTaggedCallerState} {rows : List (List (Bool × String))}
    {operations : List PesLiteralCallerOperation}
    (trace : PesLiteralParityFamilyTrace limit eqCandidate nfCandidate state rows operations)
    (seeds : List String) (h : PesTaggedReady state.dictionary seeds state.used)
    (hi : ∀ row∈rows,∀ p∈row,p.2∈
      pesTaggedAvailableNames state.dictionary.values state.dictionary.keys seeds) :
    PesLiteralCallerOperationsAvailable seeds state operations := by
  induction trace with
  | nil state => trivial
  | cons state C rows first rest head tail ih =>
    have hh := current_pes_parity_trace_available limit eqCandidate nfCandidate seeds head h
      (hi C (List.mem_cons_self))
    rw [current_pes_literal_operations_available_append]
    refine ⟨hh,ih (current_pes_literal_run_ready state seeds first h hh) ?_⟩
    intro row hr p hp
    exact current_pes_literal_run_available_mono seeds state first h hh p.2
      (hi row (List.mem_cons_of_mem _ hr) p hp)

end CryptoQUBO
