module
public import CryptoQUBO.CurrentPesLiteralSequentialRowEnergy
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- The caller traverses original rows in order, carrying its actual allocator
-- and dictionary state into the next finite splitting trace.
inductive PesLiteralParityFamilyTrace (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String) :
    PesTaggedCallerState → List (List (Bool × String)) → List PesLiteralCallerOperation → Prop where
  | nil (state : PesTaggedCallerState) :
      PesLiteralParityFamilyTrace limit eqCandidate nfCandidate state [] []
  | cons (state : PesTaggedCallerState) (C : List (Bool × String))
      (rows : List (List (Bool × String))) (first rest : List PesLiteralCallerOperation)
      (head : PesLiteralParityTrace limit eqCandidate nfCandidate state C first)
      (tail : PesLiteralParityFamilyTrace limit eqCandidate nfCandidate
        (pesLiteralCallerRun state first) rows rest) :
      PesLiteralParityFamilyTrace limit eqCandidate nfCandidate state (C::rows) (first++rest)

theorem current_pes_literal_run_append (state : PesTaggedCallerState)
    (first rest : List PesLiteralCallerOperation) :
    pesLiteralCallerRun state (first++rest)=
      pesLiteralCallerRun (pesLiteralCallerRun state first) rest := by
  exact List.foldl_append

theorem current_pes_literal_nf_rows_reserved (seeds : List String)
    (state : PesTaggedCallerState) (operations : List PesLiteralCallerOperation)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations) :
    ∀ row∈pesLiteralNfRows operations, ∀ p∈row,
      p.2∈(pesLiteralCallerRun state operations).used := by
  rw [←current_pes_literal_recorded_input_rows state operations]
  intro row hr p hp
  obtain ⟨entry,he,rfl⟩ := List.mem_map.mp hr
  obtain ⟨i,rfl⟩ := List.mem_ofFn.mp hp
  exact (current_pes_literal_recorded_nf_reserved seeds state operations h ha entry he).1 i

theorem current_pes_literal_family_rows_sound (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    {state : PesTaggedCallerState} {rows : List (List (Bool × String))}
    {operations : List PesLiteralCallerOperation}
    (trace : PesLiteralParityFamilyTrace limit eqCandidate nfCandidate state rows operations)
    (x : String → Bool)
    (hr : ∀ row∈pesLiteralNfRows operations,pesCallerSignedCount row x%2=1) :
    ∀ row∈rows,pesCallerSignedCount row x%2=1 := by
  induction trace with
  | nil state => simp
  | cons state C rows first rest head tail ih =>
    rw [current_pes_literal_nf_rows_append] at hr
    intro row hm
    rcases List.mem_cons.mp hm with rfl | hm
    · exact current_pes_parity_trace_rows_sound limit eqCandidate nfCandidate head x
        (fun row hm => hr row (List.mem_append_left _ hm))
    · exact ih (fun row hm => hr row (List.mem_append_right _ hm)) row hm

-- Each extension fixes every previously used name. Later rows therefore
-- preserve earlier constraints even when original rows share or repeat labels.
theorem current_pes_literal_family_rows_complete (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    {state : PesTaggedCallerState} {rows : List (List (Bool × String))}
    {operations : List PesLiteralCallerOperation}
    (trace : PesLiteralParityFamilyTrace limit eqCandidate nfCandidate state rows operations)
    (seeds : List String) (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations)
    (original : String → Bool) (hi : ∀ row∈rows,∀ p∈row,p.2∈state.used)
    (ho : ∀ row∈rows,pesCallerSignedCount row original%2=1) :
    ∃ x : String → Bool,(∀ name∈state.used,x name=original name) ∧
      ∀ row∈pesLiteralNfRows operations,pesCallerSignedCount row x%2=1 := by
  induction trace generalizing original with
  | nil state => exact ⟨original,fun _ _ => rfl,by simp [pesLiteralNfRows]⟩
  | cons state C rows first rest head tail ih =>
    obtain ⟨ha1,ha2⟩ := (current_pes_literal_operations_available_append seeds state first rest).mp ha
    have hnext := current_pes_literal_run_ready state seeds first h ha1
    obtain ⟨middle,hm,hh⟩ := current_pes_parity_trace_rows_complete limit eqCandidate nfCandidate
      head original (hi C (List.mem_cons_self)) (ho C (List.mem_cons_self))
    have hi2 : ∀ row∈rows,∀ p∈row,p.2∈(pesLiteralCallerRun state first).used := by
      intro row hr p hp
      exact current_pes_literal_run_used_mono state first _ (hi row (List.mem_cons_of_mem _ hr) p hp)
    have ho2 : ∀ row∈rows,pesCallerSignedCount row middle%2=1 := by
      intro row hr
      rw [current_pes_split_signed_frame row middle original
        (fun p hp => hm p.2 (hi row (List.mem_cons_of_mem _ hr) p hp))]
      exact ho row (List.mem_cons_of_mem _ hr)
    obtain ⟨x,hx,ht⟩ := ih hnext ha2 middle hi2 ho2
    refine ⟨x,?_,?_⟩
    · intro name hn
      exact (hx name (current_pes_literal_run_used_mono state first name hn)).trans (hm name hn)
    · rw [current_pes_literal_nf_rows_append]
      intro row hr
      rcases List.mem_append.mp hr with before | after
      · rw [current_pes_split_signed_frame row x middle
          (fun p hp => hx p.2 (current_pes_literal_nf_rows_reserved seeds state first h ha1 row before p hp))]
        exact hh row before
      · exact ht row after

theorem current_pes_literal_family_projected_rows (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    {state : PesTaggedCallerState} {rows : List (List (Bool × String))}
    {operations : List PesLiteralCallerOperation}
    (trace : PesLiteralParityFamilyTrace limit eqCandidate nfCandidate state rows operations)
    (seeds : List String) (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations)
    (original : String → Bool) (base : Finset String)
    (hb : ∀ name∈base,name∈state.used) (hi : ∀ row∈rows,∀ p∈row,p.2∈base) :
    (∃ x : String → Bool,(∀ name∈base,x name=original name) ∧
      ∀ row∈pesLiteralNfRows operations,pesCallerSignedCount row x%2=1) ↔
      ∀ row∈rows,pesCallerSignedCount row original%2=1 := by
  constructor
  · rintro ⟨x,hx,hr⟩ row hm
    have hs := current_pes_literal_family_rows_sound limit eqCandidate nfCandidate trace x hr row hm
    rw [current_pes_split_signed_frame row x original (fun p hp => hx p.2 (hi row hm p hp))] at hs
    exact hs
  · intro ho
    obtain ⟨x,hx,hr⟩ := current_pes_literal_family_rows_complete limit eqCandidate nfCandidate trace
      seeds h ha original (fun row hr p hp => hb p.2 (hi row hr p hp)) ho
    exact ⟨x,fun name hn => hx name (hb name hn),hr⟩

theorem current_pes_literal_family_nf_wires_reserved (limit : Nat)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    {state : PesTaggedCallerState} {rows : List (List (Bool × String))}
    {operations : List PesLiteralCallerOperation}
    (trace : PesLiteralParityFamilyTrace limit eqCandidate nfCandidate state rows operations)
    (reserved : List String) (hi : ∀ row∈rows,∀ p∈row,p.2∈reserved) :
    ∀ entry∈pesLiteralRecordedNfCalls state operations,∀ i,
      entry.2.wires i∈reserved++pesLiteralEqualityAllocatedNames state operations := by
  induction trace with
  | nil state => simp [pesLiteralRecordedNfCalls]
  | cons state C rows first rest head tail ih =>
    have hh := current_pes_literal_parity_nf_wires_reserved limit eqCandidate nfCandidate head
      reserved (hi C (List.mem_cons_self))
    have ht := ih (fun row hr => hi row (List.mem_cons_of_mem _ hr))
    intro entry he i
    rw [current_pes_literal_recorded_nf_append] at he
    rw [current_pes_literal_equality_names_append]
    rcases List.mem_append.mp he with before | after
    · rcases List.mem_append.mp (hh entry before i) with old | fresh
      · exact List.mem_append_left _ old
      · exact List.mem_append_right _ (List.mem_append_left _ fresh)
    · rcases List.mem_append.mp (ht entry after i) with old | fresh
      · exact List.mem_append_left _ old
      · exact List.mem_append_right _ (List.mem_append_right _ fresh)

end CryptoQUBO
