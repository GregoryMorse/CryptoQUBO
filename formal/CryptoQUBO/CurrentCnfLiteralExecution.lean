module
public import CryptoQUBO.CurrentCnfEqualityCaller
public import CryptoQUBO.CurrentCnfNfSparseCall
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- A terminal NF call uses the actual default CNF producer, dictionary and events.
def cnfLiteralNfStep (cursor : PesTaggedCallerState × PesNamedSparseState String)
    (C : List (Bool × String))
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String) :
    PesTaggedCallerState × PesNamedSparseState String :=
  cnfNfNamedCallerStep cursor (nfCandidate C.length cursor.1.counter)
    (fun i => (C[i]).1) (fun i => (C[i]).2)

-- Equality metadata precedes every binary event. The NF call follows the entire
-- ordered implication loop and allocates its auxiliaries from the updated registry.
def cnfLiteralSplitHead (cursor : PesTaggedCallerState × PesNamedSparseState String)
    (C : List (Bool × String)) (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String) :
    PesTaggedCallerState × PesNamedSparseState String :=
  let eqname := pesFreshName cursor.1.used (eqCandidate cursor.1.counter)
  let middle := cnfEqualityCallerStep cursor.1 C limit (eqCandidate cursor.1.counter)
  let binary := (C.take (limit-1)).foldl (fun store p =>
    pesNamedEmissionEventRun store (cnfSourceImplicationEvents eqname p.2 p.1)) cursor.2
  cnfLiteralNfStep (middle,binary) ((true,eqname)::C.take (limit-1)) nfCandidate

-- A terminating execution of the actual source branch, including its terminal NF.
def cnfLiteralExecute (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String)) :
    PesTaggedCallerState × PesNamedSparseState String :=
  if limit<C.length then
    cnfLiteralExecute limit hl eqCandidate nfCandidate
      (cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate)
      (cnfSourceSplitResidual cursor.1.used cursor.1.counter C limit eqCandidate)
  else cnfLiteralNfStep cursor C nfCandidate
termination_by C.length
decreasing_by
  simp only [cnfSourceSplitResidual,List.length_append,List.length_drop,List.length_singleton]
  omega

theorem current_cnf_literal_nf_used (cursor : PesTaggedCallerState × PesNamedSparseState String)
    (C : List (Bool × String))
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String) :
    (cnfLiteralNfStep cursor C nfCandidate).1.used=
      cnfSourceNfUsed cursor.1.used cursor.1.counter C nfCandidate := rfl

theorem current_cnf_literal_nf_counter (cursor : PesTaggedCallerState × PesNamedSparseState String)
    (C : List (Bool × String))
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String) :
    (cnfLiteralNfStep cursor C nfCandidate).1.counter=
      cnfSourceNfCounter cursor.1.counter C := rfl

theorem current_cnf_literal_head_used (cursor : PesTaggedCallerState × PesNamedSparseState String)
    (C : List (Bool × String)) (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String) :
    (cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate).1.used=
      cnfSourceSplitUsed cursor.1.used cursor.1.counter C limit eqCandidate nfCandidate := rfl

theorem current_cnf_literal_head_counter (cursor : PesTaggedCallerState × PesNamedSparseState String)
    (C : List (Bool × String)) (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String) :
    (cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate).1.counter=
      cnfSourceSplitCounter cursor.1.counter C limit := rfl

theorem current_cnf_literal_execution_projection (limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    {used : List String} {counter : Int} {C : List (Bool × String)}
    {rows : List (List (Bool × String))} {finalUsed : List String} {finalCounter : Int}
    (trace : CnfLiteralSplitTrace limit eqCandidate nfCandidate used counter C rows finalUsed finalCounter)
    (cursor : PesTaggedCallerState × PesNamedSparseState String)
    (hu : cursor.1.used=used) (hc : cursor.1.counter=counter) :
    (cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C).1.used=finalUsed ∧
      (cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C).1.counter=finalCounter := by
  induction trace generalizing cursor with
  | stop used counter C hstop =>
    rw [cnfLiteralExecute,ite_eq_right (by omega)]
    simp only [current_cnf_literal_nf_used,current_cnf_literal_nf_counter,hu,hc,and_self]
  | split used counter C rows finalUsed finalCounter hloop tail ih =>
    rw [cnfLiteralExecute,ite_eq_left hloop]
    rw [hu,hc]
    exact ih _ (by rw [current_cnf_literal_head_used,hu,hc])
      (by rw [current_cnf_literal_head_counter,hc])

theorem current_cnf_literal_nf_ready (cursor : PesTaggedCallerState × PesNamedSparseState String)
    (seeds : List String) (C : List (Bool × String))
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (h : PesTaggedReady cursor.1.dictionary seeds cursor.1.used)
    (hi : ∀ p∈C,p.2∈pesTaggedAvailableNames cursor.1.dictionary.values cursor.1.dictionary.keys seeds) :
    PesTaggedReady (cnfLiteralNfStep cursor C nfCandidate).1.dictionary seeds
      (cnfLiteralNfStep cursor C nfCandidate).1.used := by
  apply current_cnf_nf_caller_ready _ _ _ _ _ h
  intro i
  exact hi C[i] (List.getElem_mem i.isLt)

theorem current_cnf_literal_nf_available_mono (cursor : PesTaggedCallerState × PesNamedSparseState String)
    (seeds : List String) (C : List (Bool × String))
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (hk : ∀ key∈cursor.1.dictionary.keys,key∈cursor.1.used) (name : String)
    (hn : name∈pesTaggedAvailableNames cursor.1.dictionary.values cursor.1.dictionary.keys seeds) :
    name∈pesTaggedAvailableNames (cnfLiteralNfStep cursor C nfCandidate).1.dictionary.values
      (cnfLiteralNfStep cursor C nfCandidate).1.dictionary.keys seeds := by
  let next := (cnfLiteralNfStep cursor C nfCandidate).1.dictionary
  have hm : ∀ key∈cursor.1.dictionary.keys,next.values key=cursor.1.dictionary.values key := by
    intro key hkey
    exact current_cnf_nf_dictionary_reserved_frame _ _ _ _ _ key (hk key hkey)
  change name∈pesTaggedAvailableNames next.values next.keys seeds
  have he : next.keys=cursor.1.dictionary.keys++List.ofFn
      (pesFreshAuxLabels cursor.1.used (nfCandidate C.length cursor.1.counter)) :=
    current_cnf_nf_dictionary_keys _ _ _ _ _ hk
  rw [he]
  unfold pesTaggedAvailableNames
  rw [List.foldl_append]
  apply current_pes_tagged_available_names_mono
  change name∈pesTaggedAvailableNames next.values cursor.1.dictionary.keys seeds
  rw [current_pes_tagged_available_names_congr _ _ _ _ hm]
  exact hn

theorem current_cnf_literal_head_ready (cursor : PesTaggedCallerState × PesNamedSparseState String)
    (seeds : List String) (C : List (Bool × String)) (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (h : PesTaggedReady cursor.1.dictionary seeds cursor.1.used)
    (hi : ∀ p∈C,p.2∈pesTaggedAvailableNames cursor.1.dictionary.values cursor.1.dictionary.keys seeds) :
    PesTaggedReady (cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate).1.dictionary seeds
      (cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate).1.used := by
  apply current_cnf_literal_nf_ready
  · exact current_cnf_equality_ready _ _ _ _ _ h (fun p hp => hi p (List.mem_of_mem_take hp))
  · intro p hp
    rw [current_cnf_equality_cursor _ _ _ _ _ h.keysReserved]
    rcases List.mem_cons.mp hp with he | old
    · subst p;exact List.mem_cons_self
    · exact List.mem_cons_of_mem _ (hi p (List.mem_of_mem_take old))

theorem current_cnf_literal_head_residual_available
    (cursor : PesTaggedCallerState × PesNamedSparseState String)
    (seeds : List String) (C : List (Bool × String)) (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (h : PesTaggedReady cursor.1.dictionary seeds cursor.1.used)
    (hi : ∀ p∈C,p.2∈pesTaggedAvailableNames cursor.1.dictionary.values cursor.1.dictionary.keys seeds) :
    ∀ p∈cnfSourceSplitResidual cursor.1.used cursor.1.counter C limit eqCandidate,
      p.2∈pesTaggedAvailableNames (cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate).1.dictionary.values
        (cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate).1.dictionary.keys seeds := by
  intro p hp
  apply current_cnf_literal_nf_available_mono
  · exact (current_cnf_equality_ready _ _ _ _ _ h
      (fun q hq => hi q (List.mem_of_mem_take hq))).keysReserved
  · rw [current_cnf_equality_cursor _ _ _ _ _ h.keysReserved]
    rcases List.mem_append.mp hp with old | fresh
    · exact List.mem_cons_of_mem _ (hi p (List.mem_of_mem_drop old))
    · have he : p=(false,pesFreshName cursor.1.used (eqCandidate cursor.1.counter)) := by simpa using fresh
      subst p;exact List.mem_cons_self

theorem current_cnf_literal_execution_ready (limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (seeds : List String)
    (C : List (Bool × String)) (h : PesTaggedReady cursor.1.dictionary seeds cursor.1.used)
    (hi : ∀ p∈C,p.2∈pesTaggedAvailableNames cursor.1.dictionary.values cursor.1.dictionary.keys seeds) :
    PesTaggedReady (cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C).1.dictionary seeds
      (cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C).1.used := by
  rw [cnfLiteralExecute]
  split_ifs with hloop
  · exact current_cnf_literal_execution_ready limit hl eqCandidate nfCandidate
      (cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate) seeds
      (cnfSourceSplitResidual cursor.1.used cursor.1.counter C limit eqCandidate)
      (current_cnf_literal_head_ready cursor seeds C limit eqCandidate nfCandidate h hi)
      (current_cnf_literal_head_residual_available cursor seeds C limit eqCandidate nfCandidate h hi)
  · exact current_cnf_literal_nf_ready cursor seeds C nfCandidate h hi
termination_by C.length
decreasing_by
  simp only [cnfSourceSplitResidual,List.length_append,List.length_drop,List.length_singleton]
  omega

theorem current_cnf_literal_execution_used_mono (limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String)) :
    ∀ name∈cursor.1.used,name∈(cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C).1.used := by
  obtain ⟨rows,finalUsed,finalCounter,trace⟩ := current_cnf_source_trace_exists limit hl eqCandidate nfCandidate
    cursor.1.used cursor.1.counter C
  rw [(current_cnf_literal_execution_projection limit hl eqCandidate nfCandidate trace cursor rfl rfl).1]
  exact current_cnf_source_trace_used_mono limit eqCandidate nfCandidate trace

theorem current_cnf_literal_head_dictionary_frame
    (cursor : PesTaggedCallerState × PesNamedSparseState String)
    (C : List (Bool × String)) (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (key : String) (hk : key∈cursor.1.used) :
    (cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate).1.dictionary.values key=
      cursor.1.dictionary.values key := by
  trans (cnfEqualityCallerStep cursor.1 C limit (eqCandidate cursor.1.counter)).dictionary.values key
  · apply current_cnf_nf_dictionary_reserved_frame
    exact List.mem_cons_of_mem _ hk
  · exact current_cnf_equality_old_frame _ _ _ _ key hk

theorem current_cnf_literal_execution_dictionary_frame (limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (key : String) (hk : key∈cursor.1.used) :
    (cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C).1.dictionary.values key=
      cursor.1.dictionary.values key := by
  rw [cnfLiteralExecute]
  split_ifs with hloop
  · have hu : key∈(cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate).1.used := by
      rw [current_cnf_literal_head_used]
      exact current_cnf_source_split_used_mono _ _ _ _ _ _ key (List.mem_cons_of_mem _ hk)
    rw [current_cnf_literal_execution_dictionary_frame limit hl eqCandidate nfCandidate
      (cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate)
      (cnfSourceSplitResidual cursor.1.used cursor.1.counter C limit eqCandidate) key hu]
    exact current_cnf_literal_head_dictionary_frame cursor C limit eqCandidate nfCandidate key hk
  · exact current_cnf_nf_dictionary_reserved_frame _ _ _ _ _ key hk
termination_by C.length
decreasing_by
  simp only [cnfSourceSplitResidual,List.length_append,List.length_drop,List.length_singleton]
  omega

theorem current_cnf_literal_execution_old_run (limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (hk : ∀ key∈cursor.1.dictionary.keys,key∈cursor.1.used) (sol : String → Option Bool) :
    pesTaggedRun (cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C).1.dictionary.values
      cursor.1.dictionary.keys sol=pesTaggedRun cursor.1.dictionary.values cursor.1.dictionary.keys sol := by
  apply current_pes_tagged_run_metadata_congr
  intro key hkey
  exact current_cnf_literal_execution_dictionary_frame limit hl eqCandidate nfCandidate cursor C key (hk key hkey)

end CryptoQUBO
