module
public import CryptoQUBO.CurrentCnfFamilyTaggedValidity
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_literal_nf_keys_append
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (hk : ∀ key∈cursor.1.dictionary.keys,key∈cursor.1.used) :
    ∃ suffix,(cnfLiteralNfStep cursor C nfCandidate).1.dictionary.keys=cursor.1.dictionary.keys++suffix := by
  exact ⟨_,current_cnf_nf_dictionary_keys _ _ _ _ _ hk⟩

theorem current_cnf_literal_head_keys_append
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (hk : ∀ key∈cursor.1.dictionary.keys,key∈cursor.1.used) :
    ∃ suffix,(cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate).1.dictionary.keys=cursor.1.dictionary.keys++suffix := by
  let eqname := pesFreshName cursor.1.used (eqCandidate cursor.1.counter)
  let middle := cnfEqualityCallerStep cursor.1 C limit (eqCandidate cursor.1.counter)
  let binary := (C.take (limit-1)).foldl (fun store p =>
    pesNamedEmissionEventRun store (cnfSourceImplicationEvents eqname p.2 p.1)) cursor.2
  obtain ⟨suffix,hs⟩ := current_cnf_literal_nf_keys_append (middle,binary)
    ((true,eqname)::C.take (limit-1)) nfCandidate
    (current_cnf_equality_keys_reserved cursor.1 C limit (eqCandidate cursor.1.counter) hk)
  change (cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate).1.dictionary.keys=middle.dictionary.keys++suffix at hs
  refine ⟨[eqname]++suffix,?_⟩
  rw [hs,current_cnf_equality_keys cursor.1 C limit (eqCandidate cursor.1.counter) hk]
  exact List.append_assoc _ _ _

theorem current_cnf_literal_execution_keys_append
    (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (hk : ∀ key∈cursor.1.dictionary.keys,key∈cursor.1.used) :
    ∃ suffix,(cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C).1.dictionary.keys=cursor.1.dictionary.keys++suffix := by
  rw [cnfLiteralExecute]
  split_ifs with hloop
  · obtain ⟨first,hfirst⟩ := current_cnf_literal_head_keys_append cursor C limit eqCandidate nfCandidate hk
    obtain ⟨rest,hrest⟩ := current_cnf_literal_execution_keys_append limit hl eqCandidate nfCandidate
      (cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate)
      (cnfSourceSplitResidual cursor.1.used cursor.1.counter C limit eqCandidate)
      (current_cnf_literal_head_keys_reserved cursor C limit eqCandidate nfCandidate hk)
    exact ⟨first++rest,by rw [hrest,hfirst,List.append_assoc]⟩
  · exact current_cnf_literal_nf_keys_append cursor C nfCandidate hk
termination_by C.length
decreasing_by
  simp only [cnfSourceSplitResidual,List.length_append,List.length_drop,List.length_singleton]
  omega

theorem current_cnf_literal_execution_available_mono
    (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (seeds : List String) (hk : ∀ key∈cursor.1.dictionary.keys,key∈cursor.1.used)
    (name : String) (hn : name∈pesTaggedAvailableNames cursor.1.dictionary.values cursor.1.dictionary.keys seeds) :
    name∈pesTaggedAvailableNames (cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C).1.dictionary.values
      (cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C).1.dictionary.keys seeds := by
  obtain ⟨suffix,hs⟩ := current_cnf_literal_execution_keys_append limit hl eqCandidate nfCandidate cursor C hk
  rw [hs]
  unfold pesTaggedAvailableNames
  rw [List.foldl_append]
  apply current_pes_tagged_available_names_mono
  change name∈pesTaggedAvailableNames (cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C).1.dictionary.values
    cursor.1.dictionary.keys seeds
  rw [current_pes_tagged_available_names_congr _ cursor.1.dictionary.values _ _
    (fun key hkey => current_cnf_literal_execution_dictionary_frame limit hl eqCandidate nfCandidate cursor C key (hk key hkey))]
  exact hn

theorem current_cnf_family_ready
    (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String)))
    (seeds : List String) (h : PesTaggedReady cursor.1.dictionary seeds cursor.1.used)
    (ha : ∀ C∈rows,∀ p∈C,p.2∈pesTaggedAvailableNames cursor.1.dictionary.values cursor.1.dictionary.keys seeds) :
    PesTaggedReady (cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows).1.dictionary seeds
      (cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows).1.used := by
  induction rows generalizing cursor with
  | nil => exact h
  | cons C rest ih =>
    apply ih (cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C)
      (current_cnf_literal_execution_ready limit hl eqCandidate nfCandidate cursor seeds C h (ha C List.mem_cons_self))
    intro row hr p hp
    exact current_cnf_literal_execution_available_mono limit hl eqCandidate nfCandidate cursor C seeds h.keysReserved p.2
      (ha row (List.mem_cons_of_mem C hr) p hp)

theorem current_cnf_family_dictionary_frame
    (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String)))
    (name : String) (hn : name∈cursor.1.used) :
    (cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows).1.dictionary.values name=cursor.1.dictionary.values name := by
  induction rows generalizing cursor with
  | nil => rfl
  | cons C rest ih =>
    exact (ih (cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C)
      (current_cnf_literal_execution_used_mono limit hl eqCandidate nfCandidate cursor C name hn)).trans
      (current_cnf_literal_execution_dictionary_frame limit hl eqCandidate nfCandidate cursor C name hn)

end CryptoQUBO
