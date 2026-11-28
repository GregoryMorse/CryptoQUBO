module
public import CryptoQUBO.CurrentCnfLiteralSparseInvariants
public import CryptoQUBO.CurrentCnfCommonStoreReservation
public import CryptoQUBO.CurrentCnfPreludeEmissionSupport
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_implication_events_reserved (used : List String) (eq input : String)
    (negative : Bool) (he : eq∈used) (hi : input∈used) :
    ∀ event∈cnfSourceImplicationEvents eq input negative,cnfNussleinLongEventReserved used event := by
  cases negative with
  | false =>
    intro event hm
    change event∈[Sum.inr (-1,eq,input),Sum.inr (1,input,input)] at hm
    rcases List.mem_cons.mp hm with rfl | hm
    · exact ⟨he,hi⟩
    · have hh := List.mem_singleton.mp hm
      subst event
      exact ⟨hi,hi⟩
  | true =>
    intro event hm
    change event∈[Sum.inr (1,eq,input),Sum.inr (-1,eq,eq),Sum.inr (-1,input,input),Sum.inl 1] at hm
    rcases List.mem_cons.mp hm with rfl | hm
    · exact ⟨he,hi⟩
    · rcases List.mem_cons.mp hm with rfl | hm
      · exact ⟨he,he⟩
      · rcases List.mem_cons.mp hm with rfl | hm
        · exact ⟨hi,hi⟩
        · have hh := List.mem_singleton.mp hm
          subst event
          trivial


theorem current_cnf_literal_nf_store_reserved
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (hi : ∀ p∈C,p.2∈cursor.1.used) (hs : cnfCommonStoreReserved cursor.1.used cursor.2) :
    cnfCommonStoreReserved (cnfLiteralNfStep cursor C nfCandidate).1.used
      (cnfLiteralNfStep cursor C nfCandidate).2 := by
  apply current_cnf_common_named_run_reserved
  · exact current_cnf_common_store_reserved_mono _ _ cursor.2
      (fun name hn => List.mem_append_left _ hn) hs
  · apply current_cnf_prelude_emission_events_reserved
    · intro i
      exact List.mem_append_left _ (hi C[i] (List.getElem_mem i.isLt))
    · intro j
      exact List.mem_append_right _ (List.mem_ofFn.mpr ⟨j,rfl⟩)

theorem current_cnf_literal_head_store_reserved
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (hi : ∀ p∈C,p.2∈cursor.1.used) (hs : cnfCommonStoreReserved cursor.1.used cursor.2) :
    cnfCommonStoreReserved (cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate).1.used
      (cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate).2 := by
  let eqname := pesFreshName cursor.1.used (eqCandidate cursor.1.counter)
  let middle := cnfEqualityCallerStep cursor.1 C limit (eqCandidate cursor.1.counter)
  have loop : ∀ (ps : List (Bool × String)),(∀ p∈ps,p.2∈cursor.1.used) →
      ∀ (store : PesNamedSparseState String),cnfCommonStoreReserved middle.used store →
      cnfCommonStoreReserved middle.used (ps.foldl (fun acc p =>
        pesNamedEmissionEventRun acc (cnfSourceImplicationEvents eqname p.2 p.1)) store) := by
    intro ps
    induction ps with
    | nil => intro _ store hh;exact hh
    | cons p rest ih =>
      intro hp store hh
      apply ih (fun q hq => hp q (List.mem_cons_of_mem p hq))
      exact current_cnf_common_named_run_reserved middle.used store hh _
        (current_cnf_implication_events_reserved middle.used eqname p.2 p.1
          List.mem_cons_self (List.mem_cons_of_mem _ (hp p List.mem_cons_self)))
  apply current_cnf_literal_nf_store_reserved
  · intro p hp
    rcases List.mem_cons.mp hp with rfl | hp
    · exact List.mem_cons_self
    · exact List.mem_cons_of_mem _ (hi p (List.mem_of_mem_take hp))
  · exact loop _ (fun p hp => hi p (List.mem_of_mem_take hp)) cursor.2
      (current_cnf_common_store_reserved_mono _ _ cursor.2
        (fun name hn => List.mem_cons_of_mem _ hn) hs)

theorem current_cnf_literal_execution_store_reserved
    (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (hi : ∀ p∈C,p.2∈cursor.1.used) (hs : cnfCommonStoreReserved cursor.1.used cursor.2) :
    cnfCommonStoreReserved (cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C).1.used
      (cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C).2 := by
  rw [cnfLiteralExecute]
  split_ifs with hloop
  · apply current_cnf_literal_execution_store_reserved limit hl eqCandidate nfCandidate
      (cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate)
      (cnfSourceSplitResidual cursor.1.used cursor.1.counter C limit eqCandidate)
    · intro p hp
      rw [current_cnf_literal_head_used]
      apply current_cnf_source_split_used_mono
      rcases List.mem_append.mp hp with old | fresh
      · exact List.mem_cons_of_mem _ (hi p (List.mem_of_mem_drop old))
      · have he : p=(false,pesFreshName cursor.1.used (eqCandidate cursor.1.counter)) := by simpa using fresh
        subst p;exact List.mem_cons_self
    · exact current_cnf_literal_head_store_reserved cursor C limit eqCandidate nfCandidate hi hs
  · exact current_cnf_literal_nf_store_reserved cursor C nfCandidate hi hs
termination_by C.length
decreasing_by
  simp only [cnfSourceSplitResidual,List.length_append,List.length_drop,List.length_singleton]
  omega

end CryptoQUBO
