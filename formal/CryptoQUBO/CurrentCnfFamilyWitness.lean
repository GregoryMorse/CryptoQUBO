module
public import CryptoQUBO.CurrentCnfFamilyExecution
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_family_zero_extension (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String)))
    (original : String → Bool) (hn : ∀ C∈rows,2≤C.length)
    (hi : ∀ C∈rows,∀ p∈C,p.2∈cursor.1.used) (ho : ∀ C∈rows,CnfSourceClause C original) :
    ∃ x : String → Bool,(∀ name∈cursor.1.used,x name=original name) ∧
      cnfFamilyPenalty limit hl eqCandidate nfCandidate cursor rows x=0 := by
  induction rows generalizing cursor original with
  | nil => exact ⟨original,fun _ _ => rfl,rfl⟩
  | cons C rest ih =>
    let next := cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C
    obtain ⟨middle,hm,hzero⟩ := current_cnf_literal_penalty_complete limit hl eqCandidate nfCandidate
      cursor C original (hn C List.mem_cons_self) (hi C List.mem_cons_self) (ho C List.mem_cons_self)
    have htail : ∀ row∈rest,∀ p∈row,p.2∈next.1.used := by
      intro row hr p hp
      exact current_cnf_literal_execution_used_mono limit hl eqCandidate nfCandidate cursor C p.2
        (hi row (List.mem_cons_of_mem _ hr) p hp)
    have hotail : ∀ row∈rest,CnfSourceClause row middle := by
      intro row hr
      unfold CnfSourceClause
      rw [current_pes_split_signed_frame row middle original
        (fun p hp => hm p.2 (hi row (List.mem_cons_of_mem _ hr) p hp))]
      exact ho row (List.mem_cons_of_mem _ hr)
    obtain ⟨x,hx,hztail⟩ := ih next middle (fun row hr => hn row (List.mem_cons_of_mem _ hr)) htail hotail
    refine ⟨x,?_,?_⟩
    · intro name hname
      exact (hx name (current_cnf_literal_execution_used_mono limit hl eqCandidate nfCandidate cursor C name hname)).trans
        (hm name hname)
    · change cnfLiteralPenalty limit hl eqCandidate nfCandidate cursor C x+_=0
      rw [current_cnf_literal_penalty_frame limit hl eqCandidate nfCandidate cursor C x middle
        (hi C List.mem_cons_self) hx,hzero]
      simpa only [zero_add] using hztail

theorem current_cnf_family_projected_zero (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String)))
    (original : String → Bool) (hn : ∀ C∈rows,2≤C.length)
    (hi : ∀ C∈rows,∀ p∈C,p.2∈cursor.1.used) :
    (∃ x : String → Bool,(∀ name∈cursor.1.used,x name=original name) ∧
      cnfFamilyPenalty limit hl eqCandidate nfCandidate cursor rows x=0) ↔
      ∀ C∈rows,CnfSourceClause C original := by
  constructor
  · rintro ⟨x,hx,hz⟩ C hC
    have hc := current_cnf_family_penalty_sound limit hl eqCandidate nfCandidate cursor rows x hn hz C hC
    unfold CnfSourceClause at hc ⊢
    rw [current_pes_split_signed_frame C x original (fun p hp => hx p.2 (hi C hC p hp))] at hc
    exact hc
  · exact current_cnf_family_zero_extension limit hl eqCandidate nfCandidate cursor rows original hn hi

theorem current_cnf_family_ordered_zero_witness (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String)))
    (hn : ∀ C∈rows,2≤C.length) (hi : ∀ C∈rows,∀ p∈C,p.2∈cursor.1.used)
    (hk : ∀ key∈cursor.1.dictionary.keys,key∈cursor.1.used)
    (seed completed : String → Option Bool)
    (hp : pesTaggedRun cursor.1.dictionary.values cursor.1.dictionary.keys seed=some completed)
    (hs : ∀ C∈rows,∀ p∈C,completed p.2=some ((completed p.2).getD false))
    (ho : ∀ C∈rows,CnfSourceClause C (fun name => (completed name).getD false)) :
    let next := cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows
    ∃ final,pesTaggedRun next.1.dictionary.values next.1.dictionary.keys seed=some final ∧
      (∀ name∈cursor.1.used,final name=completed name) ∧
      cnfFamilyPenalty limit hl eqCandidate nfCandidate cursor rows (fun name => (final name).getD false)=0 := by
  dsimp only
  induction rows generalizing cursor completed with
  | nil => exact ⟨completed,hp,fun _ _ => rfl,rfl⟩
  | cons C rest ih =>
    let next := cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C
    obtain ⟨middle,hm,hframe,hzero⟩ := current_cnf_literal_ordered_zero_witness limit hl eqCandidate nfCandidate
      cursor C (hn C List.mem_cons_self) (hi C List.mem_cons_self) hk seed completed hp
      (hs C List.mem_cons_self) (ho C List.mem_cons_self)
    have htail : ∀ row∈rest,∀ p∈row,p.2∈next.1.used := by
      intro row hr p hp
      exact current_cnf_literal_execution_used_mono limit hl eqCandidate nfCandidate cursor C p.2
        (hi row (List.mem_cons_of_mem _ hr) p hp)
    have hstail : ∀ row∈rest,∀ p∈row,middle p.2=some ((middle p.2).getD false) := by
      intro row hr p hp
      rw [hframe p.2 (hi row (List.mem_cons_of_mem _ hr) p hp)]
      exact hs row (List.mem_cons_of_mem _ hr) p hp
    have hotail : ∀ row∈rest,CnfSourceClause row (fun name => (middle name).getD false) := by
      intro row hr
      unfold CnfSourceClause
      rw [current_pes_split_signed_frame row _ (fun name => (completed name).getD false)
        (fun p hp => by rw [hframe p.2 (hi row (List.mem_cons_of_mem _ hr) p hp)])]
      exact ho row (List.mem_cons_of_mem _ hr)
    obtain ⟨final,hfinal,hff,hztail⟩ := ih next (fun row hr => hn row (List.mem_cons_of_mem _ hr))
      htail (current_cnf_literal_execution_keys_reserved limit hl eqCandidate nfCandidate cursor C hk) middle hm hstail hotail
    refine ⟨final,hfinal,?_,?_⟩
    · intro name hname
      exact (hff name (current_cnf_literal_execution_used_mono limit hl eqCandidate nfCandidate cursor C name hname)).trans
        (hframe name hname)
    · change cnfLiteralPenalty limit hl eqCandidate nfCandidate cursor C (fun name => (final name).getD false)+_=0
      rw [current_cnf_literal_penalty_frame limit hl eqCandidate nfCandidate cursor C _ _ (hi C List.mem_cons_self)
        (fun name hn => by rw [hff name hn]),hzero]
      simpa only [zero_add] using hztail

end CryptoQUBO
