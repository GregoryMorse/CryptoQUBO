module
public import CryptoQUBO.CurrentCnfLiteralPenalty
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_literal_nf_penalty_frame
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (x y : String → Bool) (hi : ∀ p∈C,p.2∈cursor.1.used)
    (hf : ∀ name∈(cnfLiteralNfStep cursor C nfCandidate).1.used,x name=y name) :
    cnfLiteralNfPenalty cursor C nfCandidate x=cnfLiteralNfPenalty cursor C nfCandidate y := by
  have hw (i : Fin C.length) : x (C[i]).2=y (C[i]).2 :=
    hf _ (List.mem_append_left _ (hi C[i] (List.getElem_mem i.isLt)))
  have ha (j : Fin (cnfSourceAuxWidth C.length)) :
      x (pesFreshAuxLabels cursor.1.used (nfCandidate C.length cursor.1.counter) j)=
        y (pesFreshAuxLabels cursor.1.used (nfCandidate C.length cursor.1.counter) j) :=
    hf _ (List.mem_append_right _ (List.mem_ofFn.mpr ⟨j,rfl⟩))
  unfold cnfLiteralNfPenalty cnfNfNamedPenalty
  simp_rw [hw,ha]

theorem current_cnf_literal_nf_complete
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (original : String → Bool) (hn : 2≤C.length) (hi : ∀ p∈C,p.2∈cursor.1.used)
    (ho : CnfSourceClause C original) :
    ∃ x : String → Bool,(∀ name∈cursor.1.used,x name=original name) ∧
      cnfLiteralNfPenalty cursor C nfCandidate x=0 := by
  apply (current_cnf_nf_projected_zero hn cursor.1.used (nfCandidate C.length cursor.1.counter)
    (fun i => (C[i]).1) (fun i => (C[i]).2) original
    (fun i => hi C[i] (List.getElem_mem i.isLt))).mpr
  change CnfSourceClause (List.ofFn C.get) original
  simpa only [List.ofFn_get] using ho

theorem current_cnf_literal_head_penalty_frame
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (x y : String → Bool) (hi : ∀ p∈C,p.2∈cursor.1.used)
    (hf : ∀ name∈(cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate).1.used,x name=y name) :
    cnfLiteralHeadPenalty cursor C limit eqCandidate nfCandidate x=
      cnfLiteralHeadPenalty cursor C limit eqCandidate nfCandidate y := by
  have hm : ∀ name∈pesFreshName cursor.1.used (eqCandidate cursor.1.counter)::cursor.1.used,
      x name=y name := by
    intro name hn
    apply hf
    rw [current_cnf_literal_head_used]
    exact current_cnf_source_split_used_mono _ _ _ _ _ _ name hn
  dsimp only [cnfLiteralHeadPenalty]
  apply congrArg₂ (fun a b : Int => a+b)
  · exact current_cnf_binary_penalty_frame _ _ x y (hm _ List.mem_cons_self)
      (fun p hp => hm _ (List.mem_cons_of_mem _ (hi p (List.mem_of_mem_take hp))))
  · apply current_cnf_literal_nf_penalty_frame
    · intro p hp
      rcases List.mem_cons.mp hp with he | old
      · subst p;exact List.mem_cons_self
      · exact List.mem_cons_of_mem _ (hi p (List.mem_of_mem_take old))
    · exact hf

theorem current_cnf_literal_penalty_complete (limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (original : String → Bool) (hn : 2≤C.length) (hi : ∀ p∈C,p.2∈cursor.1.used)
    (ho : CnfSourceClause C original) :
    ∃ x : String → Bool,(∀ name∈cursor.1.used,x name=original name) ∧
      cnfLiteralPenalty limit hl eqCandidate nfCandidate cursor C x=0 := by
  by_cases hloop : limit<C.length
  · let eqname := pesFreshName cursor.1.used (eqCandidate cursor.1.counter)
    let middle := cnfSourceEqualitySolution C limit cursor.1.used (eqCandidate cursor.1.counter) original
    let eqcursor := (cnfEqualityCallerStep cursor.1 C limit (eqCandidate cursor.1.counter),cursor.2)
    let front := (true,eqname)::C.take (limit-1)
    let next := cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate
    let residual := cnfSourceSplitResidual cursor.1.used cursor.1.counter C limit eqCandidate
    have hmiddle := current_cnf_source_solution_head C limit cursor.1.used
      (eqCandidate cursor.1.counter) original hi
    have hfront : CnfSourceClause front middle := hmiddle front (List.mem_append_right _ (by simp [front,eqname]))
    have hnfront : 2≤front.length := by simp only [front,List.length_cons,List.length_take];omega
    have hifront : ∀ p∈front,p.2∈eqcursor.1.used := by
      intro p hp
      rcases List.mem_cons.mp hp with he | old
      · subst p;exact List.mem_cons_self
      · exact List.mem_cons_of_mem _ (hi p (List.mem_of_mem_take old))
    obtain ⟨y,hy,hny⟩ := current_cnf_literal_nf_complete eqcursor front nfCandidate middle hnfront hifront hfront
    have hyr : ∀ name∈eqname::cursor.1.used,y name=middle name := hy
    have hrowy : ∀ row∈cnfSourceSplitRows (C.take (limit-1)) eqname,CnfSourceClause row y := by
      intro row hr
      unfold CnfSourceClause
      rw [current_pes_split_signed_frame row y middle
        (fun p hp => hyr p.2 (current_cnf_source_head_reserved _ _ cursor.1.used
          (fun q hq => hi q (List.mem_of_mem_take hq)) row hr p hp))]
      exact hmiddle row hr
    have hby : cnfBinaryPenalty eqname (C.take (limit-1)) y=0 := by
      apply (current_cnf_binary_penalty_zero _ _ _).mpr
      intro p hp
      exact hrowy _ (List.mem_append_left _ (List.mem_map.mpr ⟨p,hp,rfl⟩))
    have hhy : cnfLiteralHeadPenalty cursor C limit eqCandidate nfCandidate y=0 := by
      change cnfBinaryPenalty eqname (C.take (limit-1)) y+cnfLiteralNfPenalty eqcursor front nfCandidate y=0
      rw [hby,hny,add_zero]
    have hires : ∀ p∈residual,p.2∈eqname::cursor.1.used := by
      intro p hp
      rcases List.mem_append.mp hp with old | fresh
      · exact List.mem_cons_of_mem _ (hi p (List.mem_of_mem_drop old))
      · have he : p=(false,eqname) := by simpa only [List.mem_singleton] using fresh
        subst p;exact List.mem_cons_self
    have hry : CnfSourceClause residual y := by
      unfold CnfSourceClause
      rw [current_pes_split_signed_frame residual y middle (fun p hp => hyr p.2 (hires p hp))]
      exact (current_cnf_source_solution_residual C limit cursor.1.used
        (eqCandidate cursor.1.counter) original hi).mpr ho
    have hnres : 2≤residual.length := by
      simp only [residual,cnfSourceSplitResidual,List.length_append,List.length_drop,List.length_singleton];omega
    have hinext : ∀ p∈residual,p.2∈next.1.used := by
      intro p hp
      rw [current_cnf_literal_head_used]
      exact current_cnf_source_split_used_mono _ _ _ _ _ _ p.2 (hires p hp)
    obtain ⟨x,hx,hzx⟩ := current_cnf_literal_penalty_complete limit hl eqCandidate nfCandidate next residual y hnres hinext hry
    refine ⟨x,?_,?_⟩
    · intro name hname
      have hnext : name∈next.1.used := by
        rw [current_cnf_literal_head_used]
        exact current_cnf_source_split_used_mono _ _ _ _ _ _ name (List.mem_cons_of_mem _ hname)
      exact (hx name hnext).trans ((hyr name (List.mem_cons_of_mem _ hname)).trans
        (current_cnf_source_solution_frame C limit cursor.1.used (eqCandidate cursor.1.counter) original name hname))
    · rw [cnfLiteralPenalty,ite_eq_left hloop]
      rw [current_cnf_literal_head_penalty_frame cursor C limit eqCandidate nfCandidate x y hi hx,hhy]
      simpa only [zero_add] using hzx
  · obtain ⟨x,hx,hz⟩ := current_cnf_literal_nf_complete cursor C nfCandidate original hn hi ho
    refine ⟨x,hx,?_⟩
    rw [cnfLiteralPenalty,ite_eq_right hloop]
    exact hz
termination_by C.length
decreasing_by
  simp only [cnfSourceSplitResidual,List.length_append,List.length_drop,List.length_singleton]
  omega

theorem current_cnf_literal_penalty_projected (limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (original : String → Bool) (hn : 2≤C.length) (hi : ∀ p∈C,p.2∈cursor.1.used) :
    (∃ x : String → Bool,(∀ name∈cursor.1.used,x name=original name) ∧
      cnfLiteralPenalty limit hl eqCandidate nfCandidate cursor C x=0) ↔ CnfSourceClause C original := by
  constructor
  · rintro ⟨x,hx,hz⟩
    have hs := current_cnf_literal_penalty_sound limit hl eqCandidate nfCandidate cursor C x hn hz
    unfold CnfSourceClause at hs ⊢
    rw [current_pes_split_signed_frame C x original (fun p hp => hx p.2 (hi p hp))] at hs
    exact hs
  · exact current_cnf_literal_penalty_complete limit hl eqCandidate nfCandidate cursor C original hn hi

end CryptoQUBO
