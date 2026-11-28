module
public import CryptoQUBO.CurrentCnfEqualityRun
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_literal_head_keys_reserved
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (hk : ∀ key∈cursor.1.dictionary.keys,key∈cursor.1.used) :
    ∀ key∈(cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate).1.dictionary.keys,
      key∈(cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate).1.used := by
  apply current_cnf_nf_keys_reserved
  exact current_cnf_equality_keys_reserved _ _ _ _ hk

theorem current_cnf_literal_head_ordered_witness
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (limit : Nat) (hl : 3≤limit) (hloop : limit<C.length) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (hi : ∀ p∈C,p.2∈cursor.1.used) (hk : ∀ key∈cursor.1.dictionary.keys,key∈cursor.1.used)
    (seed completed : String → Option Bool)
    (hp : pesTaggedRun cursor.1.dictionary.values cursor.1.dictionary.keys seed=some completed)
    (hs : ∀ p∈C,completed p.2=some ((completed p.2).getD false)) :
    let next := cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate
    let residual := cnfSourceSplitResidual cursor.1.used cursor.1.counter C limit eqCandidate
    ∃ final,pesTaggedRun next.1.dictionary.values next.1.dictionary.keys seed=some final ∧
      (∀ name∈cursor.1.used,final name=completed name) ∧
      cnfLiteralHeadPenalty cursor C limit eqCandidate nfCandidate (fun name => (final name).getD false)=0 ∧
      (∀ p∈residual,final p.2=some ((final p.2).getD false)) ∧
      (CnfSourceClause residual (fun name => (final name).getD false) ↔
        CnfSourceClause C (fun name => (completed name).getD false)) := by
  dsimp only
  let eqname := pesFreshName cursor.1.used (eqCandidate cursor.1.counter)
  let middle := cnfEqualityCallerStep cursor.1 C limit (eqCandidate cursor.1.counter)
  let eqsol := cnfEqualityPartial C limit cursor.1.used (eqCandidate cursor.1.counter) completed
  let front := (true,eqname)::C.take (limit-1)
  let residual := cnfSourceSplitResidual cursor.1.used cursor.1.counter C limit eqCandidate
  have heq := current_cnf_equality_full_run cursor.1 C limit (by omega) (eqCandidate cursor.1.counter)
    hk seed completed hp (fun p hp => hs p (List.mem_of_mem_take hp))
  have hrows : ∀ row∈cnfSourceSplitRows (C.take (limit-1)) eqname,
      CnfSourceClause row (fun name => (eqsol name).getD false) := by
    rw [current_cnf_equality_partial_decode]
    exact current_cnf_source_solution_head C limit cursor.1.used (eqCandidate cursor.1.counter)
      (fun name => (completed name).getD false) hi
  have hfront : CnfSourceClause front (fun name => (eqsol name).getD false) :=
    hrows front (List.mem_append_right _ (by simp [front]))
  have hifront : ∀ p∈front,p.2∈middle.used := by
    intro p hp
    rcases List.mem_cons.mp hp with he | old
    · subst p;exact List.mem_cons_self
    · exact List.mem_cons_of_mem _ (hi p (List.mem_of_mem_take old))
  have hsfront : ∀ p∈front,eqsol p.2=some ((eqsol p.2).getD false) := by
    intro p hp
    rcases List.mem_cons.mp hp with he | old
    · subst p
      simp only [eqsol,eqname,current_cnf_equality_partial_lookup,Option.getD_some]
    · have hf := current_cnf_equality_partial_frame C limit cursor.1.used
        (eqCandidate cursor.1.counter) completed p.2 (hi p (List.mem_of_mem_take old))
      dsimp only [eqsol]
      rw [hf]
      exact hs p (List.mem_of_mem_take old)
  have hnfront : 2≤front.length := by
    simp only [front,List.length_cons,List.length_take];omega
  obtain ⟨final,hfinal,hframe,hzero⟩ := current_cnf_nf_coupled_reconstruction_inputs hnfront middle
    (nfCandidate front.length middle.counter) (fun i => (front[i]).1) (fun i => (front[i]).2)
    (fun name => (eqsol name).getD false)
    (fun i => hifront front[i] (List.getElem_mem i.isLt))
    (current_cnf_equality_keys_reserved _ _ _ _ hk) seed eqsol heq
    (fun i => hsfront front[i] (List.getElem_mem i.isLt))
    (by change CnfSourceClause (List.ofFn front.get) _;simpa only [List.ofFn_get] using hfront)
  have hff : ∀ name∈eqname::cursor.1.used,final name=eqsol name := hframe
  have hbool : ∀ name∈eqname::cursor.1.used,(final name).getD false=(eqsol name).getD false := by
    intro name hn;rw [hff name hn]
  have hbinary : cnfBinaryPenalty eqname (C.take (limit-1)) (fun name => (final name).getD false)=0 := by
    apply (current_cnf_binary_penalty_zero _ _ _).mpr
    intro p hp
    let row := cnfSourceImplicationRow eqname p
    have hr : row∈cnfSourceSplitRows (C.take (limit-1)) eqname :=
      List.mem_append_left _ (List.mem_map.mpr ⟨p,hp,rfl⟩)
    unfold CnfSourceClause
    rw [current_pes_split_signed_frame row _ (fun name => (eqsol name).getD false)
      (fun q hq => hbool q.2 (current_cnf_source_head_reserved _ _ cursor.1.used
        (fun q hq => hi q (List.mem_of_mem_take hq)) row hr q hq))]
    exact hrows row hr
  have hires : ∀ p∈residual,p.2∈eqname::cursor.1.used := by
    intro p hp
    rcases List.mem_append.mp hp with old | fresh
    · exact List.mem_cons_of_mem _ (hi p (List.mem_of_mem_drop old))
    · have he : p=(false,eqname) := by simpa using fresh
      subst p;exact List.mem_cons_self
  refine ⟨final,hfinal,?_,?_,?_,?_⟩
  · intro name hn
    exact (hff name (List.mem_cons_of_mem _ hn)).trans
      (current_cnf_equality_partial_frame C limit cursor.1.used (eqCandidate cursor.1.counter) completed name hn)
  · change cnfBinaryPenalty eqname (C.take (limit-1)) (fun name => (final name).getD false)+
      cnfNfNamedPenalty middle.used (nfCandidate front.length middle.counter)
        (fun i => (front[i]).1) (fun i => (front[i]).2) (fun name => (final name).getD false)=0
    rw [hbinary,hzero,add_zero]
  · intro p hp
    rw [hff p.2 (hires p hp)]
    rcases List.mem_append.mp hp with old | fresh
    · dsimp only [eqsol]
      rw [current_cnf_equality_partial_frame C limit cursor.1.used (eqCandidate cursor.1.counter)
        completed p.2 (hi p (List.mem_of_mem_drop old))]
      exact hs p (List.mem_of_mem_drop old)
    · have he : p=(false,eqname) := by simpa using fresh
      subst p;simp only [eqsol,eqname,current_cnf_equality_partial_lookup,Option.getD_some]
  · have he : CnfSourceClause residual (fun name => (final name).getD false) ↔
        CnfSourceClause residual (fun name => (eqsol name).getD false) := by
      unfold CnfSourceClause
      rw [current_pes_split_signed_frame residual _ (fun name => (eqsol name).getD false)
        (fun p hp => hbool p.2 (hires p hp))]
    rw [he,current_cnf_equality_partial_decode]
    exact current_cnf_source_solution_residual C limit cursor.1.used (eqCandidate cursor.1.counter)
      (fun name => (completed name).getD false) hi

end CryptoQUBO
