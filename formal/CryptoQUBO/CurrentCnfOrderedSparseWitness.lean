module
public import CryptoQUBO.CurrentCnfHeadOrderedWitness
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_literal_ordered_zero_witness (limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (hn : 2≤C.length) (hi : ∀ p∈C,p.2∈cursor.1.used)
    (hk : ∀ key∈cursor.1.dictionary.keys,key∈cursor.1.used)
    (seed completed : String → Option Bool)
    (hp : pesTaggedRun cursor.1.dictionary.values cursor.1.dictionary.keys seed=some completed)
    (hs : ∀ p∈C,completed p.2=some ((completed p.2).getD false))
    (ho : CnfSourceClause C (fun name => (completed name).getD false)) :
    let next := cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C
    ∃ final,pesTaggedRun next.1.dictionary.values next.1.dictionary.keys seed=some final ∧
      (∀ name∈cursor.1.used,final name=completed name) ∧
      cnfLiteralPenalty limit hl eqCandidate nfCandidate cursor C (fun name => (final name).getD false)=0 := by
  dsimp only
  by_cases hloop : limit<C.length
  · obtain ⟨middle,hm,hframe,hh,hsres,hres⟩ := current_cnf_literal_head_ordered_witness
      cursor C limit hl hloop eqCandidate nfCandidate hi hk seed completed hp hs
    let next := cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate
    let residual := cnfSourceSplitResidual cursor.1.used cursor.1.counter C limit eqCandidate
    have hnres : 2≤residual.length := by
      simp only [residual,cnfSourceSplitResidual,List.length_append,List.length_drop,List.length_singleton];omega
    have hires : ∀ p∈residual,p.2∈next.1.used := by
      intro p hp
      rw [current_cnf_literal_head_used]
      apply current_cnf_source_split_used_mono
      rcases List.mem_append.mp hp with old | fresh
      · exact List.mem_cons_of_mem _ (hi p (List.mem_of_mem_drop old))
      · have he : p=(false,pesFreshName cursor.1.used (eqCandidate cursor.1.counter)) := by simpa using fresh
        subst p;exact List.mem_cons_self
    obtain ⟨final,hfinal,hff,hzero⟩ := current_cnf_literal_ordered_zero_witness limit hl eqCandidate nfCandidate
      next residual hnres hires (current_cnf_literal_head_keys_reserved cursor C limit eqCandidate nfCandidate hk)
      seed middle hm hsres (hres.mpr ho)
    refine ⟨final,?_,?_,?_⟩
    · rw [cnfLiteralExecute,ite_eq_left hloop]
      exact hfinal
    · intro name hname
      have hnext : name∈next.1.used := by
        rw [current_cnf_literal_head_used]
        exact current_cnf_source_split_used_mono _ _ _ _ _ _ name (List.mem_cons_of_mem _ hname)
      exact (hff name hnext).trans (hframe name hname)
    · rw [cnfLiteralPenalty,ite_eq_left hloop]
      have hbool : ∀ name∈next.1.used,(final name).getD false=(middle name).getD false := by
        intro name hn;rw [hff name hn]
      rw [current_cnf_literal_head_penalty_frame cursor C limit eqCandidate nfCandidate _ _ hi hbool,hh]
      simpa only [zero_add] using hzero
  · obtain ⟨final,hfinal,hframe,hzero⟩ := current_cnf_nf_coupled_reconstruction_inputs hn cursor.1
      (nfCandidate C.length cursor.1.counter) (fun i => (C[i]).1) (fun i => (C[i]).2)
      (fun name => (completed name).getD false)
      (fun i => hi C[i] (List.getElem_mem i.isLt)) hk seed completed hp
      (fun i => hs C[i] (List.getElem_mem i.isLt))
      (by change CnfSourceClause (List.ofFn C.get) _;simpa only [List.ofFn_get] using ho)
    refine ⟨final,?_,hframe,?_⟩
    · rw [cnfLiteralExecute,ite_eq_right hloop]
      exact hfinal
    · rw [cnfLiteralPenalty,ite_eq_right hloop]
      exact hzero
termination_by C.length
decreasing_by
  simp only [cnfSourceSplitResidual,List.length_append,List.length_drop,List.length_singleton]
  omega

theorem current_cnf_literal_ordered_sparse_witness (limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (hn : 2≤C.length) (hi : ∀ p∈C,p.2∈cursor.1.used)
    (hk : ∀ key∈cursor.1.dictionary.keys,key∈cursor.1.used)
    (seed completed : String → Option Bool)
    (hp : pesTaggedRun cursor.1.dictionary.values cursor.1.dictionary.keys seed=some completed)
    (hs : ∀ p∈C,completed p.2=some ((completed p.2).getD false)) :
    let next := cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C
    let names := cnfLiteralPhysicalNames limit hl eqCandidate nfCandidate cursor C
    (∃ final,pesTaggedRun next.1.dictionary.values next.1.dictionary.keys seed=some final ∧
      (∀ name∈cursor.1.used,final name=completed name) ∧
      pesNamedFiniteEnergy names next.2 (fun name => (final name).getD false)=
        pesNamedFiniteEnergy names cursor.2 (fun name => (final name).getD false)) ↔
      CnfSourceClause C (fun name => (completed name).getD false) := by
  dsimp only
  constructor
  · rintro ⟨final,hfinal,hframe,he⟩
    have henergy := current_cnf_literal_concrete_sparse_energy limit hl eqCandidate nfCandidate cursor C
      (fun name => (final name).getD false) hi
    dsimp only at henergy
    have hz : cnfLiteralPenalty limit hl eqCandidate nfCandidate cursor C
        (fun name => (final name).getD false)=0 := by omega
    have hc := current_cnf_literal_penalty_sound limit hl eqCandidate nfCandidate cursor C
      (fun name => (final name).getD false) hn hz
    unfold CnfSourceClause at hc ⊢
    rw [current_pes_split_signed_frame C _ (fun name => (completed name).getD false)
      (fun p hp => by rw [hframe p.2 (hi p hp)])] at hc
    exact hc
  · intro ho
    obtain ⟨final,hfinal,hframe,hzero⟩ := current_cnf_literal_ordered_zero_witness limit hl eqCandidate nfCandidate
      cursor C hn hi hk seed completed hp hs ho
    refine ⟨final,hfinal,hframe,?_⟩
    have henergy := current_cnf_literal_concrete_sparse_energy limit hl eqCandidate nfCandidate cursor C
      (fun name => (final name).getD false) hi
    dsimp only at henergy
    rw [hzero,add_zero] at henergy
    exact henergy

theorem current_cnf_literal_ordered_sparse_initial_energy (limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (hn : 2≤C.length) (hi : ∀ p∈C,p.2∈cursor.1.used)
    (hk : ∀ key∈cursor.1.dictionary.keys,key∈cursor.1.used)
    (seed completed : String → Option Bool)
    (hp : pesTaggedRun cursor.1.dictionary.values cursor.1.dictionary.keys seed=some completed)
    (hs : ∀ p∈C,completed p.2=some ((completed p.2).getD false))
    (hstore : ∀ a b,(cursor.2.entries (a,b)).getD 0≠0 → a∈cursor.1.used ∧ b∈cursor.1.used) :
    let next := cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C
    let names := cnfLiteralPhysicalNames limit hl eqCandidate nfCandidate cursor C
    (∃ final,pesTaggedRun next.1.dictionary.values next.1.dictionary.keys seed=some final ∧
      (∀ name∈cursor.1.used,final name=completed name) ∧
      pesNamedFiniteEnergy names next.2 (fun name => (final name).getD false)=
        pesNamedFiniteEnergy names cursor.2 (fun name => (completed name).getD false)) ↔
      CnfSourceClause C (fun name => (completed name).getD false) := by
  dsimp only
  have hz := current_cnf_literal_ordered_sparse_witness limit hl eqCandidate nfCandidate cursor C hn hi hk seed completed hp hs
  dsimp only at hz
  rw [←hz]
  constructor <;> rintro ⟨final,hfinal,hframe,he⟩ <;> refine ⟨final,hfinal,hframe,?_⟩
  · rw [current_pes_named_initial_energy_frame _ cursor.2 cursor.1.used
      (fun name => (final name).getD false) (fun name => (completed name).getD false) hstore
      (fun name hn => by rw [hframe name hn])]
    exact he
  · rw [←current_pes_named_initial_energy_frame _ cursor.2 cursor.1.used (fun name => (final name).getD false)
      (fun name => (completed name).getD false) hstore (fun name hn => by rw [hframe name hn])]
    exact he

theorem current_cnf_literal_ready_ordered_sparse_witness (limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (hn : 2≤C.length) (seeds : List String)
    (h : PesTaggedReady cursor.1.dictionary seeds cursor.1.used)
    (ha : ∀ p∈C,p.2∈pesTaggedAvailableNames cursor.1.dictionary.values cursor.1.dictionary.keys seeds)
    (seed : String → Option Bool) (hs : PesSolutionAvailable seeds seed) :
    let completed := pesTaggedReferenceRun cursor.1.dictionary.values cursor.1.dictionary.keys seed
    let next := cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C
    let names := cnfLiteralPhysicalNames limit hl eqCandidate nfCandidate cursor C
    (∃ final,pesTaggedRun next.1.dictionary.values next.1.dictionary.keys seed=some final ∧
      (∀ name∈cursor.1.used,final name=completed name) ∧
      pesNamedFiniteEnergy names next.2 (fun name => (final name).getD false)=
        pesNamedFiniteEnergy names cursor.2 (fun name => (final name).getD false)) ↔
      CnfSourceClause C (fun name => (completed name).getD false) := by
  dsimp only
  have hi : ∀ p∈C,p.2∈cursor.1.used := by
    intro p hp
    have hm := current_pes_tagged_available_names_bound cursor.1.dictionary.values
      cursor.1.dictionary.keys seeds p.2 (ha p hp)
    rcases List.mem_append.mp hm with root | key
    · exact h.seedsReserved p.2 root
    · exact h.keysReserved p.2 key
  have hp := current_pes_tagged_ordered_run_exact cursor.1.dictionary.values cursor.1.dictionary.keys
    seeds seed h.ordered hs
  have hd := current_pes_tagged_available_names_domain cursor.1.dictionary.values cursor.1.dictionary.keys seeds seed hs
  exact current_cnf_literal_ordered_sparse_witness limit hl eqCandidate nfCandidate cursor C hn hi h.keysReserved
    seed _ hp (fun p hp => current_pes_partial_completion_available _ _ hd p.2 (ha p hp))

end CryptoQUBO
