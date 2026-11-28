module
public import CryptoQUBO.CurrentCnfLiteralCompleteness
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_literal_nf_sparse_energy {N : Nat} (names : Fin N ↪o String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (x : String → Bool) (hi : ∀ p∈C,p.2∈cursor.1.used)
    (hc : ∀ name∈(cnfLiteralNfStep cursor C nfCandidate).1.used,∃ i,names i=name) :
    pesNamedFiniteEnergy names (cnfLiteralNfStep cursor C nfCandidate).2 x=
      pesNamedFiniteEnergy names cursor.2 x+cnfLiteralNfPenalty cursor C nfCandidate x := by
  classical
  have hw (i : Fin C.length) : ∃ v,names v=(C[i]).2 :=
    hc _ (List.mem_append_left _ (hi C[i] (List.getElem_mem i.isLt)))
  have ha (j : Fin (cnfSourceAuxWidth C.length)) :
      ∃ v,names v=pesFreshAuxLabels cursor.1.used (nfCandidate C.length cursor.1.counter) j :=
    hc _ (List.mem_append_right _ (List.mem_ofFn.mpr ⟨j,rfl⟩))
  exact current_cnf_nf_sparse_energy names cursor.1.used (nfCandidate C.length cursor.1.counter)
    (fun i => (C[i]).1) (fun i => (C[i]).2) (fun i => (hw i).choose) (fun j => (ha j).choose)
    (fun i => (hw i).choose_spec) (fun j => (ha j).choose_spec) cursor.2 x

theorem current_cnf_literal_head_sparse_energy {N : Nat} (names : Fin N ↪o String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (x : String → Bool) (hi : ∀ p∈C,p.2∈cursor.1.used)
    (hc : ∀ name∈(cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate).1.used,∃ i,names i=name) :
    pesNamedFiniteEnergy names (cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate).2 x=
      pesNamedFiniteEnergy names cursor.2 x+cnfLiteralHeadPenalty cursor C limit eqCandidate nfCandidate x := by
  let eqname := pesFreshName cursor.1.used (eqCandidate cursor.1.counter)
  let middle := cnfEqualityCallerStep cursor.1 C limit (eqCandidate cursor.1.counter)
  let binary := cnfBinaryLoop eqname (C.take (limit-1)) cursor.2
  have hm : ∀ name∈eqname::cursor.1.used,∃ i,names i=name := by
    intro name hn
    apply hc
    rw [current_cnf_literal_head_used]
    exact current_cnf_source_split_used_mono _ _ _ _ _ _ name hn
  have hb := current_cnf_binary_loop_energy names eqname (C.take (limit-1)) cursor.2 x
    (hm eqname List.mem_cons_self)
    (fun p hp => hm p.2 (List.mem_cons_of_mem _ (hi p (List.mem_of_mem_take hp))))
  have hf := current_cnf_literal_nf_sparse_energy names (middle,binary)
    ((true,eqname)::C.take (limit-1)) nfCandidate x
    (by
      intro p hp
      rcases List.mem_cons.mp hp with he | old
      · subst p;exact List.mem_cons_self
      · exact List.mem_cons_of_mem _ (hi p (List.mem_of_mem_take old))) hc
  change pesNamedFiniteEnergy names (cnfLiteralNfStep (middle,binary)
    ((true,eqname)::C.take (limit-1)) nfCandidate).2 x=_
  rw [hf,hb]
  change _=pesNamedFiniteEnergy names cursor.2 x+
    (cnfBinaryPenalty eqname (C.take (limit-1)) x+
      cnfLiteralNfPenalty (middle,cursor.2) ((true,eqname)::C.take (limit-1)) nfCandidate x)
  exact add_assoc _ _ _

theorem current_cnf_literal_execution_sparse_energy {N : Nat} (names : Fin N ↪o String)
    (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (x : String → Bool) (hi : ∀ p∈C,p.2∈cursor.1.used)
    (hc : ∀ name∈(cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C).1.used,∃ i,names i=name) :
    pesNamedFiniteEnergy names (cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C).2 x=
      pesNamedFiniteEnergy names cursor.2 x+cnfLiteralPenalty limit hl eqCandidate nfCandidate cursor C x := by
  rw [cnfLiteralExecute] at hc ⊢
  rw [cnfLiteralPenalty]
  split_ifs at hc ⊢ with hloop
  · let next := cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate
    let residual := cnfSourceSplitResidual cursor.1.used cursor.1.counter C limit eqCandidate
    have hn : ∀ name∈next.1.used,∃ i,names i=name := by
      intro name hm
      exact hc name (current_cnf_literal_execution_used_mono limit hl eqCandidate nfCandidate next residual name hm)
    have hr : ∀ p∈residual,p.2∈next.1.used := by
      intro p hp
      rw [current_cnf_literal_head_used]
      apply current_cnf_source_split_used_mono
      rcases List.mem_append.mp hp with old | fresh
      · exact List.mem_cons_of_mem _ (hi p (List.mem_of_mem_drop old))
      · have he : p=(false,pesFreshName cursor.1.used (eqCandidate cursor.1.counter)) := by simpa using fresh
        subst p;exact List.mem_cons_self
    rw [current_cnf_literal_execution_sparse_energy names limit hl eqCandidate nfCandidate next residual x hr hc,
      current_cnf_literal_head_sparse_energy names cursor C limit eqCandidate nfCandidate x hi hn]
    exact add_assoc _ _ _
  · exact current_cnf_literal_nf_sparse_energy names cursor C nfCandidate x hi hc
termination_by C.length
decreasing_by
  simp only [cnfSourceSplitResidual,List.length_append,List.length_drop,List.length_singleton]
  omega

def cnfLiteralPhysicalInventory (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String)) : Finset String :=
  (cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C).1.used.toFinset

noncomputable def cnfLiteralPhysicalNames (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String)) :
    Fin (cnfLiteralPhysicalInventory limit hl eqCandidate nfCandidate cursor C).card ↪o String :=
  (cnfLiteralPhysicalInventory limit hl eqCandidate nfCandidate cursor C).orderEmbOfFin rfl

theorem current_cnf_literal_inventory_covers (limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (name : String) (hn : name∈(cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C).1.used) :
    ∃ i,cnfLiteralPhysicalNames limit hl eqCandidate nfCandidate cursor C i=name := by
  have hm : name∈cnfLiteralPhysicalInventory limit hl eqCandidate nfCandidate cursor C :=
    List.mem_toFinset.mpr hn
  have hr : name∈Set.range (cnfLiteralPhysicalNames limit hl eqCandidate nfCandidate cursor C) := by
    simpa only [cnfLiteralPhysicalNames,Finset.range_orderEmbOfFin,Finset.mem_coe] using hm
  exact hr

theorem current_cnf_literal_concrete_sparse_energy (limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (x : String → Bool) (hi : ∀ p∈C,p.2∈cursor.1.used) :
    let names := cnfLiteralPhysicalNames limit hl eqCandidate nfCandidate cursor C
    pesNamedFiniteEnergy names (cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C).2 x=
      pesNamedFiniteEnergy names cursor.2 x+cnfLiteralPenalty limit hl eqCandidate nfCandidate cursor C x :=
  current_cnf_literal_execution_sparse_energy _ limit hl eqCandidate nfCandidate cursor C x hi
    (current_cnf_literal_inventory_covers limit hl eqCandidate nfCandidate cursor C)

theorem current_cnf_literal_concrete_sparse_nonnegative (limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (x : String → Bool) (hn : 2≤C.length) (hi : ∀ p∈C,p.2∈cursor.1.used) :
    let names := cnfLiteralPhysicalNames limit hl eqCandidate nfCandidate cursor C
    pesNamedFiniteEnergy names cursor.2 x≤
      pesNamedFiniteEnergy names (cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C).2 x := by
  dsimp only
  rw [current_cnf_literal_concrete_sparse_energy limit hl eqCandidate nfCandidate cursor C x hi]
  have h := current_cnf_literal_penalty_nonnegative limit hl eqCandidate nfCandidate cursor C x hn
  omega

theorem current_cnf_literal_concrete_sparse_projected_zero (limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (original : String → Bool) (hn : 2≤C.length) (hi : ∀ p∈C,p.2∈cursor.1.used) :
    let names := cnfLiteralPhysicalNames limit hl eqCandidate nfCandidate cursor C
    (∃ x : String → Bool,(∀ name∈cursor.1.used,x name=original name) ∧
      pesNamedFiniteEnergy names (cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C).2 x=
        pesNamedFiniteEnergy names cursor.2 x) ↔ CnfSourceClause C original := by
  dsimp only
  simp only [current_cnf_literal_concrete_sparse_energy limit hl eqCandidate nfCandidate cursor C _ hi,
    add_eq_left]
  exact current_cnf_literal_penalty_projected limit hl eqCandidate nfCandidate cursor C original hn hi

theorem current_cnf_literal_inventory_initial_support (limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (hs : ∀ a b,(cursor.2.entries (a,b)).getD 0≠0 → a∈cursor.1.used ∧ b∈cursor.1.used)
    (a b : String) (hne : (cursor.2.entries (a,b)).getD 0≠0) :
    (∃ i,cnfLiteralPhysicalNames limit hl eqCandidate nfCandidate cursor C i=a) ∧
      (∃ i,cnfLiteralPhysicalNames limit hl eqCandidate nfCandidate cursor C i=b) := by
  obtain ⟨ha,hb⟩ := hs a b hne
  exact ⟨current_cnf_literal_inventory_covers limit hl eqCandidate nfCandidate cursor C a
    (current_cnf_literal_execution_used_mono limit hl eqCandidate nfCandidate cursor C a ha),
    current_cnf_literal_inventory_covers limit hl eqCandidate nfCandidate cursor C b
    (current_cnf_literal_execution_used_mono limit hl eqCandidate nfCandidate cursor C b hb)⟩

theorem current_cnf_literal_concrete_sparse_projected_energy (limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (original : String → Bool) (hn : 2≤C.length) (hi : ∀ p∈C,p.2∈cursor.1.used)
    (hs : ∀ a b,(cursor.2.entries (a,b)).getD 0≠0 → a∈cursor.1.used ∧ b∈cursor.1.used) :
    let names := cnfLiteralPhysicalNames limit hl eqCandidate nfCandidate cursor C
    (∃ x : String → Bool,(∀ name∈cursor.1.used,x name=original name) ∧
      pesNamedFiniteEnergy names (cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C).2 x=
        pesNamedFiniteEnergy names cursor.2 original) ↔ CnfSourceClause C original := by
  dsimp only
  have hz := current_cnf_literal_concrete_sparse_projected_zero limit hl eqCandidate nfCandidate cursor C original hn hi
  dsimp only at hz
  rw [←hz]
  constructor <;> rintro ⟨x,hx,he⟩ <;> refine ⟨x,hx,?_⟩
  · rw [current_pes_named_initial_energy_frame _ cursor.2 cursor.1.used x original hs hx]
    exact he
  · rw [←current_pes_named_initial_energy_frame _ cursor.2 cursor.1.used x original hs hx]
    exact he

end CryptoQUBO
