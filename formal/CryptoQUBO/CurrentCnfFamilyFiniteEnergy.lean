module
public import CryptoQUBO.CurrentCnfFamilySparseEnergy
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Every finite Boolean auxiliary assignment is admitted on the left; no
-- preselected reconstruction bits are assumed in the finite encoding theorem.
theorem current_cnf_family_finite_projected_energy (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String)))
    (original : String → Bool) (hn : ∀ C∈rows,2≤C.length)
    (hi : ∀ C∈rows,∀ p∈C,p.2∈cursor.1.used)
    (hs : ∀ a b,(cursor.2.entries (a,b)).getD 0≠0 → a∈cursor.1.used ∧ b∈cursor.1.used) :
    let names := cnfFamilyPhysicalNames limit hl eqCandidate nfCandidate cursor rows
    (∃ x : Assignment (cnfFamilyInventory limit hl eqCandidate nfCandidate cursor rows).card,
      (∀ i,names i∈cursor.1.used → x i=original (names i)) ∧
      pesSparseStateEnergy (pesNamedStatePullback names
        (cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows).2) x=
        pesNamedFiniteEnergy names cursor.2 original) ↔ ∀ C∈rows,CnfSourceClause C original := by
  dsimp only
  let names := cnfFamilyPhysicalNames limit hl eqCandidate nfCandidate cursor rows
  have hnamed := current_cnf_family_concrete_projected_energy limit hl eqCandidate nfCandidate cursor rows original hn hi hs
  dsimp only at hnamed
  constructor
  · rintro ⟨x,hx,he⟩
    have hf : ∀ name∈cursor.1.used,pesJointPhysicalSolution names original x name=original name := by
      intro name hn
      exact current_pes_joint_physical_frame names original x cursor.1.used.toFinset
        (fun i hi => hx i (List.mem_toFinset.mp hi)) name (List.mem_toFinset.mpr hn)
    have he' : pesNamedFiniteEnergy names (cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows).2
        (pesJointPhysicalSolution names original x)=pesNamedFiniteEnergy names cursor.2 original := by
      rw [current_pes_joint_physical_energy]
      exact he
    exact hnamed.mp ⟨pesJointPhysicalSolution names original x,hf,he'⟩
  · intro ho
    obtain ⟨x,hx,he⟩ := hnamed.mpr ho
    refine ⟨(fun i => x (names i)),(fun i hi => hx (names i) hi),?_⟩
    rw [current_pes_named_energy_pullback] at he
    exact he

theorem current_cnf_family_ordered_finite_witness (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String)))
    (hn : ∀ C∈rows,2≤C.length) (hi : ∀ C∈rows,∀ p∈C,p.2∈cursor.1.used)
    (hk : ∀ key∈cursor.1.dictionary.keys,key∈cursor.1.used)
    (seed completed : String → Option Bool)
    (hp : pesTaggedRun cursor.1.dictionary.values cursor.1.dictionary.keys seed=some completed)
    (hs : ∀ C∈rows,∀ p∈C,completed p.2=some ((completed p.2).getD false)) :
    let next := cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows
    let names := cnfFamilyPhysicalNames limit hl eqCandidate nfCandidate cursor rows
    (∃ final,pesTaggedRun next.1.dictionary.values next.1.dictionary.keys seed=some final ∧
      (∀ name∈cursor.1.used,final name=completed name) ∧
      pesSparseStateEnergy (pesNamedStatePullback names next.2) (fun i => (final (names i)).getD false)=
        pesSparseStateEnergy (pesNamedStatePullback names cursor.2) (fun i => (final (names i)).getD false)) ↔
      ∀ C∈rows,CnfSourceClause C (fun name => (completed name).getD false) := by
  have he := current_cnf_family_ordered_sparse_zero limit hl eqCandidate nfCandidate cursor rows hn hi hk seed completed hp hs
  dsimp only at he ⊢
  simpa only [current_pes_named_energy_pullback] using he

theorem current_cnf_family_ready_ordered_finite_witness (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String)))
    (hn : ∀ C∈rows,2≤C.length) (seeds : List String)
    (h : PesTaggedReady cursor.1.dictionary seeds cursor.1.used)
    (ha : ∀ C∈rows,∀ p∈C,p.2∈pesTaggedAvailableNames cursor.1.dictionary.values cursor.1.dictionary.keys seeds)
    (seed : String → Option Bool) (hs : PesSolutionAvailable seeds seed) :
    let completed := pesTaggedReferenceRun cursor.1.dictionary.values cursor.1.dictionary.keys seed
    let next := cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows
    let names := cnfFamilyPhysicalNames limit hl eqCandidate nfCandidate cursor rows
    (∃ final,pesTaggedRun next.1.dictionary.values next.1.dictionary.keys seed=some final ∧
      (∀ name∈cursor.1.used,final name=completed name) ∧
      pesSparseStateEnergy (pesNamedStatePullback names next.2) (fun i => (final (names i)).getD false)=
        pesSparseStateEnergy (pesNamedStatePullback names cursor.2) (fun i => (final (names i)).getD false)) ↔
      ∀ C∈rows,CnfSourceClause C (fun name => (completed name).getD false) := by
  dsimp only
  have hi : ∀ C∈rows,∀ p∈C,p.2∈cursor.1.used := by
    intro C hC p hp
    have hm := current_pes_tagged_available_names_bound cursor.1.dictionary.values cursor.1.dictionary.keys seeds p.2 (ha C hC p hp)
    rcases List.mem_append.mp hm with root | key
    · exact h.seedsReserved p.2 root
    · exact h.keysReserved p.2 key
  have hp := current_pes_tagged_ordered_run_exact cursor.1.dictionary.values cursor.1.dictionary.keys seeds seed h.ordered hs
  have hd := current_pes_tagged_available_names_domain cursor.1.dictionary.values cursor.1.dictionary.keys seeds seed hs
  exact current_cnf_family_ordered_finite_witness limit hl eqCandidate nfCandidate cursor rows hn hi h.keysReserved
    seed _ hp (fun C hC p hp => current_pes_partial_completion_available _ _ hd p.2 (ha C hC p hp))

end CryptoQUBO
