module
public import CryptoQUBO.CurrentPesLiteralFamilyDomain
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_pes_literal_named_caller_append (state : PesTaggedCallerState)
    (first rest : List PesLiteralCallerOperation) (initial : PesNamedSparseState String) :
    pesLiteralNamedCallerRun state (first++rest) initial=
      pesLiteralNamedCallerRun (pesLiteralNamedCallerRun state first initial).1 rest
        (pesLiteralNamedCallerRun state first initial).2 := by
  exact List.foldl_append

theorem current_pes_literal_family_joint_separation (limit : Nat)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    (state : PesTaggedCallerState) (rows : List (List (Bool × String)))
    (operations : List PesLiteralCallerOperation)
    (trace : PesLiteralParityFamilyTrace limit eqCandidate nfCandidate state rows operations)
    (seeds : List String) (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations)
    (hp : PesLiteralOperationsPositive operations) (hi : ∀ row∈rows,∀ p∈row,p.2∈state.used) :
    let names := pesLiteralPhysicalInventoryNames state operations
    let calls := pesLiteralJointCalls state operations seeds h ha hp
    let reserved := (state.used++pesLiteralEqualityAllocatedNames state operations).toFinset
    (∀ slot,pesJointAuxName names calls slot∉reserved) ∧
      Function.Injective (pesJointAuxName names calls) ∧
      (∀ i j,names ((calls i).inputs j)∈reserved) := by
  dsimp only
  refine ⟨?_,current_pes_literal_joint_aux_name_injective state operations seeds h ha hp,?_⟩
  · intro slot hm
    exact current_pes_literal_joint_aux_reserved_disjoint state operations seeds h ha hp slot
      (List.mem_toFinset.mp hm)
  · intro i j
    rw [show pesLiteralPhysicalInventoryNames state operations
        ((pesLiteralJointCalls state operations seeds h ha hp i).inputs j)=
        ((pesLiteralRecordedNfCalls state operations).get i).2.wires
          (Fin.cast (current_pes_literal_joint_calls_arity state operations seeds h ha hp i) j) from
      current_pes_literal_joint_call_input_name _ _ _ _ _ j]
    apply List.mem_toFinset.mpr
    exact current_pes_literal_family_nf_wires_reserved limit eqCandidate nfCandidate trace
      state.used hi _ (List.get_mem _ _) _

-- A single global sparse store, one allocator history and one existential
-- assignment serve every original row. The family may be empty.
theorem current_pes_literal_family_sequential_projected_energy (limit : Nat)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    (state : PesTaggedCallerState) (rows : List (List (Bool × String)))
    (operations : List PesLiteralCallerOperation)
    (trace : PesLiteralParityFamilyTrace limit eqCandidate nfCandidate state rows operations)
    (seeds : List String) (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations)
    (hp : PesLiteralOperationsPositive operations)
    (initial : PesNamedSparseState String) (original : String → Bool) (base : Finset String)
    (hb : ∀ name∈base,name∈state.used) (hi : ∀ row∈rows,∀ p∈row,p.2∈base)
    (hs : ∀ a b,(initial.entries (a,b)).getD 0≠0 → a∈base ∧ b∈base) :
    let names := pesLiteralPhysicalInventoryNames state operations
    (∃ x : String → Bool,(∀ name∈base,x name=original name) ∧
      pesNamedFiniteEnergy names (pesLiteralNamedCallerRun state operations initial).2 x=
        pesNamedFiniteEnergy names initial original) ↔
      ∀ row∈rows,pesCallerSignedCount row original%2=1 := by
  dsimp only
  have facts := current_pes_literal_family_joint_separation limit eqCandidate nfCandidate
    state rows operations trace seeds h ha hp (fun row hr p hp => hb _ (hi row hr p hp))
  have hbr : base⊆(state.used++pesLiteralEqualityAllocatedNames state operations).toFinset := by
    intro name hn
    exact List.mem_toFinset.mpr (List.mem_append_left _ (hb name hn))
  rw [current_pes_literal_named_caller_run,
    ←current_pes_literal_joint_named_sparse_run state operations seeds h ha hp initial,
    current_pes_joint_projected_zero_set _ _ initial original base _ hbr hs facts.1 facts.2.1 facts.2.2]
  simp_rw [current_pes_parity_trace_joint_relations _ _ _
    (current_pes_literal_joint_calls_input_rows state operations seeds h ha hp)]
  exact current_pes_literal_family_projected_rows limit eqCandidate nfCandidate trace
    seeds h ha original base hb hi

theorem current_pes_literal_family_sequential_finite_projected_energy (limit : Nat)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    (state : PesTaggedCallerState) (rows : List (List (Bool × String)))
    (operations : List PesLiteralCallerOperation)
    (trace : PesLiteralParityFamilyTrace limit eqCandidate nfCandidate state rows operations)
    (seeds : List String) (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations)
    (hp : PesLiteralOperationsPositive operations)
    (initial : PesNamedSparseState String) (original : String → Bool) (base : Finset String)
    (hb : ∀ name∈base,name∈state.used) (hi : ∀ row∈rows,∀ p∈row,p.2∈base)
    (hs : ∀ a b,(initial.entries (a,b)).getD 0≠0 → a∈base ∧ b∈base) :
    let names := pesLiteralPhysicalInventoryNames state operations
    (∃ x : Assignment (pesLiteralPhysicalInventory state operations).card,
      (∀ i,names i∈base → x i=original (names i)) ∧
      pesSparseStateEnergy (pesNamedStatePullback names
        (pesLiteralNamedCallerRun state operations initial).2) x=
          pesNamedFiniteEnergy names initial original) ↔
      ∀ row∈rows,pesCallerSignedCount row original%2=1 := by
  dsimp only
  let names := pesLiteralPhysicalInventoryNames state operations
  have he := current_pes_literal_family_sequential_projected_energy limit eqCandidate nfCandidate
    state rows operations trace seeds h ha hp initial original base hb hi hs
  constructor
  · rintro ⟨x,hx,henergy⟩
    apply he.mp
    refine ⟨pesJointPhysicalSolution names original x,
      current_pes_joint_physical_frame names original x base hx,?_⟩
    rw [current_pes_joint_physical_energy]
    exact henergy
  · intro hr
    obtain ⟨x,hx,henergy⟩ := he.mpr hr
    refine ⟨fun i => x (names i),fun i hn => hx (names i) hn,?_⟩
    rw [←current_pes_named_energy_pullback]
    exact henergy

-- Successful caller-domain hypotheses are derived for every finite trace;
-- no global minimum split limit is imposed on an already supplied trace.
theorem current_pes_literal_family_derived_domain_energy (limit : Nat)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    (state : PesTaggedCallerState) (rows : List (List (Bool × String)))
    (operations : List PesLiteralCallerOperation)
    (trace : PesLiteralParityFamilyTrace limit eqCandidate nfCandidate state rows operations)
    (seeds : List String) (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : ∀ row∈rows,∀ p∈row,p.2∈
      pesTaggedAvailableNames state.dictionary.values state.dictionary.keys seeds)
    (hn : ∀ row∈rows,1≤row.length)
    (initial : PesNamedSparseState String) (original : String → Bool) (base : Finset String)
    (hb : ∀ name∈base,name∈state.used) (hi : ∀ row∈rows,∀ p∈row,p.2∈base)
    (hs : ∀ a b,(initial.entries (a,b)).getD 0≠0 → a∈base ∧ b∈base) :
    let names := pesLiteralPhysicalInventoryNames state operations
    (∃ x : Assignment (pesLiteralPhysicalInventory state operations).card,
      (∀ i,names i∈base → x i=original (names i)) ∧
      pesSparseStateEnergy (pesNamedStatePullback names
        (pesLiteralNamedCallerRun state operations initial).2) x=
          pesNamedFiniteEnergy names initial original) ↔
      ∀ row∈rows,pesCallerSignedCount row original%2=1 := by
  exact current_pes_literal_family_sequential_finite_projected_energy limit eqCandidate nfCandidate
    state rows operations trace seeds h
    (current_pes_literal_family_available limit eqCandidate nfCandidate trace seeds h ha)
    (current_pes_literal_family_positive limit eqCandidate nfCandidate trace hn)
    initial original base hb hi hs

end CryptoQUBO
