module
public import CryptoQUBO.CurrentPesLiteralParityWireReservation
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- All fresh-name and input-separation premises are now derived from the actual
-- finite XOR caller trace, including its interleaved equality allocations.
theorem current_pes_literal_parity_joint_separation (limit : Nat)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    (state : PesTaggedCallerState) (C : List (Bool × String))
    (operations : List PesLiteralCallerOperation)
    (trace : PesLiteralParityTrace limit eqCandidate nfCandidate state C operations)
    (seeds : List String) (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations)
    (hp : PesLiteralOperationsPositive operations) (hi : ∀ p∈C,p.2∈state.used) :
    let names := pesLiteralPhysicalInventoryNames state operations
    let calls := pesLiteralJointCalls state operations seeds h ha hp
    let reserved := (state.used++pesLiteralEqualityAllocatedNames state operations).toFinset
    (∀ slot, pesJointAuxName names calls slot∉reserved) ∧
      Function.Injective (pesJointAuxName names calls) ∧
      (∀ i j, names ((calls i).inputs j)∈reserved) := by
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
    exact current_pes_literal_parity_nf_wires_reserved limit eqCandidate nfCandidate trace
      state.used hi _ (List.get_mem _ _) _

theorem current_pes_literal_parity_joint_aux_zero (limit : Nat)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    (state : PesTaggedCallerState) (C : List (Bool × String))
    (operations : List PesLiteralCallerOperation)
    (trace : PesLiteralParityTrace limit eqCandidate nfCandidate state C operations)
    (seeds : List String) (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations)
    (hp : PesLiteralOperationsPositive operations) (hi : ∀ p∈C,p.2∈state.used)
    (logical : String → Bool)
    (hr : ∀ i, PesJointNfRelation (pesLiteralPhysicalInventoryNames state operations)
      (pesLiteralJointCalls state operations seeds h ha hp i) logical) :
    let names := pesLiteralPhysicalInventoryNames state operations
    let calls := pesLiteralJointCalls state operations seeds h ha hp
    let solution := pesJointAuxSolution names calls logical
    (∀ name∈state.used++pesLiteralEqualityAllocatedNames state operations,
      solution name=logical name) ∧
    (∀ i, pesJointNfPenalty names (calls i) solution=0) := by
  have facts := current_pes_literal_parity_joint_separation limit eqCandidate nfCandidate
    state C operations trace seeds h ha hp hi
  constructor
  · intro name hn
    exact current_pes_joint_aux_frame _ _ logical _ facts.1 name (List.mem_toFinset.mpr hn)
  · intro i
    exact current_pes_joint_aux_zero _ _ logical _ facts.1 facts.2.1 facts.2.2 hr i

-- Exact sparse composition of the extracted calls. The remaining logical RHS
-- is explicit: this theorem does not silently promote it to the original row or
-- claim a heap/String/tuple-codec correspondence for the Python implementation.
theorem current_pes_literal_parity_joint_projected_zero_set (limit : Nat)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    (state : PesTaggedCallerState) (C : List (Bool × String))
    (operations : List PesLiteralCallerOperation)
    (trace : PesLiteralParityTrace limit eqCandidate nfCandidate state C operations)
    (seeds : List String) (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations)
    (hp : PesLiteralOperationsPositive operations) (hi : ∀ p∈C,p.2∈state.used)
    (initial : PesNamedSparseState String) (original : String → Bool)
    (hs : ∀ a b, (initial.entries (a,b)).getD 0≠0 → a∈state.used ∧ b∈state.used) :
    let names := pesLiteralPhysicalInventoryNames state operations
    let calls := pesLiteralJointCalls state operations seeds h ha hp
    (∃ x : String → Bool, (∀ name∈state.used,x name=original name) ∧
      pesNamedFiniteEnergy names (pesJointNfRun names initial (List.ofFn calls)) x=
        pesNamedFiniteEnergy names initial original) ↔
    (∃ logical : String → Bool, (∀ name∈state.used,logical name=original name) ∧
      ∀ i, PesJointNfRelation names (calls i) logical) := by
  have facts := current_pes_literal_parity_joint_separation limit eqCandidate nfCandidate
    state C operations trace seeds h ha hp hi
  have hb : state.used.toFinset⊆
      (state.used++pesLiteralEqualityAllocatedNames state operations).toFinset := by
    intro name hn
    exact List.mem_toFinset.mpr (List.mem_append_left _ (List.mem_toFinset.mp hn))
  have hs' : ∀ a b, (initial.entries (a,b)).getD 0≠0 →
      a∈state.used.toFinset ∧ b∈state.used.toFinset := by
    intro a b hab
    exact ⟨List.mem_toFinset.mpr (hs a b hab).1,List.mem_toFinset.mpr (hs a b hab).2⟩
  simpa only [List.mem_toFinset] using current_pes_joint_projected_zero_set
    (pesLiteralPhysicalInventoryNames state operations)
    (pesLiteralJointCalls state operations seeds h ha hp) initial original state.used.toFinset
    (state.used++pesLiteralEqualityAllocatedNames state operations).toFinset
    hb hs' facts.1 facts.2.1 facts.2.2

end CryptoQUBO
