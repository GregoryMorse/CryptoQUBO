module
public import CryptoQUBO.CurrentPesLiteralJointRowCodec
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Actual sorted inventory, actual recorded calls and derived freshness/input
-- separation: no caller-to-row codec or auxiliary-disjointness premise remains.
theorem current_pes_literal_original_row_projected_energy (limit : Nat)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    (state : PesTaggedCallerState) (C : List (Bool × String))
    (operations : List PesLiteralCallerOperation)
    (trace : PesLiteralParityTrace limit eqCandidate nfCandidate state C operations)
    (seeds : List String) (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations)
    (hp : PesLiteralOperationsPositive operations)
    (initial : PesNamedSparseState String) (original : String → Bool) (base : Finset String)
    (hb : ∀ name∈base,name∈state.used) (hi : ∀ p∈C,p.2∈base)
    (hs : ∀ a b,(initial.entries (a,b)).getD 0≠0 → a∈base ∧ b∈base) :
    let names := pesLiteralPhysicalInventoryNames state operations
    let calls := pesLiteralJointCalls state operations seeds h ha hp
    (∃ x : String → Bool,(∀ name∈base,x name=original name) ∧
      pesNamedFiniteEnergy names (pesJointNfRun names initial (List.ofFn calls)) x=
        pesNamedFiniteEnergy names initial original) ↔ pesCallerSignedCount C original%2=1 := by
  have facts := current_pes_literal_parity_joint_separation limit eqCandidate nfCandidate
    state C operations trace seeds h ha hp (fun p hm => hb _ (hi p hm))
  have hbr : base⊆(state.used++pesLiteralEqualityAllocatedNames state operations).toFinset := by
    intro name hn
    exact List.mem_toFinset.mpr (List.mem_append_left _ (hb name hn))
  exact current_pes_parity_trace_projected_energy
    (pesLiteralPhysicalInventoryNames state operations)
    (pesLiteralJointCalls state operations seeds h ha hp) initial original base
    (state.used++pesLiteralEqualityAllocatedNames state operations).toFinset limit eqCandidate nfCandidate
    trace (current_pes_literal_joint_calls_input_rows state operations seeds h ha hp)
    hb hi hbr hs facts.1 facts.2.1 facts.2.2

-- Same unrestricted finite Boolean witness domain as the sparse representation.
theorem current_pes_literal_original_row_finite_projected_energy (limit : Nat)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    (state : PesTaggedCallerState) (C : List (Bool × String))
    (operations : List PesLiteralCallerOperation)
    (trace : PesLiteralParityTrace limit eqCandidate nfCandidate state C operations)
    (seeds : List String) (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations)
    (hp : PesLiteralOperationsPositive operations)
    (initial : PesNamedSparseState String) (original : String → Bool) (base : Finset String)
    (hb : ∀ name∈base,name∈state.used) (hi : ∀ p∈C,p.2∈base)
    (hs : ∀ a b,(initial.entries (a,b)).getD 0≠0 → a∈base ∧ b∈base) :
    let names := pesLiteralPhysicalInventoryNames state operations
    let calls := pesLiteralJointCalls state operations seeds h ha hp
    (∃ x : Assignment (pesLiteralPhysicalInventory state operations).card,
      (∀ i,names i∈base → x i=original (names i)) ∧
      pesSparseStateEnergy (pesNamedStatePullback names
        (pesJointNfRun names initial (List.ofFn calls))) x=
          pesNamedFiniteEnergy names initial original) ↔ pesCallerSignedCount C original%2=1 := by
  have facts := current_pes_literal_parity_joint_separation limit eqCandidate nfCandidate
    state C operations trace seeds h ha hp (fun p hm => hb _ (hi p hm))
  have hbr : base⊆(state.used++pesLiteralEqualityAllocatedNames state operations).toFinset := by
    intro name hn
    exact List.mem_toFinset.mpr (List.mem_append_left _ (hb name hn))
  exact current_pes_parity_trace_finite_projected_energy
    (pesLiteralPhysicalInventoryNames state operations)
    (pesLiteralJointCalls state operations seeds h ha hp) initial original base
    (state.used++pesLiteralEqualityAllocatedNames state operations).toFinset limit eqCandidate nfCandidate
    trace (current_pes_literal_joint_calls_input_rows state operations seeds h ha hp)
    hb hi hbr hs facts.1 facts.2.1 facts.2.2

-- The positive-domain premises are consequences of the actual finite XOR trace
-- and nonempty source row (which includes its output literal).
theorem current_pes_literal_original_row_derived_domain_energy (limit : Nat)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (pesProducerWidth n) → String)
    (state : PesTaggedCallerState) (C : List (Bool × String))
    (operations : List PesLiteralCallerOperation)
    (trace : PesLiteralParityTrace limit eqCandidate nfCandidate state C operations)
    (hn : 1≤C.length)
    (seeds : List String) (h : PesTaggedReady state.dictionary seeds state.used)
    (hav : ∀ p∈C,p.2∈pesTaggedAvailableNames state.dictionary.values state.dictionary.keys seeds)
    (initial : PesNamedSparseState String) (original : String → Bool) (base : Finset String)
    (hb : ∀ name∈base,name∈state.used) (hi : ∀ p∈C,p.2∈base)
    (hs : ∀ a b,(initial.entries (a,b)).getD 0≠0 → a∈base ∧ b∈base) :
    let ha := current_pes_parity_trace_available limit eqCandidate nfCandidate seeds trace h hav
    let hp := current_pes_literal_parity_trace_positive limit eqCandidate nfCandidate trace hn
    let names := pesLiteralPhysicalInventoryNames state operations
    let calls := pesLiteralJointCalls state operations seeds h ha hp
    (∃ x : Assignment (pesLiteralPhysicalInventory state operations).card,
      (∀ i,names i∈base → x i=original (names i)) ∧
      pesSparseStateEnergy (pesNamedStatePullback names
        (pesJointNfRun names initial (List.ofFn calls))) x=
          pesNamedFiniteEnergy names initial original) ↔ pesCallerSignedCount C original%2=1 := by
  exact current_pes_literal_original_row_finite_projected_energy limit eqCandidate nfCandidate
    state C operations trace seeds h _ _ initial original base hb hi hs

end CryptoQUBO
