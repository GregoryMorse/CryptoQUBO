module
public import CryptoQUBO.CurrentPesLiteralNamedSparseRun
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- The sequential cursor/store model has exactly the old-key protection already
-- proved for the tagged caller, including aliases and candidate collisions.
theorem current_pes_literal_named_caller_old_metadata (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) (initial : PesNamedSparseState String)
    (seeds : List String) (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations)
    (key : String) (hk : key∈state.used) :
    (pesLiteralNamedCallerRun state operations initial).1.dictionary.values key=
      state.dictionary.values key := by
  rw [current_pes_literal_named_caller_run]
  exact current_pes_literal_run_old_lookup state seeds operations h ha key hk

theorem current_pes_literal_sequential_row_projected_energy (limit : Nat)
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
    (∃ x : String → Bool,(∀ name∈base,x name=original name) ∧
      pesNamedFiniteEnergy names (pesLiteralNamedCallerRun state operations initial).2 x=
        pesNamedFiniteEnergy names initial original) ↔ pesCallerSignedCount C original%2=1 := by
  dsimp only
  rw [current_pes_literal_named_caller_run,
    ←current_pes_literal_joint_named_sparse_run state operations seeds h ha hp initial]
  exact current_pes_literal_original_row_projected_energy limit eqCandidate nfCandidate
    state C operations trace seeds h ha hp initial original base hb hi hs

theorem current_pes_literal_sequential_row_finite_projected_energy (limit : Nat)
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
    (∃ x : Assignment (pesLiteralPhysicalInventory state operations).card,
      (∀ i,names i∈base → x i=original (names i)) ∧
      pesSparseStateEnergy (pesNamedStatePullback names
        (pesLiteralNamedCallerRun state operations initial).2) x=
          pesNamedFiniteEnergy names initial original) ↔ pesCallerSignedCount C original%2=1 := by
  dsimp only
  rw [current_pes_literal_named_caller_run,
    ←current_pes_literal_joint_named_sparse_run state operations seeds h ha hp initial]
  exact current_pes_literal_original_row_finite_projected_energy limit eqCandidate nfCandidate
    state C operations trace seeds h ha hp initial original base hb hi hs

end CryptoQUBO
