module
public import CryptoQUBO.CurrentMixedPreludeSparse
public import CryptoQUBO.CurrentCnfPreludeIncomingCoveredWitness
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_mixed_prelude_run_append (state : PesTaggedCallerState)
    (first rest : List MixedPreludeOperation) :
    mixedPreludeCallerRun state (first++rest)=mixedPreludeCallerRun (mixedPreludeCallerRun state first) rest := by
  exact List.foldl_append

theorem current_mixed_prelude_available_append (state : PesTaggedCallerState) (seeds : List String)
    (first rest : List MixedPreludeOperation) :
    MixedPreludeOperationsAvailable seeds state (first++rest) ↔
      MixedPreludeOperationsAvailable seeds state first ∧
      MixedPreludeOperationsAvailable seeds (mixedPreludeCallerRun state first) rest := by
  induction first generalizing state with
  | nil => simp [MixedPreludeOperationsAvailable,mixedPreludeCallerRun]
  | cons op first ih =>
    simp only [List.cons_append,MixedPreludeOperationsAvailable]
    rw [ih]
    exact and_assoc.symm

theorem current_mixed_prelude_map_append (base : Nat) (state : PesTaggedCallerState)
    (vm : Nat → Option String) (first rest : List MixedPreludeOperation) :
    mixedPreludeNumericMapRun base state vm (first++rest)=
      mixedPreludeNumericMapRun base (mixedPreludeCallerRun state first)
        (mixedPreludeNumericMapRun base state vm first) rest := by
  induction first generalizing state vm with
  | nil => rfl
  | cons op first ih => exact ih _ _

theorem current_mixed_prelude_sparse_append (state : PesTaggedCallerState)
    (initial : PesNamedSparseState String) (first rest : List MixedPreludeOperation) :
    mixedPreludeSparseRun state (first++rest) initial=
      mixedPreludeSparseRun (mixedPreludeCallerRun state first) rest (mixedPreludeSparseRun state first initial) := by
  induction first generalizing state initial with
  | nil => rfl
  | cons op first ih => exact ih _ _

theorem current_mixed_prelude_literal_available (state : PesTaggedCallerState) (seeds : List String)
    (operations : List PesLiteralCallerOperation) :
    MixedPreludeOperationsAvailable seeds state (operations.map Sum.inl) ↔
      PesLiteralCallerOperationsAvailable seeds state operations := by
  induction operations generalizing state with
  | nil => rfl
  | cons op rest ih =>
    change (PesLiteralCallerAvailable seeds state op ∧
      MixedPreludeOperationsAvailable seeds (pesLiteralCallerStep state op) (rest.map Sum.inl)) ↔ _
    rw [ih]
    rfl

end CryptoQUBO
