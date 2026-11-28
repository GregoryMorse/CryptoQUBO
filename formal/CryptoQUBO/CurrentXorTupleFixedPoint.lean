module
public import CryptoQUBO.CurrentXorTupleReadinessPass
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Literal _xor_system_weight: every XOR/XNOR input tuple contributes length + 1. -/
def currentXorTupleSourceWeight {α : Type}
    (rows : List (Sum (String × (List String × Bool)) α)) : Nat :=
  ((currentXorTupleMixedRows rows).map (fun row => row.2.1.length+1)).sum

/-- Literal while loop: accept only strict improvement and otherwise return previous best. -/
def currentXorTupleFixedPoint {α : Type} (key : String → String × String)
    (otherInputs otherOutputs : α → Finset String)
    (rows : List (Sum (String × (List String × Bool)) α)) :
    List (Sum (String × (List String × Bool)) α) :=
  let candidate := currentXorTupleCompletePass key otherInputs otherOutputs rows
  if _decrease : currentXorTupleSourceWeight candidate < currentXorTupleSourceWeight rows then
    currentXorTupleFixedPoint key otherInputs otherOutputs candidate
  else rows
termination_by currentXorTupleSourceWeight rows

theorem current_xor_tuple_fixed_point_truth {α : Type} (key : String → String × String)
    (otherInputs otherOutputs : α → Finset String)
    (rows : List (Sum (String × (List String × Bool)) α))
    (normalized : currentXorTupleMixedNormalized rows)
    (otherTruth : α → (String → Bool) → Prop) (value : String → Bool) :
    currentXorTupleMixedTruth otherTruth (currentXorTupleFixedPoint key otherInputs otherOutputs rows) value ↔
      currentXorTupleMixedTruth otherTruth rows value := by
  have result : ∀ n, ∀ entries : List (Sum (String × (List String × Bool)) α),
      currentXorTupleSourceWeight entries=n → currentXorTupleMixedNormalized entries →
      (currentXorTupleMixedTruth otherTruth (currentXorTupleFixedPoint key otherInputs otherOutputs entries) value ↔
        currentXorTupleMixedTruth otherTruth entries value) := by
    intro n
    induction n using Nat.strong_induction_on with
    | h n ih =>
      intro entries weight normalized
      rw [currentXorTupleFixedPoint.eq_def]
      dsimp only
      split
      next decrease =>
        exact (ih _ (by simpa only [weight] using decrease) _ rfl
          (current_xor_tuple_complete_pass_normalized key otherInputs otherOutputs entries)).trans
          (current_xor_tuple_complete_pass_truth key otherInputs otherOutputs entries normalized otherTruth value)
      next => exact Iff.rfl
  exact result _ rows rfl normalized

theorem current_xor_tuple_fixed_point_normalized {α : Type} (key : String → String × String)
    (otherInputs otherOutputs : α → Finset String)
    (rows : List (Sum (String × (List String × Bool)) α))
    (normalized : currentXorTupleMixedNormalized rows) :
    currentXorTupleMixedNormalized (currentXorTupleFixedPoint key otherInputs otherOutputs rows) := by
  have result : ∀ n, ∀ entries : List (Sum (String × (List String × Bool)) α),
      currentXorTupleSourceWeight entries=n → currentXorTupleMixedNormalized entries →
      currentXorTupleMixedNormalized (currentXorTupleFixedPoint key otherInputs otherOutputs entries) := by
    intro n
    induction n using Nat.strong_induction_on with
    | h n ih =>
      intro entries weight normalized
      rw [currentXorTupleFixedPoint.eq_def]
      dsimp only
      split
      next decrease =>
        exact ih _ (by simpa only [weight] using decrease) _ rfl
          (current_xor_tuple_complete_pass_normalized key otherInputs otherOutputs entries)
      next => exact normalized
  exact result _ rows rfl normalized

theorem current_xor_tuple_fixed_point_reject {α : Type} (key : String → String × String)
    (otherInputs otherOutputs : α → Finset String)
    (rows : List (Sum (String × (List String × Bool)) α))
    (noDecrease : currentXorTupleSourceWeight rows ≤
      currentXorTupleSourceWeight (currentXorTupleCompletePass key otherInputs otherOutputs rows)) :
    currentXorTupleFixedPoint key otherInputs otherOutputs rows=rows := by
  rw [currentXorTupleFixedPoint.eq_def]
  exact dite_eq_right (Nat.not_lt.mpr noDecrease)

/-- Actual empty/fixed_point guards before the disabled or nonpositive-iteration optimizer return. -/
def currentXorTupleNonoptimizingReturn {α : Type} (key : String → String × String)
    (otherInputs otherOutputs : α → Finset String) (fixedPoint : Bool)
    (rows : List (Sum (String × (List String × Bool)) α)) :
    List (Sum (String × (List String × Bool)) α) :=
  if rows.isEmpty then rows else if fixedPoint then
    currentXorTupleFixedPoint key otherInputs otherOutputs rows else rows

theorem current_xor_tuple_nonoptimizing_return_truth {α : Type} (key : String → String × String)
    (otherInputs otherOutputs : α → Finset String) (fixedPoint : Bool)
    (rows : List (Sum (String × (List String × Bool)) α))
    (normalized : currentXorTupleMixedNormalized rows)
    (otherTruth : α → (String → Bool) → Prop) (value : String → Bool) :
    currentXorTupleMixedTruth otherTruth
      (currentXorTupleNonoptimizingReturn key otherInputs otherOutputs fixedPoint rows) value ↔
      currentXorTupleMixedTruth otherTruth rows value := by
  unfold currentXorTupleNonoptimizingReturn
  split
  · exact Iff.rfl
  · split
    · exact current_xor_tuple_fixed_point_truth key otherInputs otherOutputs rows normalized otherTruth value
    · exact Iff.rfl

end CryptoQUBO
