module
public import CryptoQUBO.CurrentXorTupleFixedPoint
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Actual retained payload projection, including multiplicity. -/
def currentXorTupleOtherPayloads {α : Type}
    (rows : List (Sum (String × (List String × Bool)) α)) : List α :=
  rows.filterMap (fun row => match row with | .inl _ => none | .inr other => some other)

theorem current_xor_tuple_canonical_other_payloads {α : Type}
    (key : String → String × String) (rows : List (Sum (String × (List String × Bool)) α)) :
    currentXorTupleOtherPayloads (currentXorCanonicalMixedPass key rows)=currentXorTupleOtherPayloads rows := by
  have frame := (current_xor_canonical_mixed_projection key rows).2
  convert congrArg (List.filterMap id) frame using 1 <;>
    simp only [currentXorTupleOtherPayloads,List.filterMap_map] <;>
    congr 1

/-- Readiness can reorder payloads, while preserving EACH stored value and multiplicity. -/
theorem current_xor_tuple_complete_pass_other_payloads {α : Type}
    (key : String → String × String) (otherInputs otherOutputs : α → Finset String)
    (rows : List (Sum (String × (List String × Bool)) α)) :
    (currentXorTupleOtherPayloads (currentXorTupleCompletePass key otherInputs otherOutputs rows)).Perm
      (currentXorTupleOtherPayloads rows) := by
  rw [currentXorTupleCompletePass,current_xor_tuple_canonical_other_payloads]
  exact List.Perm.filterMap _ (current_xor_tuple_readiness_perm otherInputs otherOutputs rows)

theorem current_xor_tuple_fixed_point_other_payloads {α : Type}
    (key : String → String × String) (otherInputs otherOutputs : α → Finset String)
    (rows : List (Sum (String × (List String × Bool)) α)) :
    (currentXorTupleOtherPayloads (currentXorTupleFixedPoint key otherInputs otherOutputs rows)).Perm
      (currentXorTupleOtherPayloads rows) := by
  have result : ∀ n, ∀ entries : List (Sum (String × (List String × Bool)) α),
      currentXorTupleSourceWeight entries=n →
      (currentXorTupleOtherPayloads (currentXorTupleFixedPoint key otherInputs otherOutputs entries)).Perm
        (currentXorTupleOtherPayloads entries) := by
    intro n
    induction n using Nat.strong_induction_on with
    | h n ih =>
      intro entries weight
      rw [currentXorTupleFixedPoint.eq_def]
      dsimp only
      split
      next decrease =>
        exact (ih _ (by simpa only [weight] using decrease) _ rfl).trans
          (current_xor_tuple_complete_pass_other_payloads key otherInputs otherOutputs entries)
      next => exact List.Perm.refl _
  exact result _ rows rfl

theorem current_xor_tuple_nonoptimizing_return_other_payloads {α : Type}
    (key : String → String × String) (otherInputs otherOutputs : α → Finset String)
    (fixedPoint : Bool) (rows : List (Sum (String × (List String × Bool)) α)) :
    (currentXorTupleOtherPayloads
      (currentXorTupleNonoptimizingReturn key otherInputs otherOutputs fixedPoint rows)).Perm
      (currentXorTupleOtherPayloads rows) := by
  unfold currentXorTupleNonoptimizingReturn
  split
  · exact List.Perm.refl _
  · split
    · exact current_xor_tuple_fixed_point_other_payloads key otherInputs otherOutputs rows
    · exact List.Perm.refl _

/-- Required by the emitted XOR tuple provider/truth bridge, even when fixed_point=false. -/
theorem current_xor_tuple_nonoptimizing_return_normalized {α : Type}
    (key : String → String × String) (otherInputs otherOutputs : α → Finset String)
    (fixedPoint : Bool) (rows : List (Sum (String × (List String × Bool)) α))
    (normalized : currentXorTupleMixedNormalized rows) :
    currentXorTupleMixedNormalized (currentXorTupleNonoptimizingReturn key otherInputs otherOutputs fixedPoint rows) := by
  unfold currentXorTupleNonoptimizingReturn
  split
  · exact normalized
  · split
    · exact current_xor_tuple_fixed_point_normalized key otherInputs otherOutputs rows normalized
    · exact normalized

end CryptoQUBO
