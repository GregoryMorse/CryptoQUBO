module
public import CryptoQUBO.CurrentXorPersistentQuery
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def currentXorPersistentAligned
    (heap : List Nat × List Bool × List Nat × (Nat → List Nat)) : Prop :=
  ∃ bank : List (Nat × Bool),heap=currentXorPersistentHeapEncode bank

theorem current_xor_persistent_push_aligned
    (heap : List Nat × List Bool × List Nat × (Nat → List Nat))
    (aligned : currentXorPersistentAligned heap) (pivot : Nat × Bool) :
    currentXorPersistentAligned (currentXorPersistentHeapPush heap pivot) := by
  obtain ⟨bank,rfl⟩ := aligned
  exact ⟨bank++[pivot],current_xor_persistent_heap_push_encode bank pivot⟩

theorem current_xor_persistent_choice_positive (pending : Nat)
    (heap : List Nat × List Bool × List Nat × (Nat → List Nat))
    (aligned : currentXorPersistentAligned heap) (pivot : Nat × Bool)
    (chosen : (currentXorPersistentSelect pending heap).1=some pivot) :
    0<currentXorSourceMaskScore pending pivot.1 := by
  obtain ⟨bank,rfl⟩ := aligned
  rw [current_xor_persistent_selection_encode] at chosen
  exact current_xor_mask_scan_chosen_positive pending _ none 0 (by omega) (by simp) pivot chosen

/-- Entire literal while-loop over the persistent stores. The erased invariant is
    derived from EMPTY and the actual pushes by its outer caller. -/
def currentXorPersistentReduce
    (heap : List Nat × List Bool × List Nat × (Nat → List Nat))
    (aligned : currentXorPersistentAligned heap) (row : Nat × Bool) : Nat × Bool :=
  match _chosen : (currentXorPersistentSelect row.1 heap).1 with
  | none => row
  | some pivot => currentXorPersistentReduce heap aligned (row.1 ^^^ pivot.1,Bool.xor row.2 pivot.2)
termination_by currentXorMaskSourceWeight row.1
decreasing_by
  apply current_xor_mask_score_descent
  exact current_xor_persistent_choice_positive row.1 heap aligned pivot _chosen

theorem current_xor_persistent_reduce_encode (bank : List (Nat × Bool)) (row : Nat × Bool) :
    currentXorPersistentReduce (currentXorPersistentHeapEncode bank) ⟨bank,rfl⟩ row=
      currentXorMaskSourceReduce bank row := by
  have correct : ∀ size,∀ row : Nat × Bool,currentXorMaskSourceWeight row.1=size →
      currentXorPersistentReduce (currentXorPersistentHeapEncode bank) ⟨bank,rfl⟩ row=
        currentXorMaskSourceReduce bank row := by
    intro size
    induction size using Nat.strong_induction_on with
    | h size ih =>
      intro row cardinal
      rw [currentXorPersistentReduce.eq_def (currentXorPersistentHeapEncode bank) ⟨bank,rfl⟩ row,
        currentXorMaskSourceReduce,current_xor_persistent_selection_encode]
      cases chosen : (currentXorMaskSourceScan row.1 (currentXorMaskCandidateValues row.1 bank) none 0).1 with
      | none => rfl
      | some pivot =>
        have positive := current_xor_mask_scan_chosen_positive row.1 _ none 0 (by omega) (by simp) pivot chosen
        have smaller := current_xor_mask_score_descent row.1 pivot.1 positive
        exact ih _ (by simpa only [cardinal] using smaller) _ rfl
  exact correct _ row rfl

end CryptoQUBO
