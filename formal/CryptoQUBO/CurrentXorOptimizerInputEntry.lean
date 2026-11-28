module
public import CryptoQUBO.CurrentXorOptimizerInputMasks
public import CryptoQUBO.CurrentXorCanonicalMixedCaller
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def CurrentXorOptimizerInputState := List String × List (Nat × Bool) × List Nat

/-- Source labels/rows/parities/preferred outputs, in SAME filtered row order. -/
def currentXorOptimizerInputPrepared (key : String → String × String)
    (rows : List (String × (List String × Bool))) : CurrentXorOptimizerInputState :=
  (currentXorOptimizerInputLabels key rows,
    rows.map (fun row => (currentXorOptimizerInputMask key rows row,row.2.2)),
    rows.map (fun row => (currentXorOptimizerInputLabels key rows).idxOf row.1))

/-- Exact corrected optimize_xor_submap initial guards, including original
    nonpositive/small-count return and new zero-equation SAME-stream return. -/
def currentXorOptimizerInputEntry {α : Type} (key : String → String × String)
    (iterations : Int) (stream : List (Sum (String × (List String × Bool)) α)) :
    Sum (List (Sum (String × (List String × Bool)) α)) CurrentXorOptimizerInputState :=
  let rows := currentXorTupleMixedRows stream
  if iterations≤0 ∨ rows.length<2 then .inl stream
  else if rows.any (fun row => decide (currentXorOptimizerFullSupport row=∅)) then .inl stream
  else .inr (currentXorOptimizerInputPrepared key rows)

theorem current_xor_optimizer_input_entry_disabled {α : Type} (key : String → String × String)
    (iterations : Int) (stream : List (Sum (String × (List String × Bool)) α))
    (disabled : iterations≤0 ∨ (currentXorTupleMixedRows stream).length<2) :
    currentXorOptimizerInputEntry key iterations stream=.inl stream := by
  simp only [currentXorOptimizerInputEntry,ite_eq_left disabled]

theorem current_xor_optimizer_input_entry_zero {α : Type} (key : String → String × String)
    (iterations : Int) (stream : List (Sum (String × (List String × Bool)) α))
    (zero : ∃ row∈currentXorTupleMixedRows stream,currentXorOptimizerFullSupport row=∅) :
    currentXorOptimizerInputEntry key iterations stream=.inl stream := by
  have anyZero : (currentXorTupleMixedRows stream).any
      (fun row => decide (currentXorOptimizerFullSupport row=∅))=true := by
    obtain ⟨row,member,empty⟩ := zero
    exact List.any_eq_true.mpr ⟨row,member,by simp only [empty,decide_true]⟩
  unfold currentXorOptimizerInputEntry
  dsimp only
  split
  · rfl
  · rfl

/-- Complete initial source result for EVERY input: SAME stream or exact
    source-order nonzero masks/parities plus valid ORIGINAL preferred positions.
    No input normalization/output-exclusion/position/provider oracle. -/
theorem current_xor_optimizer_input_entry_complete {α : Type} (key : String → String × String)
    (iterations : Int) (stream : List (Sum (String × (List String × Bool)) α)) :
    let rows := currentXorTupleMixedRows stream
    match currentXorOptimizerInputEntry key iterations stream with
    | .inl returned => returned=stream
    | .inr state =>
      state.1.Nodup ∧ state.2.1.length=rows.length ∧ state.2.2.length=rows.length ∧
      List.Forall₂ (fun row encoded =>
        encoded=(currentXorOptimizerInputMask key rows row,row.2.2) ∧ encoded.1≠0 ∧
        ∀ value,(currentXorListParity (currentXorNameMaskDecode state.1 encoded.1) value=encoded.2) ↔
          CurrentXorOptimizerTupleTruth row value) rows state.2.1 ∧
      List.Forall₂ (fun row position => position<state.1.length ∧ state.1[position]! = row.1)
        rows state.2.2 := by
  dsimp only
  unfold currentXorOptimizerInputEntry
  dsimp only
  split_ifs with skipped empty
  · rfl
  · rfl
  · dsimp only [currentXorOptimizerInputPrepared]
    let rows := currentXorTupleMixedRows stream
    have nonempty : ∀ row∈rows,currentXorOptimizerFullSupport row≠∅ := by
      intro row member zero
      apply empty
      exact List.any_eq_true.mpr ⟨row,member,by simp only [zero,decide_true]⟩
    have encoded (xs : List (String × (List String × Bool))) (inside : ∀ row∈xs,row∈rows) :
        List.Forall₂ (fun row pair =>
          pair=(currentXorOptimizerInputMask key rows row,row.2.2) ∧ pair.1≠0 ∧
          ∀ value,(currentXorListParity
            (currentXorNameMaskDecode (currentXorOptimizerInputLabels key rows) pair.1) value=pair.2) ↔
              CurrentXorOptimizerTupleTruth row value)
          xs (xs.map (fun row => (currentXorOptimizerInputMask key rows row,row.2.2))) := by
      induction xs with
      | nil => exact .nil
      | cons row tail ih =>
        have member := inside row (by simp)
        exact .cons ⟨rfl,current_xor_optimizer_input_mask_nonzero key rows row member (nonempty row member),
          current_xor_optimizer_input_mask_truth key rows row member⟩
          (ih (fun item member => inside item (List.mem_cons_of_mem row member)))
    have preferred (xs : List (String × (List String × Bool))) (inside : ∀ row∈xs,row∈rows) :
        List.Forall₂ (fun row position => position<(currentXorOptimizerInputLabels key rows).length ∧
          (currentXorOptimizerInputLabels key rows)[position]! = row.1)
          xs (xs.map (fun row => (currentXorOptimizerInputLabels key rows).idxOf row.1)) := by
      induction xs with
      | nil => exact .nil
      | cons row tail ih =>
        have member := (current_xor_optimizer_input_labels_raw key rows row (inside row (by simp))).1
        exact .cons ⟨current_xor_name_position_bound _ _ member,current_xor_name_position_get _ _ member⟩
          (ih (fun item member => inside item (List.mem_cons_of_mem row member)))
    exact ⟨current_xor_canonical_names_distinct key _,by simp only [List.length_map],
      by simp only [List.length_map],encoded rows (fun _ h => h),preferred rows (fun _ h => h)⟩

end CryptoQUBO
