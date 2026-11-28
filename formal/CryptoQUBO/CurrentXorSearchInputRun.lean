module
public import CryptoQUBO.CurrentXorSearchSemanticLoop
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option backward.isDefEq.respectTransparency false
namespace CryptoQUBO

/-- Source incidence width: maximum INITIAL row bit_length. The empty supremum
    is only a total mathematical view, not a claim that Python max([]) returns. -/
def currentXorSearchInitialWidth {size : Nat} (rows : CurrentXorSearchRows size) : Nat :=
  Finset.univ.sup (fun index => (rows index).1.size)

/-- Source proposal cap: twice the maximum INITIAL bit_count. -/
def currentXorSearchMaximumWeight {size : Nat} (rows : CurrentXorSearchRows size) : Nat :=
  2*Finset.univ.sup (fun index => currentXorMaskSourceWeight (rows index).1)

theorem current_xor_search_initial_width_bounds {size : Nat} (rows : CurrentXorSearchRows size) :
    CurrentXorSearchBounds rows (currentXorSearchInitialWidth rows) := by
  intro index bit member
  have observed : (rows index).1.testBit bit=true := by
    simpa only [currentXorMaskSourceSupport,List.mem_toFinset,Nat.mem_bitIndices] using member
  have within : bit<(rows index).1.size := by
    by_contra outside
    have power := Nat.pow_le_pow_right (by decide : 1≤2) (Nat.le_of_not_gt outside)
    have absent := Nat.testBit_eq_false_of_lt ((Nat.lt_size_self (rows index).1).trans_le power)
    rw [absent] at observed
    contradiction
  have maximum : (rows index).1.size≤currentXorSearchInitialWidth rows :=
    Finset.le_sup (f := fun index : Fin size => (rows index).1.size) (Finset.mem_univ index)
  exact within.trans_le maximum

theorem current_xor_search_initial_weight_cap {size : Nat} (rows : CurrentXorSearchRows size)
    (index : Fin size) :
    currentXorMaskSourceWeight (rows index).1≤currentXorSearchMaximumWeight rows := by
  have maximum : currentXorMaskSourceWeight (rows index).1≤
      Finset.univ.sup (fun index => currentXorMaskSourceWeight (rows index).1) :=
    Finset.le_sup (f := fun index : Fin size => currentXorMaskSourceWeight (rows index).1)
      (Finset.mem_univ index)
  unfold currentXorSearchMaximumWeight
  omega

/-- Every typed initial entry: SAME complete stream, or the ENTIRE finite
    observed row-state run with source-computed width/cap, maintained incidence
    and ALL THREE arrays equivalent to EVERY original tuple under ONE valuation.
    Observations are not seed execution: score/RNG/proposal/component/caller
    realization and actual cost correctness remain separate source obligations. -/
theorem current_xor_search_input_run_complete {α : Type} (key : String → String × String)
    (iterations : Int) (stream : List (Sum (String × (List String × Bool)) α)) :
    let rows := currentXorTupleMixedRows stream
    match currentXorOptimizerInputEntry key iterations stream with
    | .inl returned => returned=stream
    | .inr input =>
      let initial := currentXorSearchFromList input.2.1
      ∀ reads : List (Option (CurrentXorSearchIterationRead input.2.1.length)),
      let result := currentXorSearchSemanticRun (currentXorSearchMaximumWeight initial) reads
        (currentXorSearchSemanticInit initial)
      CurrentXorSearchSemanticValid input.1 initial (currentXorSearchInitialWidth initial) result ∧
      ∀ value,
        (CurrentXorSearchTruth input.1 result.1 value ↔
          ∀ row∈rows,CurrentXorOptimizerTupleTruth row value) ∧
        (CurrentXorSearchTruth input.1 result.2.2.1 value ↔
          ∀ row∈rows,CurrentXorOptimizerTupleTruth row value) ∧
        (CurrentXorSearchTruth input.1 result.2.2.2 value ↔
          ∀ row∈rows,CurrentXorOptimizerTupleTruth row value) := by
  dsimp only
  unfold currentXorOptimizerInputEntry
  dsimp only
  split_ifs with skipped empty
  · rfl
  · rfl
  · dsimp only
    let rows := currentXorTupleMixedRows stream
    let input := currentXorOptimizerInputPrepared key rows
    let initial := currentXorSearchFromList input.2.1
    have nonempty : ∀ row∈rows,currentXorOptimizerFullSupport row≠∅ := by
      intro row member zero
      apply empty
      exact List.any_eq_true.mpr ⟨row,member,by simp only [zero,decide_true]⟩
    have nonzero : ∀ index,(initial index).1≠0 := by
      intro index
      have member : initial index∈rows.map
          (fun row => (currentXorOptimizerInputMask key rows row,row.2.2)) :=
        List.get_mem input.2.1 index
      obtain ⟨row,inside,equal⟩ := List.mem_map.mp member
      rw [← equal]
      exact current_xor_optimizer_input_mask_nonzero key rows row inside (nonempty row inside)
    have distinct : input.1.Nodup := current_xor_canonical_names_distinct key _
    intro reads
    have valid := current_xor_search_semantic_run_complete input.1 distinct initial
      (currentXorSearchInitialWidth initial) (currentXorSearchMaximumWeight initial)
      (current_xor_search_initial_width_bounds initial) nonzero reads
    refine ⟨valid,?_⟩
    intro value
    have original := current_xor_search_prepared_input_truth key rows value
    exact ⟨(valid.2.1.2.2 value).trans original,
      (valid.2.2.1.2.2 value).trans original,(valid.2.2.2.2.2 value).trans original⟩

end CryptoQUBO
