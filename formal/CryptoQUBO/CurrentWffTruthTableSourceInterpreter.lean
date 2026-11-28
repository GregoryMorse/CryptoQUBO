module
public import CryptoQUBO.CurrentWffTruthTableMarkerCache
public import CryptoQUBO.CurrentCnfNaryTruthTable
public import CryptoQUBO.ManuscriptRegisters
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped BigOperators

-- Exact get_nary_func index: args[n-1-i] << i, summed over range(n).
-- The complete ordered input list may contain repeated or aliased names.
theorem current_wff_truth_table_source_shift_index
    (inputs : List String) (assignment : String → Bool) :
    cnfNaryMetadataIndex inputs assignment =
      ∑ i : Fin inputs.length, (assignment (inputs.get i.rev)).toNat <<< i.val := by
  have named := current_cnf_nary_truth_named_index inputs.get assignment
  rw [List.ofFn_get] at named
  rw [named,current_cnf_nary_truth_index_binary,manuscript_binary_value_weighted_sum]
  apply Finset.sum_congr rfl
  intro i _
  simp only [Function.comp_apply,Nat.shiftLeft_eq]
  cases assignment (inputs.get i.rev) <;> simp [natBit]

-- Python's signed/infinite two's-complement mask, including negative values.
-- No nonnegative-mask premise and no bounded/truncated integer certificate.
theorem current_wff_truth_table_integer_one_bit
    (mask : Int) (index : Nat) :
    Int.land mask ((2^index : Nat) : Int) =
      if mask.testBit index then ((2^index : Nat) : Int) else 0 := by
  cases mask with
  | ofNat n =>
    change ((n &&& 2^index : Nat) : Int) =
      if n.testBit index then ((2^index : Nat) : Int) else 0
    rw [Nat.and_two_pow]
    split_ifs <;> simp_all
  | negSucc n =>
    have single : Nat.ldiff (2^index) n = if !(n.testBit index) then 2^index else 0 := by
      apply Nat.eq_of_testBit_eq
      intro j
      by_cases same : index = j
      · subst j
        cases bit : n.testBit index <;> simp [Nat.testBit_ldiff,bit]
      · split_ifs <;> simp [Nat.testBit_ldiff,Nat.testBit_two_pow_of_ne same]
    simp only [Int.land,single,Int.testBit]
    by_cases bit : n.testBit index = false <;> simp [bit]

-- Entire Boolean branch of get_nary_func, not merely nonnegative masks.
theorem current_wff_truth_table_source_mask_branch
    (mask : Int) (index : Nat) :
    mask.testBit index = decide (Int.land mask (1 <<< (index : Int)) ≠ 0) := by
  rw [Int.one_shiftLeft,current_wff_truth_table_integer_one_bit]
  split_ifs <;> simp_all

def currentWffTruthTableSourceIndex (inputs : List String) (assignment : String → Bool) : Nat :=
  ∑ i : Fin inputs.length, (assignment (inputs.get i.rev)).toNat <<< i.val

def currentWffTruthTableSourceValues (key : CurrentWffTruthTableKey)
    (assignment : String → Bool) : List Bool :=
  key.2.1.map (fun mask : Int => decide
    (Int.land mask (1 <<< (currentWffTruthTableSourceIndex key.2.2 assignment : Int)) ≠ 0))

-- Complete source-interpreter block composition, including the log, every
-- request/cache hit, every selected position and ONE shared final valuation.
-- Payload decoding and the full Python parser/emitter remain separate bridges.
theorem current_wff_truth_table_source_interpreter_joint_run
    (reserved : Finset String) (keys : List CurrentWffTruthTableKey)
    (ready : CurrentWffRegisteredCacheReady currentWffTruthTableRecipe
      (currentWffRegisteredCacheInitial reserved) (keys.map currentWffTruthTableEvent))
    (assignment : String → Bool) :
    let result := currentWffRegisteredCacheRun currentWffTruthTableRecipe
      (currentWffRegisteredCacheInitial reserved) (keys.map currentWffTruthTableEvent)
    CurrentWffRegisteredCacheInvariant currentWffTruthTableRecipe
      (fun key => key.2.2.toFinset) result.2 ∧
      (∀ outputs ∈ result.1, ∀ wire ∈ outputs, wire ∈ result.2.2.1) ∧
      ∃ extended : String → Bool,
        (∀ wire ∈ reserved, extended wire = assignment wire) ∧
        (∀ outputs key, (outputs,key) ∈ result.2.1.1 →
          outputs.map extended = currentWffTruthTableSourceValues key extended) ∧
        List.Forall₂ (fun outputs request => outputs.map extended =
          currentWffTruthTableSourceValues request.2 extended) result.1
          (currentWffRegisteredCacheRequests currentWffTruthTableRecipe
            (currentWffRegisteredCacheInitial reserved) (keys.map currentWffTruthTableEvent)) ∧
        (∀ key outputs, result.2.1.2.1 key = some outputs →
          outputs.map extended = currentWffTruthTableSourceValues key extended) ∧
        ∀ key outputs, result.2.1.2.1 key = some outputs → ∀ index : Nat,
          (outputs[index]?).map extended = (currentWffTruthTableSourceValues key extended)[index]? := by
  have semantics (value : String → Bool) (key : CurrentWffTruthTableKey) :
      currentWffTruthTableRecipe.2.2 value key = currentWffTruthTableSourceValues key value := by
    change key.2.1.map (fun mask => mask.testBit (cnfNaryMetadataIndex key.2.2 value)) =
      key.2.1.map (fun mask : Int => decide
        (Int.land mask (1 <<< (currentWffTruthTableSourceIndex key.2.2 value : Int)) ≠ 0))
    apply List.map_congr_left
    intro mask _
    rw [current_wff_truth_table_source_shift_index]
    exact current_wff_truth_table_source_mask_branch mask (currentWffTruthTableSourceIndex key.2.2 value)
  obtain ⟨invariant,registered,extended,frame,satisfied,requests,cached,_⟩ :=
    current_wff_truth_table_marker_joint_run reserved keys ready assignment
  refine ⟨invariant,registered,extended,frame,?_,?_,?_,?_⟩
  · intro outputs key member
    exact (satisfied outputs key member).trans (semantics extended key)
  · exact List.Forall₂.imp (fun _ request equal => equal.trans (semantics extended request.2)) requests
  · intro key outputs hit
    exact (cached key outputs hit).trans (semantics extended key)
  · intro key outputs hit index
    simpa only [List.getElem?_map] using congrArg (fun values => values[index]?)
      ((cached key outputs hit).trans (semantics extended key))

end CryptoQUBO
