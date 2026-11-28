module
public import CryptoQUBO.AesMixColumnsListProgram
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def aesPythonMaskIndexedStep (bit : Nat) (state : List Nat) (entry : Bool × Nat) : List Nat :=
  if entry.1 then state.set entry.2 ((state.getD entry.2 0) ||| bit) else state

/-- One source basis visit, including the literal enumerate/read/set loop. -/
def aesPythonBasisMaskListStep (program : List (List Bool) → List (List Bool))
    (state : List Nat) (j : Fin 32) : List Nat :=
  ((program (aesSourceByteSlices (aesSourceBasisInputList j))).flatten.zipIdx).foldl
    (aesPythonMaskIndexedStep (1 <<< j.val)) state

def aesPythonGeneratedMaskList (program : List (List Bool) → List (List Bool)) : List Nat :=
  (List.finRange 32).foldl (aesPythonBasisMaskListStep program) (List.replicate 32 0)

theorem aes_python_mask_indexed_head (bit word : Nat) (value : Bool)
    (pre tail : List Nat) :
    aesPythonMaskIndexedStep bit (pre ++ word :: tail) (value, pre.length) =
      pre ++ (if value then word ||| bit else word) :: tail := by
  cases value with
  | false => rfl
  | true =>
    simp only [aesPythonMaskIndexedStep, ite_true]
    induction pre with
    | nil => rfl
    | cons x rest ih =>
      simpa only [List.cons_append, List.length_cons, List.getD_cons_succ,
        List.set_cons_succ] using congrArg (List.cons x) ih

/-- Ordered indexed writes equal zip/map because each index is visited exactly
once. The pre is arbitrary and the full length invariant is explicit. -/
theorem aes_python_mask_indexed_fold (bit : Nat) (values : List Bool)
    (pre state : List Nat) (same_length : state.length = values.length) :
    (values.zipIdx pre.length).foldl (aesPythonMaskIndexedStep bit) (pre ++ state) =
      pre ++ (state.zip values).map
        (fun pair => if pair.2 then pair.1 ||| bit else pair.1) := by
  induction values generalizing pre state with
  | nil =>
    have hs : state = [] := List.eq_nil_of_length_eq_zero same_length
    subst state
    rfl
  | cons value values ih =>
    cases state with
    | nil => simp at same_length
    | cons word state =>
      simp only [List.zipIdx_cons, List.foldl_cons, aes_python_mask_indexed_head]
      have ht : state.length = values.length := by simpa using same_length
      have h := ih (pre ++ [if value then word ||| bit else word]) state ht
      simpa only [List.length_append, List.length_singleton, List.append_assoc,
        List.singleton_append, List.zip_cons_cons, List.map_cons] using h

theorem aes_python_basis_mask_list_step
    (program : List (List Bool) → List (List Bool))
    (transform : Assignment 32 → Assignment 32)
    (program_correct : ∀ z, (program (aesSourceByteSlices (List.ofFn z))).flatten =
      List.ofFn (transform z)) (state : Fin 32 → Nat) (j : Fin 32) :
    aesPythonBasisMaskListStep program (List.ofFn state) j =
      List.ofFn (aesSourceBasisMaskStep transform state j) := by
  unfold aesPythonBasisMaskListStep
  rw [aes_source_basis_input_list, program_correct]
  have inner := aes_python_mask_indexed_fold (1 <<< j.val)
    (List.ofFn (transform (aesSourceBasisInput j))) [] (List.ofFn state) (by simp)
  simp only [List.length_nil, List.nil_append] at inner
  rw [inner]
  simp only [Nat.shiftLeft_eq, Nat.one_mul]
  rfl

/-- Arbitrary visit lists are retained, so repeated visits keep their OR meaning. -/
theorem aes_python_basis_mask_list_fold
    (program : List (List Bool) → List (List Bool))
    (transform : Assignment 32 → Assignment 32)
    (program_correct : ∀ z, (program (aesSourceByteSlices (List.ofFn z))).flatten =
      List.ofFn (transform z)) (steps : List (Fin 32)) (state : Fin 32 → Nat) :
    steps.foldl (aesPythonBasisMaskListStep program) (List.ofFn state) =
      List.ofFn (steps.foldl (aesSourceBasisMaskStep transform) state) := by
  induction steps generalizing state with
  | nil => rfl
  | cons j rest ih =>
    simp only [List.foldl_cons, aes_python_basis_mask_list_step program transform program_correct, ih]

theorem aes_python_generated_mask_list
    (program : List (List Bool) → List (List Bool))
    (transform : Assignment 32 → Assignment 32)
    (program_correct : ∀ z, (program (aesSourceByteSlices (List.ofFn z))).flatten =
      List.ofFn (transform z)) :
    aesPythonGeneratedMaskList program = List.ofFn (aesSourceBasisMasks transform) := by
  change (List.finRange 32).foldl (aesPythonBasisMaskListStep program)
    (List.ofFn (fun _ : Fin 32 => 0)) = _
  exact aes_python_basis_mask_list_fold program transform program_correct _ _

/-- No iteration writes any bit at or above the complete 32-bit domain. -/
theorem aes_source_basis_masks_high_bit (transform : Assignment 32 → Assignment 32)
    (i : Fin 32) (k : Nat) (high : 32 ≤ k) :
    (aesSourceBasisMasks transform i).testBit k = false := by
  rw [aesSourceBasisMasks, aes_source_basis_mask_loop_bit]
  simp only [Nat.zero_testBit, Bool.false_or]
  apply List.any_eq_false.mpr
  intro j _
  have hn : j.val ≠ k := by omega
  simp [hn]

/-- Recover full natural-number words, including all high bits, from the exact
basis action and a bound on the proposed words. No linearity is inferred. -/
theorem aes_source_basis_masks_exact (transform : Assignment 32 → Assignment 32)
    (masks : Fin 32 → Nat)
    (basis : ∀ i j, transform (aesSourceBasisInput j) i = (masks i).testBit j.val)
    (bound : ∀ i, masks i < 2^32) : aesSourceBasisMasks transform = masks := by
  funext i
  apply Nat.eq_of_testBit_eq
  intro k
  by_cases low : k < 32
  · exact (aes_source_basis_masks_bit transform i ⟨k, low⟩).trans (basis i ⟨k, low⟩)
  · rw [aes_source_basis_masks_high_bit transform i k (by omega)]
    symm
    apply Nat.testBit_lt_two_pow
    exact Nat.lt_of_lt_of_le (bound i) (Nat.pow_le_pow_right (by decide) (by omega))

theorem aes_source_mask_support_basis_bit (mask : Nat) (j : Fin 32) :
    xagSupportParity (currentAffineMaskSupport 32 mask) (aesSourceBasisInput j) =
      mask.testBit j.val := by
  change xagSupportParity (currentAffineMaskSupport 32 mask) (fun i => decide (i=j)) = _
  rw [current_affine_support_unit_count, current_affine_mask_support_count]
  cases mask.testBit j.val <;> rfl

theorem aes_source_mix_masks_bound :
    (∀ i : Fin 32, aesSourceMixForwardMasks i.val < 2^32) ∧
    (∀ i : Fin 32, aesSourceMixInverseMasks i.val < 2^32) := by
  decide +kernel

/-- Exact complete tuple contents returned for the pinned forward transform. -/
theorem aes_python_generated_forward_masks :
    aesPythonGeneratedMaskList aesPythonForwardList =
      List.ofFn (fun i : Fin 32 => aesSourceMixForwardMasks i.val) := by
  rw [aes_python_generated_mask_list _ _ aes_python_forward_list_all_inputs]
  congr 1
  apply aes_source_basis_masks_exact
  · intro i j
    change xagSupportParity (aesMixForwardSourceRows i) (aesSourceBasisInput j) = _
    rw [← aes_source_mix_forward_mask_support i]
    exact aes_source_mask_support_basis_bit _ _
  · exact aes_source_mix_masks_bound.1

/-- Exact complete tuple contents returned for the pinned expanded inverse. -/
theorem aes_python_generated_inverse_masks :
    aesPythonGeneratedMaskList aesPythonInverseExpandedList =
      List.ofFn (fun i : Fin 32 => aesSourceMixInverseMasks i.val) := by
  rw [aes_python_generated_mask_list _ _ aes_python_inverse_list_all_inputs]
  congr 1
  apply aes_source_basis_masks_exact
  · intro i j
    change xagSupportParity (aesMixInverseSourceRows i) (aesSourceBasisInput j) = _
    rw [← aes_source_mix_inverse_mask_support i]
    exact aes_source_mask_support_basis_bit _ _
  · exact aes_source_mix_masks_bound.2

end CryptoQUBO
