module
public import CryptoQUBO.AesMixColumnsAffineInputs
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped symmDiff

/-- The source retains a nonnegative integer constant, not just its low bit. -/
def aesAffineNatRowResidual (row : Finset AesAffineFrozenKey × Nat)
    (value : AesAffineFrozenKey → Bool) : Nat :=
  row.2 ^^^ aesPythonBoolToNat (aesAffineFrozenParity row.1 value)

/-- Literal increasing input-index scan. Out-of-range defaults are explicit;
the caller bridge below proves all source subscriptions are in range. -/
def aesAffinePythonRowLoop [DecidableEq AesAffineFrozenKey]
    (supports : List (Finset AesAffineFrozenKey)) (constants : List Bool) (mask : Nat) :
    List Nat → (Finset AesAffineFrozenKey × Nat) → Finset AesAffineFrozenKey × Nat
  | [], state => state
  | index :: rest, state =>
    if mask &&& (1 <<< index) = 0 then
      aesAffinePythonRowLoop supports constants mask rest state
    else aesAffinePythonRowLoop supports constants mask rest
      (state.1 ∆ supports.getD index ∅,
        state.2 ^^^ aesPythonBoolToNat (constants.getD index false))

def aesAffineSelectedRowParity (indices : List Nat) (mask : Nat)
    (bit : Nat → Bool) : Bool :=
  ((indices.filter (fun index => decide (mask &&& (1 <<< index) ≠ 0))).map bit).foldr Bool.xor false

/-- The Python zip retains its ordinary truncation behavior. The two actual
length guards are supplied by the enclosing accepted caller. -/
def aesAffinePythonFlattenRows [DecidableEq AesAffineFrozenKey]
    (inputCount : Nat) (supports : List (Finset AesAffineFrozenKey)) (constants : List Bool)
    (sourceMasks sourceConstants : List Nat) : List (Finset AesAffineFrozenKey × Nat) :=
  (sourceMasks.zip sourceConstants).map (fun row =>
    aesAffinePythonRowLoop supports constants row.1 (List.range inputCount) (∅, row.2))

theorem aes_affine_bool_nat_xor (a b : Bool) :
    aesPythonBoolToNat (Bool.xor a b) = aesPythonBoolToNat a ^^^ aesPythonBoolToNat b := by
  cases a <;> cases b <;> rfl

theorem aes_affine_frozen_symmDiff_parity [DecidableEq AesAffineFrozenKey]
    (left right : Finset AesAffineFrozenKey) (value : AesAffineFrozenKey → Bool) :
    aesAffineFrozenParity (left ∆ right) value =
      Bool.xor (aesAffineFrozenParity left value) (aesAffineFrozenParity right value) := by
  have := currentXorCommutative
  have := currentXorAssociative
  have union : (left ∆ right) ∪ (left ∩ right) = left ∪ right := by
    ext key
    simp only [Finset.mem_union, Finset.mem_inter, Finset.mem_symmDiff]
    tauto
  have inter : (left ∆ right) ∩ (left ∩ right) = ∅ := by
    ext key
    simp only [Finset.mem_inter, Finset.mem_symmDiff, Finset.notMem_empty, iff_false]
    tauto
  have zero := Finset.fold_union_inter (op := Bool.xor) (f := value)
    (s₁ := left ∆ right) (s₂ := left ∩ right) (b₁ := false) (b₂ := false)
  have split := Finset.fold_union_inter (op := Bool.xor) (f := value)
    (s₁ := left) (s₂ := right) (b₁ := false) (b₂ := false)
  rw [union, inter, Finset.fold_empty, Bool.xor_false] at zero
  rw [zero] at split
  simpa only [Bool.xor_assoc, Bool.xor_self, Bool.xor_false, aesAffineFrozenParity] using split

theorem aes_affine_nat_row_step [DecidableEq AesAffineFrozenKey]
    (row : Finset AesAffineFrozenKey × Nat) (support : Finset AesAffineFrozenKey)
    (constant : Bool) (value : AesAffineFrozenKey → Bool) :
    aesAffineNatRowResidual (row.1 ∆ support, row.2 ^^^ aesPythonBoolToNat constant) value =
      aesAffineNatRowResidual row value ^^^ aesPythonBoolToNat
        (Bool.xor constant (aesAffineFrozenParity support value)) := by
  simp only [aesAffineNatRowResidual, aes_affine_frozen_symmDiff_parity,
    aes_affine_bool_nat_xor]
  ac_rfl

/-- Exact integer residual, for arbitrary initial support, integer constant,
mask and index list (including repeated indices). No atom-value oracle is used
to identify the WFF domain: this is the stated common-key algebra only. -/
theorem aes_affine_row_loop_residual [DecidableEq AesAffineFrozenKey]
    (supports : List (Finset AesAffineFrozenKey)) (constants : List Bool) (mask : Nat)
    (indices : List Nat) (initial : Finset AesAffineFrozenKey × Nat)
    (value : AesAffineFrozenKey → Bool) :
    aesAffineNatRowResidual (aesAffinePythonRowLoop supports constants mask indices initial) value =
      aesAffineNatRowResidual initial value ^^^ aesPythonBoolToNat
        (aesAffineSelectedRowParity indices mask (fun index =>
          Bool.xor (constants.getD index false) (aesAffineFrozenParity (supports.getD index ∅) value))) := by
  induction indices generalizing initial with
  | nil => simp [aesAffinePythonRowLoop, aesAffineSelectedRowParity, aesPythonBoolToNat]
  | cons index rest ih =>
    by_cases skip : mask &&& (1 <<< index) = 0
    · simpa [aesAffinePythonRowLoop, aesAffineSelectedRowParity, skip] using ih initial
    · simp only [aesAffinePythonRowLoop, skip, ite_false, ih, aes_affine_nat_row_step]
      simp only [aesAffineSelectedRowParity, List.filter_cons, skip, ne_eq, not_false_eq_true,
        decide_true, ↓reduceIte, List.map_cons, List.foldr_cons, aes_affine_bool_nat_xor,
        Nat.xor_assoc]

theorem aes_affine_bool_list_sum_mod (bits : List Bool) :
    (bits.map aesPythonBoolToNat).sum % 2 =
      aesPythonBoolToNat (bits.foldr Bool.xor false) := by
  induction bits with
  | nil => rfl
  | cons bit rest ih =>
    rw [List.map_cons, List.sum_cons, Nat.add_mod, ih, List.foldr_cons]
    cases bit <;> cases rest.foldr Bool.xor false <;> rfl

/-- Exact in-bounds subscription identity for the separate appended arrays. -/
theorem aes_affine_input_row_getD (state : AesAffineInputsState)
    (value : AesAffineFrozenKey → Bool) (index : Nat)
    (aligned : state.1.1.length = state.1.2.length) (bound : index < state.1.1.length) :
    (aesAffineInputRowsValue state value).getD index false =
      Bool.xor (state.1.2.getD index false) (aesAffineFrozenParity (state.1.1.getD index ∅) value) := by
  simp only [aesAffineInputRowsValue, List.getD_eq_getElem?_getD,
    List.getElem?_map, List.zip, List.getElem?_zipWith, List.getElem?_eq_getElem bound,
    List.getElem?_eq_getElem (by omega : index < state.1.2.length), Option.map_some,
    Option.getD_some]

/-- Compare the literal flattened row with the already accepted concrete
Bool-row source semantics. All nonnegative source constants are retained. -/
theorem aes_affine_flattened_row_value [DecidableEq AesAffineFrozenKey]
    (state : AesAffineInputsState) (value : AesAffineFrozenKey → Bool)
    (mask constant : Nat) (aligned : state.1.1.length = state.1.2.length) :
    decide (aesAffineNatRowResidual
      (aesAffinePythonRowLoop state.1.1 state.1.2 mask (List.range state.1.1.length) (∅, constant)) value ≠ 0) =
      aesPythonAffineBoolRow (aesAffineInputRowsValue state value) mask constant := by
  rw [aes_affine_row_loop_residual]
  have lengths : (aesAffineInputRowsValue state value).length = state.1.1.length := by
    simp [aesAffineInputRowsValue, List.length_zip, aligned]
  have mapped :
      ((List.range state.1.1.length).filter (fun index => decide (mask &&& (1 <<< index) ≠ 0))).map
        (fun index => (aesAffineInputRowsValue state value).getD index false) =
      ((List.range state.1.1.length).filter (fun index => decide (mask &&& (1 <<< index) ≠ 0))).map
        (fun index => Bool.xor (state.1.2.getD index false)
          (aesAffineFrozenParity (state.1.1.getD index ∅) value)) := by
    apply List.map_congr_left
    intro index member
    exact aes_affine_input_row_getD state value index aligned (List.mem_range.mp (List.mem_filter.mp member).1)
  unfold aesPythonAffineBoolRow aesPythonSelectedBoolSum
  rw [lengths]
  have sumMod := aes_affine_bool_list_sum_mod
    (((List.range state.1.1.length).filter (fun index => decide (mask &&& (1 <<< index) ≠ 0))).map
      (fun index => (aesAffineInputRowsValue state value).getD index false))
  simp only [List.map_map, Function.comp_def] at sumMod
  rw [sumMod, mapped]
  simp [aesAffineNatRowResidual, aesAffineFrozenParity, aesPythonBoolToNat, aesAffineSelectedRowParity]

theorem aes_affine_flattened_rows_values [DecidableEq AesAffineFrozenKey]
    (state : AesAffineInputsState) (value : AesAffineFrozenKey → Bool)
    (masks constants : List Nat) (aligned : state.1.1.length = state.1.2.length) :
    (aesAffinePythonFlattenRows state.1.1.length state.1.1 state.1.2 masks constants).map
      (fun row => decide (aesAffineNatRowResidual row value ≠ 0)) =
      (masks.zip constants).map (fun row =>
        aesPythonAffineBoolRow (aesAffineInputRowsValue state value) row.1 row.2) := by
  simp only [aesAffinePythonFlattenRows, List.map_map]
  apply List.map_congr_left
  intro row _
  exact aes_affine_flattened_row_value state value row.1 row.2 aligned

end CryptoQUBO
