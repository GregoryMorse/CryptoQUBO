module
public import CryptoQUBO.AesMixColumnsGeneratedMasks
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def aesPythonMixForwardMaskTuple : List Nat :=
  aesPythonGeneratedMaskList aesPythonForwardList

def aesPythonMixInverseMaskTuple : List Nat :=
  aesPythonGeneratedMaskList aesPythonInverseExpandedList

def aesPythonMixReverseBasisTuple : List (Nat × Option Nat) :=
  aesPythonMixForwardMaskTuple.map (fun row_mask => (row_mask, none))

def aesPythonMixZeroTuple : List Nat := List.replicate 32 0

def aesPythonBoolToNat (value : Bool) : Nat := if value then 1 else 0

/-- Literal integer sum in the concrete `affine_output_basis` branch. -/
def aesPythonSelectedBoolSum (vs : List Bool) (mask : Nat) : Nat :=
  (((List.range vs.length).filter (fun position => decide (mask &&& (1 <<< position) ≠ 0))).map
    (fun position => aesPythonBoolToNat (vs.getD position false))).sum

def aesPythonAffineBoolRow (vs : List Bool) (mask constant : Nat) : Bool :=
  decide (constant ^^^ (aesPythonSelectedBoolSum vs mask % 2) ≠ 0)

/-- Both actual length guards are retained. All input values are Bool, and the
tuple/int conversions are identities on this nonnegative concrete caller. -/
def aesPythonAffineBoolCall (vs : List Bool) (masks constants : List Nat)
    (basis : List (Nat × Option Nat)) : Option (List Bool) :=
  if masks.length ≠ constants.length then none
  else if basis.length ≠ masks.length then none
  else some ((List.range masks.length).map
    (fun index => aesPythonAffineBoolRow vs (masks.getD index 0) (constants.getD index 0)))

theorem aes_python_mix_mask_globals :
    aesPythonMixForwardMaskTuple = List.ofFn (fun i : Fin 32 => aesSourceMixForwardMasks i.val) ∧
    aesPythonMixInverseMaskTuple = List.ofFn (fun i : Fin 32 => aesSourceMixInverseMasks i.val) :=
  ⟨aes_python_generated_forward_masks, aes_python_generated_inverse_masks⟩

theorem aes_python_mix_reverse_basis_global :
    aesPythonMixReverseBasisTuple =
      List.ofFn (fun i : Fin 32 => (aesSourceMixForwardMasks i.val, (none : Option Nat))) := by
  rw [aesPythonMixReverseBasisTuple, aes_python_mix_mask_globals.1, List.map_ofFn]
  rfl

theorem aes_python_mix_caller_lengths :
    aesPythonMixForwardMaskTuple.length = 32 ∧
    aesPythonMixInverseMaskTuple.length = 32 ∧
    aesPythonMixReverseBasisTuple.length = 32 ∧
    aesPythonMixZeroTuple.length = 32 := by
  simp only [aes_python_mix_mask_globals.1, aes_python_mix_mask_globals.2,
    aes_python_mix_reverse_basis_global, aesPythonMixZeroTuple, List.length_ofFn,
    List.length_replicate, and_self]

theorem aes_python_bool_support_sum_mod {n : Nat} (support : List (Fin n))
    (z : Assignment n) :
    (support.map (fun i => aesPythonBoolToNat (z i))).sum % 2 =
      aesPythonBoolToNat (xagSupportParity support z) := by
  induction support with
  | nil => rfl
  | cons i rest ih =>
    rw [List.map_cons, List.sum_cons, Nat.add_mod, ih, xagSupportParity]
    cases z i <;> cases xagSupportParity rest z <;> rfl

theorem aes_python_selected_bool_sum_mod {n : Nat} (z : Assignment n) (mask : Nat) :
    aesPythonSelectedBoolSum (List.ofFn z) mask % 2 =
      aesPythonBoolToNat (xagSupportParity (currentAffineMaskSupport n mask) z) := by
  have getter : ∀ i : Fin n, (List.ofFn z).getD i.val false = z i := by
    intro i
    simp [List.getD_eq_getElem?_getD, i.isLt]
  unfold aesPythonSelectedBoolSum
  rw [List.length_ofFn, ← current_affine_mask_support_source_range, List.map_map]
  have mapper : (fun i : Fin n => aesPythonBoolToNat ((List.ofFn z).getD i.val false)) =
      (fun i => aesPythonBoolToNat (z i)) := by
    funext i
    rw [getter i]
  change ((currentAffineMaskSupport n mask).map
    (fun i => aesPythonBoolToNat ((List.ofFn z).getD i.val false))).sum % 2 = _
  rw [mapper]
  exact aes_python_bool_support_sum_mod _ _

theorem aes_python_affine_bool_row {n : Nat} (z : Assignment n) (mask : Nat) (constant : Bool) :
    aesPythonAffineBoolRow (List.ofFn z) mask (aesPythonBoolToNat constant) =
      Bool.xor constant (xagSupportParity (currentAffineMaskSupport n mask) z) := by
  rw [aesPythonAffineBoolRow, aes_python_selected_bool_sum_mod]
  cases constant <;> cases xagSupportParity (currentAffineMaskSupport n mask) z <;> rfl

/-- All32 input bits, arbitrary32 masks and Boolean constants, and any32-row
basis payload. The concrete source branch does not inspect the basis values. -/
theorem aes_python_affine_bool_call32 (z : Assignment 32) (masks : Fin 32 → Nat)
    (constants : Fin 32 → Bool) (basis : Fin 32 → Nat × Option Nat) :
    aesPythonAffineBoolCall (List.ofFn z) (List.ofFn masks)
      (List.ofFn (fun i => aesPythonBoolToNat (constants i))) (List.ofFn basis) =
      some (List.ofFn (fun i => Bool.xor (constants i)
        (xagSupportParity (currentAffineMaskSupport 32 (masks i)) z))) := by
  simp only [aesPythonAffineBoolCall, List.length_ofFn, ne_eq, not_true_eq_false, ite_false]
  have encode : (List.range 32).map (fun index => aesPythonAffineBoolRow (List.ofFn z)
      ((List.ofFn masks).getD index 0)
      ((List.ofFn (fun i => aesPythonBoolToNat (constants i))).getD index 0)) =
      List.ofFn (fun i => aesPythonAffineBoolRow (List.ofFn z) (masks i)
        (aesPythonBoolToNat (constants i))) := by rfl
  rw [encode]
  congr 2
  funext i
  exact aes_python_affine_bool_row z (masks i) (constants i)

theorem aes_python_mix_inverse_concrete_call (z : Assignment 32) :
    aesPythonAffineBoolCall (List.ofFn z) aesPythonMixInverseMaskTuple
      aesPythonMixZeroTuple aesPythonMixReverseBasisTuple =
      some (List.ofFn (xagApplyLinearRows aesMixInverseSourceRows z)) := by
  rw [aes_python_mix_mask_globals.2, aes_python_mix_reverse_basis_global]
  change aesPythonAffineBoolCall (List.ofFn z) _
    (List.ofFn (fun _ : Fin 32 => aesPythonBoolToNat false)) _ = _
  rw [aes_python_affine_bool_call32]
  congr 2
  funext i
  rw [aes_source_mix_inverse_mask_support i]
  rw [Bool.false_xor]
  rfl

/-- Exact value-list agreement with the actual expanded inverse transform.
Mutable state/container alias relationships and symbolic markers are separate. -/
theorem aes_python_mix_inverse_concrete_agrees_expanded (z : Assignment 32) :
    aesPythonAffineBoolCall (List.ofFn z) aesPythonMixInverseMaskTuple
      aesPythonMixZeroTuple aesPythonMixReverseBasisTuple =
      some ((aesPythonInverseExpandedList (aesSourceByteSlices (List.ofFn z))).flatten) := by
  rw [aes_python_mix_inverse_concrete_call, aes_python_inverse_list_all_inputs]

end CryptoQUBO
