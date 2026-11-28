module
public import CryptoQUBO.AesMixColumnRows
public import CryptoQUBO.CurrentAffineSourceExpansion
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option maxRecDepth 50000
namespace CryptoQUBO

-- Exact packed rows supplied by the pinned AES affine-output caller.
-- Source identity and basis-generation correspondence are accounted separately.
def aesSourceMixForwardMasks (i : Nat) : Nat :=
  ([16875904, 33719169, 67372546, 134777988, 269523080, 538980368, 1077960736, 2155921472, 25264129, 42172674, 67502596, 143426568, 278431760, 540020768, 1080041536, 2160083072, 2172649729, 2206269954, 100795396, 2357463048, 2559053840, 806363168, 1612726336, 3225452672, 2147549569, 2164392579, 33817606, 2215118988, 2282754200, 270540848, 541081696, 1082163392] : List Nat).getD i 0

def aesSourceMixInverseMasks (i : Nat) : Nat :=
  ([560046560, 1654842145, 3292907075, 2850762087, 1924594222, 3832345692, 3369658552, 2427506800, 1637998625, 2732794210, 1170621380, 3945621417, 3069849202, 1827953892, 3639130312, 2966450320, 2715820385, 3810615970, 3326329925, 761768427, 4197348022, 4099728492, 3904424152, 3497038000, 3760284065, 560112355, 1136936390, 1739189037, 779269882, 1558473972, 3100170472, 1888530640] : List Nat).getD i 0

theorem aes_source_mix_forward_mask_support : ∀ i : Fin 32,
    currentAffineMaskSupport 32 (aesSourceMixForwardMasks i) = aesMixForwardSourceRows i := by
  decide +kernel

theorem aes_source_mix_inverse_mask_support : ∀ i : Fin 32,
    currentAffineMaskSupport 32 (aesSourceMixInverseMasks i) = aesMixInverseSourceRows i := by
  decide +kernel

theorem aes_source_mix_reverse_basis_inverse :
    currentAffineBasisInverseCheck (currentAffineMaskRows 32 aesSourceMixInverseMasks)
      (currentAffineMaskRows 32 aesSourceMixForwardMasks) = true := by
  have hf : currentAffineMaskRows 32 aesSourceMixForwardMasks = aesMixForwardSourceRows :=
    funext aes_source_mix_forward_mask_support
  have hi : currentAffineMaskRows 32 aesSourceMixInverseMasks = aesMixInverseSourceRows :=
    funext aes_source_mix_inverse_mask_support
  rw [hf, hi]
  exact decide_eq_true aes_mixcolumn_inverse_forward_coefficients

/-- Exact source row combinations preserve the complete affine system,
including arbitrary constants and aliased/repeated input/output names. -/
theorem aes_source_mix_reverse_expansion (outputs inputs : Fin 32 → String)
    (constants : Fin 32 → Bool) (value : String → Bool) :
    currentAffineSystemTruth
      (currentAffineSourceExpandedRows outputs inputs (fun i => aesSourceMixInverseMasks i) constants
        aesSourceMixForwardMasks) value ↔
      currentAffineSystemTruth
        (List.ofFn (currentAffineSourceRows outputs inputs (fun i => aesSourceMixInverseMasks i) constants)) value := by
  rw [current_affine_source_system_basis]
  exact current_affine_basis_transform_correct _ _ _ aes_source_mix_reverse_basis_inverse value

/-- No omitted offset, distinct-name or positive-size premise is needed to
identify the actual zero-constant inverse graph under the named wire codec. -/
theorem aes_source_mix_original_graph (outputs inputs : Fin 32 → String)
    (value : String → Bool) :
    currentAffineSystemTruth
      (List.ofFn (currentAffineSourceRows outputs inputs (fun i => aesSourceMixInverseMasks i) (fun _ => false))) value ↔
      ∀ i, value (outputs i) =
        xagApplyLinearRows aesMixInverseSourceRows (fun j => value (inputs j)) i := by
  simp only [currentAffineSystemTruth, List.mem_ofFn, forall_exists_index,
    forall_apply_eq_imp_iff, ← current_affine_row_error_false]
  apply forall_congr'
  intro i
  rw [currentAffineSourceRows, current_affine_source_state_error,
    aes_source_mix_inverse_mask_support]
  simp only [currentXorListParity, List.foldr_cons, List.foldr_nil, Bool.xor_false, xagApplyLinearRows]
  cases value (outputs i) <;>
    cases xagSupportParity (aesMixInverseSourceRows i) (fun j => value (inputs j)) <;> decide

theorem aes_source_mix_reverse_graph (outputs inputs : Fin 32 → String)
    (value : String → Bool) :
    currentAffineSystemTruth
      (currentAffineSourceExpandedRows outputs inputs (fun i => aesSourceMixInverseMasks i) (fun _ => false)
        aesSourceMixForwardMasks) value ↔
      ∀ i, value (outputs i) =
        xagApplyLinearRows aesMixInverseSourceRows (fun j => value (inputs j)) i :=
  (aes_source_mix_reverse_expansion outputs inputs (fun _ => false) value).trans
    (aes_source_mix_original_graph outputs inputs value)

/-- Instantiate the accepted projector with this exact AES caller, retaining
one simultaneous reconstruction valuation and every outside-name value. -/
theorem aes_source_mix_reverse_projected_graph (outputs inputs : Fin 32 → String)
    (hidden : List String) (after : List (Finset String × Bool))
    (trace : CurrentAffineProjectionTrace hidden
      (currentAffineSourceExpandedRows outputs inputs (fun i => aesSourceMixInverseMasks i) (fun _ => false)
        aesSourceMixForwardMasks) after) (value : String → Bool) :
    currentAffineSystemTruth (currentAffineCleanup after []) value ↔
      ∃ (original : String → Bool), (∀ name, name ∉ hidden → original name = value name) ∧
        ∀ i, original (outputs i) =
          xagApplyLinearRows aesMixInverseSourceRows (fun j => original (inputs j)) i := by
  rw [current_affine_projected_system_complete hidden _ after trace value]
  simp_rw [aes_source_mix_reverse_graph]

theorem aes_source_mix_four_column_graph (outputs inputs : Fin 4 → Fin 32 → String)
    (value : String → Bool) :
    (∀ column, currentAffineSystemTruth
      (currentAffineSourceExpandedRows (outputs column) (inputs column) (fun i => aesSourceMixInverseMasks i)
        (fun _ => false) aesSourceMixForwardMasks) value) ↔
      ∀ column i, value (outputs column i) =
        xagApplyLinearRows aesMixInverseSourceRows (fun j => value (inputs column j)) i :=
  forall_congr' (fun column => aes_source_mix_reverse_graph (outputs column) (inputs column) value)

end CryptoQUBO
