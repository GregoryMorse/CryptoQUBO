module
public import CryptoQUBO.AesMixColumnPadding
public import CryptoQUBO.AesMixColumnsReference
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def aesMixForwardColumnQubo : Quadratic 128 :=
  quboRowQubo aesMixForwardPaddedInput

theorem aes_mixcolumn_forward_row_apply (x : Assignment 32) :
    quboRowApply aesMixForwardPaddedInput x=
      xagApplyLinearRows aesMixForwardSourceRows x := by
  funext row
  exact aes_mixcolumn_forward_padding_parity row x

theorem aes_mixcolumn_forward_column_qubo_encodes_bits :
    Encodes
      (fun (xy : Assignment 32 × Assignment 32) (s : Assignment 64) =>
        aesMixForwardColumnQubo.eval (joinAssignment (joinAssignment xy.1 xy.2) s))
      (fun xy => xy.2=xagApplyLinearRows aesMixForwardSourceRows xy.1) := by
  have h := qubo_row_qubo_encodes aesMixForwardPaddedInput
  refine ⟨h.nonnegative,?_⟩
  intro xy
  have hz := h.zero_iff xy
  rw [aes_mixcolumn_forward_row_apply] at hz
  exact hz

theorem aes_mixcolumn_forward_column_qubo_encodes_bytes :
    Encodes
      (fun (xy : AesColumn × AesColumn) (s : Assignment 64) =>
        aesMixForwardColumnQubo.eval (joinAssignment
          (joinAssignment (aesColumnLsbAssignment xy.1) (aesColumnLsbAssignment xy.2)) s))
      (fun xy => xy.2=aesMixColumnReference xy.1) := by
  refine ⟨fun xy s => aes_mixcolumn_forward_column_qubo_encodes_bits.nonnegative
    (aesColumnLsbAssignment xy.1,aesColumnLsbAssignment xy.2) s,?_⟩
  intro xy
  have hz := aes_mixcolumn_forward_column_qubo_encodes_bits.zero_iff
    (aesColumnLsbAssignment xy.1,aesColumnLsbAssignment xy.2)
  dsimp only at hz
  rw [aes_mixcolumn_forward_fips_bits] at hz
  constructor
  · intro h
    exact aes_column_lsb_injective (hz.mp h)
  · intro h
    apply hz.mpr
    rw [h]

theorem aes_mixcolumn_forward_column_qubo_global_nonnegative
    (z : Assignment 128) : 0≤aesMixForwardColumnQubo.eval z :=
  qubo_row_qubo_global_nonnegative aesMixForwardPaddedInput z

def aesMixInverseColumnQubo : Quadratic 192 :=
  quboRowQubo aesMixInversePaddedInput

theorem aes_mixcolumn_inverse_row_apply (x : Assignment 32) :
    quboRowApply aesMixInversePaddedInput x=
      xagApplyLinearRows aesMixInverseSourceRows x := by
  funext row
  exact aes_mixcolumn_inverse_padding_parity row x

theorem aes_mixcolumn_inverse_column_qubo_encodes_bits :
    Encodes
      (fun (xy : Assignment 32 × Assignment 32) (s : Assignment 128) =>
        aesMixInverseColumnQubo.eval (joinAssignment (joinAssignment xy.1 xy.2) s))
      (fun xy => xy.2=xagApplyLinearRows aesMixInverseSourceRows xy.1) := by
  have h := qubo_row_qubo_encodes aesMixInversePaddedInput
  refine ⟨h.nonnegative,?_⟩
  intro xy
  have hz := h.zero_iff xy
  rw [aes_mixcolumn_inverse_row_apply] at hz
  exact hz

theorem aes_mixcolumn_inverse_column_qubo_encodes_bytes :
    Encodes
      (fun (xy : AesColumn × AesColumn) (s : Assignment 128) =>
        aesMixInverseColumnQubo.eval (joinAssignment
          (joinAssignment (aesColumnLsbAssignment xy.1) (aesColumnLsbAssignment xy.2)) s))
      (fun xy => xy.2=aesInverseMixColumnReference xy.1) := by
  refine ⟨fun xy s => aes_mixcolumn_inverse_column_qubo_encodes_bits.nonnegative
    (aesColumnLsbAssignment xy.1,aesColumnLsbAssignment xy.2) s,?_⟩
  intro xy
  have hz := aes_mixcolumn_inverse_column_qubo_encodes_bits.zero_iff
    (aesColumnLsbAssignment xy.1,aesColumnLsbAssignment xy.2)
  dsimp only at hz
  rw [aes_mixcolumn_inverse_fips_bits] at hz
  constructor
  · intro h
    exact aes_column_lsb_injective (hz.mp h)
  · intro h
    apply hz.mpr
    rw [h]

theorem aes_mixcolumn_inverse_column_qubo_global_nonnegative
    (z : Assignment 192) : 0≤aesMixInverseColumnQubo.eval z :=
  qubo_row_qubo_global_nonnegative aesMixInversePaddedInput z

end CryptoQUBO
