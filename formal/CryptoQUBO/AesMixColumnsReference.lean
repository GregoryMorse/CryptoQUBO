module
public import CryptoQUBO.AesColumnCoordinates
public import CryptoQUBO.AesFixedMultipliers
public import CryptoQUBO.AesMixColumnRows
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 50000
set_option maxHeartbeats 200000000
namespace CryptoQUBO

def aesMixForwardCoefficient (i j : Fin 4) : Fin 7 :=
  (([[1,2,0,0],[0,1,2,0],[0,0,1,2],[2,0,0,1]] : List (List (Fin 7))).getD i.val []).getD j.val 0

def aesMixInverseCoefficient (i j : Fin 4) : Fin 7 :=
  (([[6,4,5,3],[3,6,4,5],[5,3,6,4],[4,5,3,6]] : List (List (Fin 7))).getD i.val []).getD j.val 0

def aesColumnMatrixReference (coefficients : Fin 4 → Fin 4 → Fin 7)
    (column : AesColumn) : AesColumn :=
  fun i => aesByteSupportXor
    (fun j => aesPolynomialMul (aesFixedMulConstant (coefficients i j)) (column j))
    [0,1,2,3]

def aesColumnMatrixSupports (coefficients : Fin 4 → Fin 4 → Fin 7)
    (i : Fin 32) : List (Fin 32) :=
  xagComposeSupportRows
    (fun j => (aesFixedMulSupports (coefficients (aesColumnRow i) j)
      (aesColumnBit i)).map (aesColumnIndex j)) [0,1,2,3]

theorem aes_column_matrix_bits (coefficients : Fin 4 → Fin 4 → Fin 7)
    (column : AesColumn) (i : Fin 32) :
    aesColumnLsbAssignment (aesColumnMatrixReference coefficients column) i=
      xagSupportParity (aesColumnMatrixSupports coefficients i)
        (aesColumnLsbAssignment column) := by
  rw [aesColumnLsbAssignment,aesColumnMatrixReference,aes_lsb_support_xor,
    aesColumnMatrixSupports,xag_support_row_composition_parity]
  apply congrArg (xagSupportParity ([0,1,2,3] : List (Fin 4)))
  funext j
  rw [aes_fixed_multiplier_bit_certificate,xag_support_reindex]
  apply congrArg (xagSupportParity
    (aesFixedMulSupports (coefficients (aesColumnRow i) j) (aesColumnBit i)))
  funext b
  exact (aes_column_lsb_at column j b).symm

theorem aes_mixcolumn_forward_fips_coefficients :
    ∀ i j : Fin 32,
      xagAffineLinear (xagSupportAffine (aesMixForwardSourceRows i)) j%2=
        xagAffineLinear (xagSupportAffine
          (aesColumnMatrixSupports aesMixForwardCoefficient i)) j%2 := by
  decide +kernel

theorem aes_mixcolumn_inverse_fips_coefficients :
    ∀ i j : Fin 32,
      xagAffineLinear (xagSupportAffine (aesMixInverseSourceRows i)) j%2=
        xagAffineLinear (xagSupportAffine
          (aesColumnMatrixSupports aesMixInverseCoefficient i)) j%2 := by
  decide +kernel

def aesMixColumnReference : AesColumn → AesColumn :=
  aesColumnMatrixReference aesMixForwardCoefficient

def aesInverseMixColumnReference : AesColumn → AesColumn :=
  aesColumnMatrixReference aesMixInverseCoefficient

theorem aes_mixcolumn_forward_fips_bits (column : AesColumn) :
    xagApplyLinearRows aesMixForwardSourceRows (aesColumnLsbAssignment column)=
      aesColumnLsbAssignment (aesMixColumnReference column) := by
  funext i
  exact (xag_support_mod_two_congr _ _
    (aes_mixcolumn_forward_fips_coefficients i) (aesColumnLsbAssignment column)).trans
      (aes_column_matrix_bits aesMixForwardCoefficient column i).symm

theorem aes_mixcolumn_inverse_fips_bits (column : AesColumn) :
    xagApplyLinearRows aesMixInverseSourceRows (aesColumnLsbAssignment column)=
      aesColumnLsbAssignment (aesInverseMixColumnReference column) := by
  funext i
  exact (xag_support_mod_two_congr _ _
    (aes_mixcolumn_inverse_fips_coefficients i) (aesColumnLsbAssignment column)).trans
      (aes_column_matrix_bits aesMixInverseCoefficient column i).symm

theorem aes_inverse_mixcolumn_reference (column : AesColumn) :
    aesInverseMixColumnReference (aesMixColumnReference column)=column := by
  apply aes_column_lsb_injective
  rw [← aes_mixcolumn_inverse_fips_bits,← aes_mixcolumn_forward_fips_bits,
    aes_mixcolumn_inverse_forward]

theorem aes_mixcolumn_inverse_reference (column : AesColumn) :
    aesMixColumnReference (aesInverseMixColumnReference column)=column := by
  apply aes_column_lsb_injective
  rw [← aes_mixcolumn_forward_fips_bits,← aes_mixcolumn_inverse_fips_bits,
    aes_mixcolumn_forward_inverse]

theorem aes_mixcolumn_reverse_fips (x y : AesColumn) :
    (∀ i, xagSupportParity (aesMixForwardSourceRows i)
      (aesColumnLsbAssignment y)=aesColumnLsbAssignment x i) ↔
        y=aesInverseMixColumnReference x := by
  rw [aes_mixcolumn_reverse_equations,aes_mixcolumn_inverse_fips_bits]
  constructor
  · intro h
    exact aes_column_lsb_injective h
  · intro h
    rw [h]

end CryptoQUBO
