module
public import CryptoQUBO.AesSourceInverseCipherQubo
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO

/-! Counts for the mathematical constraint layout. These are not claims about
the dimensions or coefficients of an independently exported legacy fixture. -/

theorem aes_source_inverse_cipher_round_auxiliary_count
    {byteAux : Nat} (byte : AesVariableAuxInverseByteCertificate byteAux)
    (size : AesKeySize) :
    constraintFamilyAuxiliaryCount (aesSourceInverseCipherRoundConstraints byte size) =
      match size with
      | .aes128 => 160 * byteAux + 8448
      | .aes192 => 192 * byteAux + 10240
      | .aes256 => 224 * byteAux + 12032 := by
  have count (round : Fin (aesRoundCount size + 1)) :
      (aesSourceInverseCipherRoundConstraint byte size round).auxiliaryCount =
        if round.val = 0 then 128 else if round.val = aesRoundCount size
        then 128 + (byteAux * 16 + 128)
        else 256 + ((byteAux * 16 + 512) + 128) := by
    unfold aesSourceInverseCipherRoundConstraint pullbackCompiledConstraint
    dsimp
    unfold aesSourceInverseCipherRoundLocalConstraint
    split <;> try rfl
    split <;> rfl
  rw [constraint_family_auxiliary_count]
  unfold aesSourceInverseCipherRoundConstraints
  rw [List.map_ofFn]
  simp only [Function.comp_def, count]
  cases size <;> simp [aesRoundCount, List.ofFn_succ] <;> omega

theorem aes_source_inverse_cipher_auxiliary_count_formula
    {keyAux byteAux : Nat} (keyByte : AesVariableAuxByteCertificate keyAux)
    (byte : AesVariableAuxInverseByteCertificate byteAux) (size : AesKeySize) :
    constraintFamilyAuxiliaryCount (aesSourceInverseCipherConstraints keyByte byte size) =
      match size with
      | .aes128 => 40 * keyAux + 160 * byteAux + 10048
      | .aes192 => 32 * keyAux + 192 * byteAux + 11968
      | .aes256 => 52 * keyAux + 224 * byteAux + 14112 := by
  rw [aesSourceInverseCipherConstraints, aes_cipher_constraint_append_auxiliary_count,
    aes_cipher_key_constraints_auxiliary_count, aes_key_schedule_auxiliary_count_formula,
    aes_source_inverse_cipher_round_auxiliary_count]
  cases size <;> simp only [] <;> omega

/-- All existential variables of the flat encoding, including intermediate wires. -/
theorem aes_source_inverse_cipher_flat_auxiliary_count_formula
    {keyAux byteAux : Nat} (keyByte : AesVariableAuxByteCertificate keyAux)
    (byte : AesVariableAuxInverseByteCertificate byteAux) (size : AesKeySize) :
    aesCipherIntermediateCount size +
      constraintFamilyAuxiliaryCount (aesSourceInverseCipherConstraints keyByte byte size) =
      match size with
      | .aes128 => 40 * keyAux + 160 * byteAux + 12608
      | .aes192 => 32 * keyAux + 192 * byteAux + 14976
      | .aes256 => 52 * keyAux + 224 * byteAux + 17568 := by
  rw [aes_source_inverse_cipher_auxiliary_count_formula]
  cases size <;> change _ + _ = _ <;>
    simp only [aesCipherIntermediateCount, aesExpandedWordCount, aesKeyWords, aesRoundCount] <;>
    omega

/-- The exact dimension used by the flat polynomial's assignment type. -/
theorem aes_source_inverse_cipher_flat_dimension_formula
    {keyAux byteAux : Nat} (keyByte : AesVariableAuxByteCertificate keyAux)
    (byte : AesVariableAuxInverseByteCertificate byteAux) (size : AesKeySize) :
    aesCipherExternalCount size + (aesCipherIntermediateCount size +
      constraintFamilyAuxiliaryCount (aesSourceInverseCipherConstraints keyByte byte size)) =
      match size with
      | .aes128 => 40 * keyAux + 160 * byteAux + 12992
      | .aes192 => 32 * keyAux + 192 * byteAux + 15424
      | .aes256 => 52 * keyAux + 224 * byteAux + 18080 := by
  rw [aes_source_inverse_cipher_flat_auxiliary_count_formula]
  cases size <;> simp only [aesCipherExternalCount, aesKeyWords] <;> omega

end CryptoQUBO
