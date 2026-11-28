module
public import CryptoQUBO.AesTowerDefaultInverseCipherQubos
public import CryptoQUBO.PaperInverse34ByteEncoding
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- The selected mathematical inverse-byte program, in its proved MSB port order. -/
def paperInverse34ByteCertificate : AesVariableAuxInverseByteCertificate 125 :=
  ⟨paperInverse34ProgramQubo, ⟨paper_inverse34_program_encodes_bytes,
    paper_inverse34_program_global_nonnegative⟩⟩

/-- Retain the accepted forward key-schedule formulas for all three key sizes. -/
def paperInverse34CipherQubo (size : AesKeySize) :=
  aesSourceInverseCipherFlatQubo (aesTowerDefaultInverseKeyByteCertificate size)
    paperInverse34ByteCertificate size

theorem paper_inverse34_cipher_byte_formula :
    paperInverse34ByteCertificate.qubo = paperInverse34ProgramQubo := rfl

theorem paper_inverse34_cipher_key_formulas :
    (aesTowerDefaultInverseKeyByteCertificate .aes128).qubo = towerForward4MsbQubo ∧
    (aesTowerDefaultInverseKeyByteCertificate .aes192).qubo = towerForward4MsbQubo ∧
    (aesTowerDefaultInverseKeyByteCertificate .aes256).qubo = towerForward0MsbQubo :=
  ⟨aes_tower_default_inverse_bytes_aes128.1,
    aes_tower_default_inverse_bytes_aes192.1, aes_tower_default_inverse_bytes_aes256.1⟩

theorem paper_inverse34_cipher_qubo_global_nonnegative (size : AesKeySize)
    (z : Assignment (aesCipherExternalCount size +
      (aesCipherIntermediateCount size + constraintFamilyAuxiliaryCount
        (aesSourceInverseCipherConstraints (aesTowerDefaultInverseKeyByteCertificate size)
          paperInverse34ByteCertificate size)))) :
    0 ≤ (paperInverse34CipherQubo size).eval z :=
  aes_source_inverse_cipher_flat_qubo_global_nonnegative
    (aesTowerDefaultInverseKeyByteCertificate size) paperInverse34ByteCertificate size z

theorem paper_inverse34_cipher_qubo_encodes_encrypt (size : AesKeySize) :
    Encodes
      (fun (x : Assignment (aesCipherExternalCount size))
        (s : Assignment (aesCipherIntermediateCount size + constraintFamilyAuxiliaryCount
          (aesSourceInverseCipherConstraints (aesTowerDefaultInverseKeyByteCertificate size)
            paperInverse34ByteCertificate size))) =>
        (paperInverse34CipherQubo size).eval (joinAssignment x s))
      (AesCipherExternalEncryptGraph size) :=
  aes_source_inverse_cipher_flat_qubo_encodes_encrypt
    (aesTowerDefaultInverseKeyByteCertificate size) paperInverse34ByteCertificate size

theorem paper_inverse34_cipher_qubo_encodes_decrypt (size : AesKeySize) :
    Encodes
      (fun (x : Assignment (aesCipherExternalCount size))
        (s : Assignment (aesCipherIntermediateCount size + constraintFamilyAuxiliaryCount
          (aesSourceInverseCipherConstraints (aesTowerDefaultInverseKeyByteCertificate size)
            paperInverse34ByteCertificate size))) =>
        (paperInverse34CipherQubo size).eval (joinAssignment x s))
      (AesCipherExternalDecryptGraph size) :=
  aes_source_inverse_cipher_flat_qubo_encodes_decrypt
    (aesTowerDefaultInverseKeyByteCertificate size) paperInverse34ByteCertificate size

/-- Explicit internal-wire projection, without an assumed preservation premise. -/
theorem paper_inverse34_cipher_qubo_encodes_trace (size : AesKeySize) :
    Encodes
      (fun (x : Assignment (aesCipherExternalCount size))
        (s : Assignment (aesCipherIntermediateCount size + constraintFamilyAuxiliaryCount
          (aesSourceInverseCipherConstraints (aesTowerDefaultInverseKeyByteCertificate size)
            paperInverse34ByteCertificate size))) =>
        (paperInverse34CipherQubo size).eval (joinAssignment x s))
      (fun x => ∃ r : Assignment (aesCipherIntermediateCount size),
        AesCipherTraceGraph size (aesCipherUnflattenLogical size (joinAssignment x r))) :=
  aes_source_inverse_cipher_flat_qubo_encodes_trace_projection
    (aesTowerDefaultInverseKeyByteCertificate size) paperInverse34ByteCertificate size

end CryptoQUBO
