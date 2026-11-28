module
public import CryptoQUBO.AesTowerDefaultInverseCipherQubos
public import CryptoQUBO.OptimizedInverse34SourceEncoding
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- The selected finite inverse-byte polynomial, in its proved MSB port order. -/
def optimizedInverse34SelectedByteCertificate : AesVariableAuxInverseByteCertificate 125 :=
  ⟨optimizedInverse34SourceQubo, ⟨optimized_inverse34_source_qubo_encodes_bytes,
    optimized_inverse34_source_global_nonnegative⟩⟩

/-- Retain the exact, independently certified forward key schedule. -/
def optimizedInverse34SelectedCipherQubo (size : AesKeySize) :=
  aesSourceInverseCipherFlatQubo (aesTowerDefaultInverseKeyByteCertificate size)
    optimizedInverse34SelectedByteCertificate size

theorem optimized_inverse34_selected_cipher_byte_formula :
    optimizedInverse34SelectedByteCertificate.qubo = optimizedInverse34SourceQubo := rfl

theorem optimized_inverse34_selected_cipher_key_formulas :
    (aesTowerDefaultInverseKeyByteCertificate .aes128).qubo = towerForward4MsbQubo ∧
    (aesTowerDefaultInverseKeyByteCertificate .aes192).qubo = towerForward4MsbQubo ∧
    (aesTowerDefaultInverseKeyByteCertificate .aes256).qubo = towerForward0MsbQubo :=
  ⟨aes_tower_default_inverse_bytes_aes128.1,
    aes_tower_default_inverse_bytes_aes192.1, aes_tower_default_inverse_bytes_aes256.1⟩

theorem optimized_inverse34_selected_cipher_qubo_global_nonnegative (size : AesKeySize)
    (z : Assignment (aesCipherExternalCount size +
      (aesCipherIntermediateCount size + constraintFamilyAuxiliaryCount
        (aesSourceInverseCipherConstraints (aesTowerDefaultInverseKeyByteCertificate size)
          optimizedInverse34SelectedByteCertificate size)))) :
    0 ≤ (optimizedInverse34SelectedCipherQubo size).eval z :=
  aes_source_inverse_cipher_flat_qubo_global_nonnegative
    (aesTowerDefaultInverseKeyByteCertificate size) optimizedInverse34SelectedByteCertificate size z

theorem optimized_inverse34_selected_cipher_qubo_encodes_encrypt (size : AesKeySize) :
    Encodes
      (fun (x : Assignment (aesCipherExternalCount size))
        (s : Assignment (aesCipherIntermediateCount size + constraintFamilyAuxiliaryCount
          (aesSourceInverseCipherConstraints (aesTowerDefaultInverseKeyByteCertificate size)
            optimizedInverse34SelectedByteCertificate size))) =>
        (optimizedInverse34SelectedCipherQubo size).eval (joinAssignment x s))
      (AesCipherExternalEncryptGraph size) :=
  aes_source_inverse_cipher_flat_qubo_encodes_encrypt
    (aesTowerDefaultInverseKeyByteCertificate size) optimizedInverse34SelectedByteCertificate size

theorem optimized_inverse34_selected_cipher_qubo_encodes_decrypt (size : AesKeySize) :
    Encodes
      (fun (x : Assignment (aesCipherExternalCount size))
        (s : Assignment (aesCipherIntermediateCount size + constraintFamilyAuxiliaryCount
          (aesSourceInverseCipherConstraints (aesTowerDefaultInverseKeyByteCertificate size)
            optimizedInverse34SelectedByteCertificate size))) =>
        (optimizedInverse34SelectedCipherQubo size).eval (joinAssignment x s))
      (AesCipherExternalDecryptGraph size) :=
  aes_source_inverse_cipher_flat_qubo_encodes_decrypt
    (aesTowerDefaultInverseKeyByteCertificate size) optimizedInverse34SelectedByteCertificate size

/-- Explicit internal-wire projection, without an assumed preservation premise. -/
theorem optimized_inverse34_selected_cipher_qubo_encodes_trace (size : AesKeySize) :
    Encodes
      (fun (x : Assignment (aesCipherExternalCount size))
        (s : Assignment (aesCipherIntermediateCount size + constraintFamilyAuxiliaryCount
          (aesSourceInverseCipherConstraints (aesTowerDefaultInverseKeyByteCertificate size)
            optimizedInverse34SelectedByteCertificate size))) =>
        (optimizedInverse34SelectedCipherQubo size).eval (joinAssignment x s))
      (fun x => ∃ r : Assignment (aesCipherIntermediateCount size),
        AesCipherTraceGraph size (aesCipherUnflattenLogical size (joinAssignment x r))) :=
  aes_source_inverse_cipher_flat_qubo_encodes_trace_projection
    (aesTowerDefaultInverseKeyByteCertificate size) optimizedInverse34SelectedByteCertificate size

end CryptoQUBO
