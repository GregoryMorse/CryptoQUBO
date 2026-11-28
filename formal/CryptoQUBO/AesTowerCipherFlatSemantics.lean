module
public import CryptoQUBO.AesGenericCipherFlatSemantics
public import CryptoQUBO.AesTowerCipherFlatQubo
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO
variable (byte : AesTowerForwardByteCertificate)

theorem aes_tower_cipher_flat_qubo_encodes_encrypt (size : AesKeySize) :
    Encodes
      (fun (x : Assignment (aesCipherExternalCount size))
        (s : Assignment (aesCipherIntermediateCount size+
          constraintFamilyAuxiliaryCount ((aesTowerCipherConstraints byte) size))) =>
        ((aesTowerCipherFlatQubo byte) size).eval (joinAssignment x s))
      (AesCipherExternalEncryptGraph size) := by
  have he := (aes_tower_cipher_flat_qubo_encodes_trace_projection byte) size
  exact ⟨he.nonnegative,fun x => (he.zero_iff x).trans
    (aes_cipher_flat_trace_projection_iff_encrypt size x)⟩

theorem aes_tower_cipher_flat_qubo_encodes_decrypt (size : AesKeySize) :
    Encodes
      (fun (x : Assignment (aesCipherExternalCount size))
        (s : Assignment (aesCipherIntermediateCount size+
          constraintFamilyAuxiliaryCount ((aesTowerCipherConstraints byte) size))) =>
        ((aesTowerCipherFlatQubo byte) size).eval (joinAssignment x s))
      (AesCipherExternalDecryptGraph size) := by
  have he := (aes_tower_cipher_flat_qubo_encodes_encrypt byte) size
  exact ⟨he.nonnegative,fun x => (he.zero_iff x).trans
    (aes_cipher_external_encrypt_iff_decrypt size x)⟩

end CryptoQUBO
