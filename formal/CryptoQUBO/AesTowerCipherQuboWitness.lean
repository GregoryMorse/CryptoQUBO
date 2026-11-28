module
public import CryptoQUBO.AesGenericCipherQuboWitness
public import CryptoQUBO.AesTowerCipherQuboFamily
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO
variable (byte : AesTowerForwardByteCertificate)

theorem aes_tower_cipher_canonical_zero_witness (size : AesKeySize)
    (key : AesOriginalKey size) (input : AesState) :
    ∃ s : Assignment (constraintFamilyAuxiliaryCount ((aesTowerCipherConstraints byte) size)),
      ((aesTowerCipherQubo byte) size).eval
        (joinAssignment (aesForward32CipherCanonicalLogical size key input) s)=0 :=
  (((aes_tower_cipher_qubo_encodes_trace byte) size).zero_iff
    (aesForward32CipherCanonicalLogical size key input)).mpr
      (aes_forward32_cipher_canonical_graph size key input)

end CryptoQUBO
