module
public import CryptoQUBO.AesVariableAuxCipherQubo
public import CryptoQUBO.PaperForward29ByteEncoding
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- The paper's Forward29 byte encoder, built from its gate and cache layout. -/
def paperForward29ByteCertificate : AesVariableAuxByteCertificate 201 :=
  ⟨paperForward29ProgramQubo,
    ⟨paper_forward29_program_encodes_bytes, paper_forward29_program_global_nonnegative⟩⟩

def paperForward29CipherQubo (size : AesKeySize) :
    Quadratic (aesCipherExternalCount size +
      (aesCipherIntermediateCount size +
        constraintFamilyAuxiliaryCount
          (aesVariableAuxCipherConstraints paperForward29ByteCertificate size))) :=
  aesVariableAuxCipherFlatQubo paperForward29ByteCertificate size

theorem paper_forward29_cipher_qubo_encodes_encrypt (size : AesKeySize) :
    Encodes
      (fun (x : Assignment (aesCipherExternalCount size))
        (s : Assignment (aesCipherIntermediateCount size +
          constraintFamilyAuxiliaryCount
            (aesVariableAuxCipherConstraints paperForward29ByteCertificate size))) =>
        (paperForward29CipherQubo size).eval (joinAssignment x s))
      (AesCipherExternalEncryptGraph size) :=
  aes_variable_aux_cipher_flat_qubo_encodes_encrypt paperForward29ByteCertificate size

theorem paper_forward29_cipher_qubo_encodes_decrypt (size : AesKeySize) :
    Encodes
      (fun (x : Assignment (aesCipherExternalCount size))
        (s : Assignment (aesCipherIntermediateCount size +
          constraintFamilyAuxiliaryCount
            (aesVariableAuxCipherConstraints paperForward29ByteCertificate size))) =>
        (paperForward29CipherQubo size).eval (joinAssignment x s))
      (AesCipherExternalDecryptGraph size) :=
  aes_variable_aux_cipher_flat_qubo_encodes_decrypt paperForward29ByteCertificate size

theorem paper_forward29_cipher_qubo_global_nonnegative (size : AesKeySize)
    (z : Assignment (aesCipherExternalCount size +
      (aesCipherIntermediateCount size +
        constraintFamilyAuxiliaryCount
          (aesVariableAuxCipherConstraints paperForward29ByteCertificate size)))) :
    0 ≤ (paperForward29CipherQubo size).eval z :=
  aes_variable_aux_cipher_flat_qubo_global_nonnegative paperForward29ByteCertificate size z

end CryptoQUBO
