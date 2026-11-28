module
public import CryptoQUBO.AesSourceInverseCipherQubo
public import CryptoQUBO.AesTowerForwardByteCertificate
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def towerForward0VariableByteCertificate : AesVariableAuxByteCertificate 94 :=
  ⟨towerForward0MsbQubo,⟨tower_forward0_msb_qubo_encodes_bytes,
    tower_forward0_msb_qubo_global_nonnegative⟩⟩

def towerForward4VariableByteCertificate : AesVariableAuxByteCertificate 94 :=
  ⟨towerForward4MsbQubo,⟨tower_forward4_msb_qubo_encodes_bytes,
    tower_forward4_msb_qubo_global_nonnegative⟩⟩

def towerInverse0VariableByteCertificate : AesVariableAuxInverseByteCertificate 94 :=
  ⟨towerInverse0MsbQubo,⟨tower_inverse0_msb_qubo_encodes_bytes,
    tower_inverse0_msb_qubo_global_nonnegative⟩⟩

def towerInverse4VariableByteCertificate : AesVariableAuxInverseByteCertificate 94 :=
  ⟨towerInverse4MsbQubo,⟨tower_inverse4_msb_qubo_encodes_bytes,
    tower_inverse4_msb_qubo_global_nonnegative⟩⟩

def aesTowerDefaultInverseKeyByteCertificate (size : AesKeySize) :
    AesVariableAuxByteCertificate 94 :=
  match size with
  | .aes128 => towerForward4VariableByteCertificate
  | .aes192 => towerForward4VariableByteCertificate
  | .aes256 => towerForward0VariableByteCertificate

def aesTowerDefaultInverseDataByteCertificate (size : AesKeySize) :
    AesVariableAuxInverseByteCertificate 94 :=
  match size with
  | .aes128 => towerInverse0VariableByteCertificate
  | .aes192 => towerInverse4VariableByteCertificate
  | .aes256 => towerInverse0VariableByteCertificate

theorem aes_tower_default_inverse_bytes_aes128 :
    (aesTowerDefaultInverseKeyByteCertificate .aes128).qubo=towerForward4MsbQubo ∧
    (aesTowerDefaultInverseDataByteCertificate .aes128).qubo=towerInverse0MsbQubo :=
  ⟨rfl,rfl⟩

theorem aes_tower_default_inverse_bytes_aes192 :
    (aesTowerDefaultInverseKeyByteCertificate .aes192).qubo=towerForward4MsbQubo ∧
    (aesTowerDefaultInverseDataByteCertificate .aes192).qubo=towerInverse4MsbQubo :=
  ⟨rfl,rfl⟩

theorem aes_tower_default_inverse_bytes_aes256 :
    (aesTowerDefaultInverseKeyByteCertificate .aes256).qubo=towerForward0MsbQubo ∧
    (aesTowerDefaultInverseDataByteCertificate .aes256).qubo=towerInverse0MsbQubo :=
  ⟨rfl,rfl⟩

def aesTowerDefaultInverseCipherQubo (size : AesKeySize) :
    Quadratic (aesCipherExternalCount size+
      (aesCipherIntermediateCount size+constraintFamilyAuxiliaryCount
        (aesSourceInverseCipherConstraints (aesTowerDefaultInverseKeyByteCertificate size)
          (aesTowerDefaultInverseDataByteCertificate size) size))) :=
  aesSourceInverseCipherFlatQubo (aesTowerDefaultInverseKeyByteCertificate size)
    (aesTowerDefaultInverseDataByteCertificate size) size

theorem aes_tower_default_inverse_cipher_qubo_global_nonnegative (size : AesKeySize)
    (z : Assignment (aesCipherExternalCount size+
      (aesCipherIntermediateCount size+constraintFamilyAuxiliaryCount
        (aesSourceInverseCipherConstraints (aesTowerDefaultInverseKeyByteCertificate size)
          (aesTowerDefaultInverseDataByteCertificate size) size)))) :
    0≤(aesTowerDefaultInverseCipherQubo size).eval z :=
  aes_source_inverse_cipher_flat_qubo_global_nonnegative
    (aesTowerDefaultInverseKeyByteCertificate size) (aesTowerDefaultInverseDataByteCertificate size) size z

theorem aes_tower_default_inverse_cipher_qubo_encodes_encrypt (size : AesKeySize) :
    Encodes
      (fun (x : Assignment (aesCipherExternalCount size))
        (s : Assignment (aesCipherIntermediateCount size+constraintFamilyAuxiliaryCount
          (aesSourceInverseCipherConstraints (aesTowerDefaultInverseKeyByteCertificate size)
            (aesTowerDefaultInverseDataByteCertificate size) size))) =>
        (aesTowerDefaultInverseCipherQubo size).eval (joinAssignment x s))
      (AesCipherExternalEncryptGraph size) :=
  aes_source_inverse_cipher_flat_qubo_encodes_encrypt
    (aesTowerDefaultInverseKeyByteCertificate size) (aesTowerDefaultInverseDataByteCertificate size) size

theorem aes_tower_default_inverse_cipher_qubo_encodes_decrypt (size : AesKeySize) :
    Encodes
      (fun (x : Assignment (aesCipherExternalCount size))
        (s : Assignment (aesCipherIntermediateCount size+constraintFamilyAuxiliaryCount
          (aesSourceInverseCipherConstraints (aesTowerDefaultInverseKeyByteCertificate size)
            (aesTowerDefaultInverseDataByteCertificate size) size))) =>
        (aesTowerDefaultInverseCipherQubo size).eval (joinAssignment x s))
      (AesCipherExternalDecryptGraph size) :=
  aes_source_inverse_cipher_flat_qubo_encodes_decrypt
    (aesTowerDefaultInverseKeyByteCertificate size) (aesTowerDefaultInverseDataByteCertificate size) size

end CryptoQUBO
