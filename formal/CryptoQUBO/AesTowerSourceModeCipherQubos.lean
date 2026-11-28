module
public import CryptoQUBO.AesTowerCipherFlatSemantics
public import CryptoQUBO.AesTowerCipherQuboPhysical
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def aesTowerSourceModeByteCertificate (size : AesKeySize) : AesTowerForwardByteCertificate :=
  match size with
  | .aes128 => towerForward4ByteCertificate
  | .aes192 => towerForward4ByteCertificate
  | .aes256 => towerForward0ByteCertificate

def aesTowerSourceModeCipherQubo (size : AesKeySize) :
    Quadratic (aesCipherExternalCount size+
      (aesCipherIntermediateCount size+
        constraintFamilyAuxiliaryCount
          (aesTowerCipherConstraints (aesTowerSourceModeByteCertificate size) size))) :=
  aesTowerCipherFlatQubo (aesTowerSourceModeByteCertificate size) size

theorem aes_tower_source_mode_cipher_qubo_encodes_encrypt (size : AesKeySize) :
    Encodes
      (fun (x : Assignment (aesCipherExternalCount size))
        (s : Assignment (aesCipherIntermediateCount size+
          constraintFamilyAuxiliaryCount
            (aesTowerCipherConstraints (aesTowerSourceModeByteCertificate size) size))) =>
        (aesTowerSourceModeCipherQubo size).eval (joinAssignment x s))
      (AesCipherExternalEncryptGraph size) :=
  aes_tower_cipher_flat_qubo_encodes_encrypt (aesTowerSourceModeByteCertificate size) size

theorem aes_tower_source_mode_cipher_qubo_encodes_decrypt (size : AesKeySize) :
    Encodes
      (fun (x : Assignment (aesCipherExternalCount size))
        (s : Assignment (aesCipherIntermediateCount size+
          constraintFamilyAuxiliaryCount
            (aesTowerCipherConstraints (aesTowerSourceModeByteCertificate size) size))) =>
        (aesTowerSourceModeCipherQubo size).eval (joinAssignment x s))
      (AesCipherExternalDecryptGraph size) :=
  aes_tower_cipher_flat_qubo_encodes_decrypt (aesTowerSourceModeByteCertificate size) size

theorem aes_tower_source_mode_cipher_qubo_global_nonnegative (size : AesKeySize)
    (z : Assignment (aesCipherExternalCount size+
      (aesCipherIntermediateCount size+
        constraintFamilyAuxiliaryCount
          (aesTowerCipherConstraints (aesTowerSourceModeByteCertificate size) size)))) :
    0≤(aesTowerSourceModeCipherQubo size).eval z :=
  aes_tower_cipher_flat_qubo_global_nonnegative (aesTowerSourceModeByteCertificate size) size z

theorem aes_tower_source_mode_cipher_qubo_physical_counts (size : AesKeySize) :
    aesCipherExternalCount size+
      (aesCipherIntermediateCount size+
        constraintFamilyAuxiliaryCount
          (aesTowerCipherConstraints (aesTowerSourceModeByteCertificate size) size)) =
      match size with | .aes128 => 29488 | .aes192 => 33664 | .aes256 => 40696 :=
  aes_tower_cipher_flat_qubo_physical_counts (aesTowerSourceModeByteCertificate size) size

theorem aes_tower_source_mode_cipher_qubo_flat_auxiliary_counts (size : AesKeySize) :
    aesCipherIntermediateCount size+
      constraintFamilyAuxiliaryCount
        (aesTowerCipherConstraints (aesTowerSourceModeByteCertificate size) size) =
      match size with | .aes128 => 29104 | .aes192 => 33216 | .aes256 => 40184 := by
  have hc := aes_tower_source_mode_cipher_qubo_physical_counts size
  cases size <;> exact Nat.add_left_cancel hc

end CryptoQUBO
