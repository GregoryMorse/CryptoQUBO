module
public import CryptoQUBO.AesBasisMode3
@[expose] public section
namespace CryptoQUBO

def aesInputColumns4 : List Nat := [137, 63, 47, 132, 144, 24, 154, 255]
def aesOutputColumns4 : List Nat := [220, 4, 3, 36, 88, 45, 158, 11]
def aesInputInverseColumns4 : List Nat := [104, 41, 222, 96, 100, 120, 110, 140]
def aesOutputInverseColumns4 : List Nat := [200, 151, 80, 190, 33, 64, 21, 53]

def aesTowerSbox4 (a : AesByte) : AesByte :=
  aesByteXor (aesBasisApply aesOutputColumns4 (gf256ToByte (gf256Inv (gf256FromByte (aesBasisApply aesInputColumns4 a))))) 99

def aesTowerInverseSbox4 (a : AesByte) : AesByte :=
  aesBasisApply aesInputInverseColumns4 (gf256ToByte (gf256Inv (gf256FromByte (aesBasisApply aesOutputInverseColumns4 (aesByteXor a 99)))))

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis4_input_inverse (a : AesByte) :
    aesBasisApply aesInputInverseColumns4 (aesBasisApply aesInputColumns4 a) = a := by
  have h : ∀ a : AesByte, aesBasisApply aesInputInverseColumns4 (aesBasisApply aesInputColumns4 a) = a := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis4_input_inverse_other (a : AesByte) :
    aesBasisApply aesInputColumns4 (aesBasisApply aesInputInverseColumns4 a) = a := by
  have h : ∀ a : AesByte, aesBasisApply aesInputColumns4 (aesBasisApply aesInputInverseColumns4 a) = a := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis4_output_inverse (a : AesByte) :
    aesBasisApply aesOutputInverseColumns4 (aesBasisApply aesOutputColumns4 a) = a := by
  have h : ∀ a : AesByte, aesBasisApply aesOutputInverseColumns4 (aesBasisApply aesOutputColumns4 a) = a := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis4_output_inverse_other (a : AesByte) :
    aesBasisApply aesOutputColumns4 (aesBasisApply aesOutputInverseColumns4 a) = a := by
  have h : ∀ a : AesByte, aesBasisApply aesOutputColumns4 (aesBasisApply aesOutputInverseColumns4 a) = a := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis4_input_frobenius (a : AesByte) :
    aesBasisApply aesInputColumns4 a = aesBasisApply aesInputColumns0 (aesPolynomialPow a 16) := by
  have h : ∀ a : AesByte, aesBasisApply aesInputColumns4 a = aesBasisApply aesInputColumns0 (aesPolynomialPow a 16) := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_tower_sbox4_correct_certificate (a : AesByte) :
    aesTowerSbox4 a = aesCertifiedSbox a := by
  have h : ∀ a : AesByte, aesTowerSbox4 a = aesCertifiedSbox a := by decide
  exact h a

theorem aes_tower_sbox4_correct (a : AesByte) : aesTowerSbox4 a = aesReferenceSbox a :=
  (aes_tower_sbox4_correct_certificate a).trans (aes_certified_sbox_correct a)

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_tower_inverse_sbox4_correct_certificate (a : AesByte) :
    aesTowerInverseSbox4 a = aesCertifiedInverseSbox a := by
  have h : ∀ a : AesByte, aesTowerInverseSbox4 a = aesCertifiedInverseSbox a := by decide
  exact h a

theorem aes_tower_inverse_sbox4_correct (a : AesByte) : aesTowerInverseSbox4 a = aesReferenceInverseSbox a :=
  (aes_tower_inverse_sbox4_correct_certificate a).trans (aes_certified_inverse_sbox_correct a)

end CryptoQUBO
