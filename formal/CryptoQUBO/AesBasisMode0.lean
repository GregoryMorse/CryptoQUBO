module
public import CryptoQUBO.AesBasisCommon
@[expose] public section
namespace CryptoQUBO

def aesInputColumns0 : List Nat := [152, 243, 242, 72, 9, 129, 169, 255]
def aesOutputColumns0 : List Nat := [88, 45, 158, 11, 220, 4, 3, 36]
def aesInputInverseColumns0 : List Nat := [100, 120, 110, 140, 104, 41, 222, 96]
def aesOutputInverseColumns0 : List Nat := [140, 121, 5, 235, 18, 4, 81, 83]

def aesTowerSbox0 (a : AesByte) : AesByte :=
  aesByteXor (aesBasisApply aesOutputColumns0 (gf256ToByte (gf256Inv (gf256FromByte (aesBasisApply aesInputColumns0 a))))) 99

def aesTowerInverseSbox0 (a : AesByte) : AesByte :=
  aesBasisApply aesInputInverseColumns0 (gf256ToByte (gf256Inv (gf256FromByte (aesBasisApply aesOutputInverseColumns0 (aesByteXor a 99)))))

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis0_input_inverse (a : AesByte) :
    aesBasisApply aesInputInverseColumns0 (aesBasisApply aesInputColumns0 a) = a := by
  have h : ∀ a : AesByte, aesBasisApply aesInputInverseColumns0 (aesBasisApply aesInputColumns0 a) = a := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis0_input_inverse_other (a : AesByte) :
    aesBasisApply aesInputColumns0 (aesBasisApply aesInputInverseColumns0 a) = a := by
  have h : ∀ a : AesByte, aesBasisApply aesInputColumns0 (aesBasisApply aesInputInverseColumns0 a) = a := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis0_output_inverse (a : AesByte) :
    aesBasisApply aesOutputInverseColumns0 (aesBasisApply aesOutputColumns0 a) = a := by
  have h : ∀ a : AesByte, aesBasisApply aesOutputInverseColumns0 (aesBasisApply aesOutputColumns0 a) = a := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis0_output_inverse_other (a : AesByte) :
    aesBasisApply aesOutputColumns0 (aesBasisApply aesOutputInverseColumns0 a) = a := by
  have h : ∀ a : AesByte, aesBasisApply aesOutputColumns0 (aesBasisApply aesOutputInverseColumns0 a) = a := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis0_input_frobenius (a : AesByte) :
    aesBasisApply aesInputColumns0 a = aesBasisApply aesInputColumns0 (aesPolynomialPow a 1) := by
  have h : ∀ a : AesByte, aesBasisApply aesInputColumns0 a = aesBasisApply aesInputColumns0 (aesPolynomialPow a 1) := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_tower_sbox0_correct_certificate (a : AesByte) :
    aesTowerSbox0 a = aesCertifiedSbox a := by
  have h : ∀ a : AesByte, aesTowerSbox0 a = aesCertifiedSbox a := by decide
  exact h a

theorem aes_tower_sbox0_correct (a : AesByte) : aesTowerSbox0 a = aesReferenceSbox a :=
  (aes_tower_sbox0_correct_certificate a).trans (aes_certified_sbox_correct a)

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_tower_inverse_sbox0_correct_certificate (a : AesByte) :
    aesTowerInverseSbox0 a = aesCertifiedInverseSbox a := by
  have h : ∀ a : AesByte, aesTowerInverseSbox0 a = aesCertifiedInverseSbox a := by decide
  exact h a

theorem aes_tower_inverse_sbox0_correct (a : AesByte) : aesTowerInverseSbox0 a = aesReferenceInverseSbox a :=
  (aes_tower_inverse_sbox0_correct_certificate a).trans (aes_certified_inverse_sbox_correct a)

end CryptoQUBO
