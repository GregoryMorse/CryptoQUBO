module
public import CryptoQUBO.AesBasisMode4
@[expose] public section
namespace CryptoQUBO

def aesInputColumns5 : List Nat := [7, 83, 152, 113, 63, 132, 24, 255]
def aesOutputColumns5 : List Nat := [221, 58, 73, 211, 237, 161, 127, 81]
def aesInputInverseColumns5 : List Nat := [34, 43, 138, 205, 207, 38, 218, 124]
def aesOutputInverseColumns5 : List Nat := [227, 110, 147, 27, 58, 88, 242, 116]

def aesTowerSbox5 (a : AesByte) : AesByte :=
  aesByteXor (aesBasisApply aesOutputColumns5 (gf256ToByte (gf256Inv (gf256FromByte (aesBasisApply aesInputColumns5 a))))) 99

def aesTowerInverseSbox5 (a : AesByte) : AesByte :=
  aesBasisApply aesInputInverseColumns5 (gf256ToByte (gf256Inv (gf256FromByte (aesBasisApply aesOutputInverseColumns5 (aesByteXor a 99)))))

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis5_input_inverse (a : AesByte) :
    aesBasisApply aesInputInverseColumns5 (aesBasisApply aesInputColumns5 a) = a := by
  have h : ∀ a : AesByte, aesBasisApply aesInputInverseColumns5 (aesBasisApply aesInputColumns5 a) = a := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis5_input_inverse_other (a : AesByte) :
    aesBasisApply aesInputColumns5 (aesBasisApply aesInputInverseColumns5 a) = a := by
  have h : ∀ a : AesByte, aesBasisApply aesInputColumns5 (aesBasisApply aesInputInverseColumns5 a) = a := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis5_output_inverse (a : AesByte) :
    aesBasisApply aesOutputInverseColumns5 (aesBasisApply aesOutputColumns5 a) = a := by
  have h : ∀ a : AesByte, aesBasisApply aesOutputInverseColumns5 (aesBasisApply aesOutputColumns5 a) = a := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis5_output_inverse_other (a : AesByte) :
    aesBasisApply aesOutputColumns5 (aesBasisApply aesOutputInverseColumns5 a) = a := by
  have h : ∀ a : AesByte, aesBasisApply aesOutputColumns5 (aesBasisApply aesOutputInverseColumns5 a) = a := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis5_input_frobenius (a : AesByte) :
    aesBasisApply aesInputColumns5 a = aesBasisApply aesInputColumns0 (aesPolynomialPow a 32) := by
  have h : ∀ a : AesByte, aesBasisApply aesInputColumns5 a = aesBasisApply aesInputColumns0 (aesPolynomialPow a 32) := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_tower_sbox5_correct_certificate (a : AesByte) :
    aesTowerSbox5 a = aesCertifiedSbox a := by
  have h : ∀ a : AesByte, aesTowerSbox5 a = aesCertifiedSbox a := by decide
  exact h a

theorem aes_tower_sbox5_correct (a : AesByte) : aesTowerSbox5 a = aesReferenceSbox a :=
  (aes_tower_sbox5_correct_certificate a).trans (aes_certified_sbox_correct a)

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_tower_inverse_sbox5_correct_certificate (a : AesByte) :
    aesTowerInverseSbox5 a = aesCertifiedInverseSbox a := by
  have h : ∀ a : AesByte, aesTowerInverseSbox5 a = aesCertifiedInverseSbox a := by decide
  exact h a

theorem aes_tower_inverse_sbox5_correct (a : AesByte) : aesTowerInverseSbox5 a = aesReferenceInverseSbox a :=
  (aes_tower_inverse_sbox5_correct_certificate a).trans (aes_certified_inverse_sbox_correct a)

end CryptoQUBO
