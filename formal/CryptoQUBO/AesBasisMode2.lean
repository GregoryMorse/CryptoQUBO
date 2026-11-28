module
public import CryptoQUBO.AesBasisMode1
@[expose] public section
namespace CryptoQUBO

def aesInputColumns2 : List Nat := [21, 116, 7, 154, 53, 23, 72, 255]
def aesOutputColumns2 : List Nat := [42, 137, 119, 159, 183, 166, 243, 182]
def aesInputInverseColumns2 : List Nat := [143, 61, 136, 36, 63, 209, 132, 117]
def aesOutputInverseColumns2 : List Nat := [239, 199, 190, 5, 166, 205, 152, 9]

def aesTowerSbox2 (a : AesByte) : AesByte :=
  aesByteXor (aesBasisApply aesOutputColumns2 (gf256ToByte (gf256Inv (gf256FromByte (aesBasisApply aesInputColumns2 a))))) 99

def aesTowerInverseSbox2 (a : AesByte) : AesByte :=
  aesBasisApply aesInputInverseColumns2 (gf256ToByte (gf256Inv (gf256FromByte (aesBasisApply aesOutputInverseColumns2 (aesByteXor a 99)))))

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis2_input_inverse (a : AesByte) :
    aesBasisApply aesInputInverseColumns2 (aesBasisApply aesInputColumns2 a) = a := by
  have h : ∀ a : AesByte, aesBasisApply aesInputInverseColumns2 (aesBasisApply aesInputColumns2 a) = a := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis2_input_inverse_other (a : AesByte) :
    aesBasisApply aesInputColumns2 (aesBasisApply aesInputInverseColumns2 a) = a := by
  have h : ∀ a : AesByte, aesBasisApply aesInputColumns2 (aesBasisApply aesInputInverseColumns2 a) = a := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis2_output_inverse (a : AesByte) :
    aesBasisApply aesOutputInverseColumns2 (aesBasisApply aesOutputColumns2 a) = a := by
  have h : ∀ a : AesByte, aesBasisApply aesOutputInverseColumns2 (aesBasisApply aesOutputColumns2 a) = a := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis2_output_inverse_other (a : AesByte) :
    aesBasisApply aesOutputColumns2 (aesBasisApply aesOutputInverseColumns2 a) = a := by
  have h : ∀ a : AesByte, aesBasisApply aesOutputColumns2 (aesBasisApply aesOutputInverseColumns2 a) = a := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis2_input_frobenius (a : AesByte) :
    aesBasisApply aesInputColumns2 a = aesBasisApply aesInputColumns0 (aesPolynomialPow a 4) := by
  have h : ∀ a : AesByte, aesBasisApply aesInputColumns2 a = aesBasisApply aesInputColumns0 (aesPolynomialPow a 4) := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_tower_sbox2_correct_certificate (a : AesByte) :
    aesTowerSbox2 a = aesCertifiedSbox a := by
  have h : ∀ a : AesByte, aesTowerSbox2 a = aesCertifiedSbox a := by decide
  exact h a

theorem aes_tower_sbox2_correct (a : AesByte) : aesTowerSbox2 a = aesReferenceSbox a :=
  (aes_tower_sbox2_correct_certificate a).trans (aes_certified_sbox_correct a)

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_tower_inverse_sbox2_correct_certificate (a : AesByte) :
    aesTowerInverseSbox2 a = aesCertifiedInverseSbox a := by
  have h : ∀ a : AesByte, aesTowerInverseSbox2 a = aesCertifiedInverseSbox a := by decide
  exact h a

theorem aes_tower_inverse_sbox2_correct (a : AesByte) : aesTowerInverseSbox2 a = aesReferenceInverseSbox a :=
  (aes_tower_inverse_sbox2_correct_certificate a).trans (aes_certified_inverse_sbox_correct a)

end CryptoQUBO
