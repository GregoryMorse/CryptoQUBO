module
public import CryptoQUBO.AesBasisMode0
@[expose] public section
namespace CryptoQUBO

def aesInputColumns1 : List Nat := [112, 53, 137, 23, 243, 72, 129, 255]
def aesOutputColumns1 : List Nat := [237, 161, 127, 81, 221, 58, 73, 211]
def aesInputInverseColumns1 : List Nat := [207, 38, 218, 124, 34, 43, 138, 205]
def aesOutputInverseColumns1 : List Nat := [62, 230, 57, 177, 163, 133, 47, 71]

def aesTowerSbox1 (a : AesByte) : AesByte :=
  aesByteXor (aesBasisApply aesOutputColumns1 (gf256ToByte (gf256Inv (gf256FromByte (aesBasisApply aesInputColumns1 a))))) 99

def aesTowerInverseSbox1 (a : AesByte) : AesByte :=
  aesBasisApply aesInputInverseColumns1 (gf256ToByte (gf256Inv (gf256FromByte (aesBasisApply aesOutputInverseColumns1 (aesByteXor a 99)))))

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis1_input_inverse (a : AesByte) :
    aesBasisApply aesInputInverseColumns1 (aesBasisApply aesInputColumns1 a) = a := by
  have h : ∀ a : AesByte, aesBasisApply aesInputInverseColumns1 (aesBasisApply aesInputColumns1 a) = a := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis1_input_inverse_other (a : AesByte) :
    aesBasisApply aesInputColumns1 (aesBasisApply aesInputInverseColumns1 a) = a := by
  have h : ∀ a : AesByte, aesBasisApply aesInputColumns1 (aesBasisApply aesInputInverseColumns1 a) = a := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis1_output_inverse (a : AesByte) :
    aesBasisApply aesOutputInverseColumns1 (aesBasisApply aesOutputColumns1 a) = a := by
  have h : ∀ a : AesByte, aesBasisApply aesOutputInverseColumns1 (aesBasisApply aesOutputColumns1 a) = a := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis1_output_inverse_other (a : AesByte) :
    aesBasisApply aesOutputColumns1 (aesBasisApply aesOutputInverseColumns1 a) = a := by
  have h : ∀ a : AesByte, aesBasisApply aesOutputColumns1 (aesBasisApply aesOutputInverseColumns1 a) = a := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis1_input_frobenius (a : AesByte) :
    aesBasisApply aesInputColumns1 a = aesBasisApply aesInputColumns0 (aesPolynomialPow a 2) := by
  have h : ∀ a : AesByte, aesBasisApply aesInputColumns1 a = aesBasisApply aesInputColumns0 (aesPolynomialPow a 2) := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_tower_sbox1_correct_certificate (a : AesByte) :
    aesTowerSbox1 a = aesCertifiedSbox a := by
  have h : ∀ a : AesByte, aesTowerSbox1 a = aesCertifiedSbox a := by decide
  exact h a

theorem aes_tower_sbox1_correct (a : AesByte) : aesTowerSbox1 a = aesReferenceSbox a :=
  (aes_tower_sbox1_correct_certificate a).trans (aes_certified_sbox_correct a)

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_tower_inverse_sbox1_correct_certificate (a : AesByte) :
    aesTowerInverseSbox1 a = aesCertifiedInverseSbox a := by
  have h : ∀ a : AesByte, aesTowerInverseSbox1 a = aesCertifiedInverseSbox a := by decide
  exact h a

theorem aes_tower_inverse_sbox1_correct (a : AesByte) : aesTowerInverseSbox1 a = aesReferenceInverseSbox a :=
  (aes_tower_inverse_sbox1_correct_certificate a).trans (aes_certified_inverse_sbox_correct a)

end CryptoQUBO
