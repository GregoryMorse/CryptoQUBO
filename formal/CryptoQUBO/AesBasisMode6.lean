module
public import CryptoQUBO.AesBasisMode5
@[expose] public section
namespace CryptoQUBO

def aesInputColumns6 : List Nat := [81, 71, 112, 169, 83, 113, 132, 255]
def aesOutputColumns6 : List Nat := [183, 166, 243, 182, 42, 137, 119, 159]
def aesInputInverseColumns6 : List Nat := [63, 209, 132, 117, 143, 61, 136, 36]
def aesOutputInverseColumns6 : List Nat := [254, 124, 235, 80, 106, 220, 137, 144]

def aesTowerSbox6 (a : AesByte) : AesByte :=
  aesByteXor (aesBasisApply aesOutputColumns6 (gf256ToByte (gf256Inv (gf256FromByte (aesBasisApply aesInputColumns6 a))))) 99

def aesTowerInverseSbox6 (a : AesByte) : AesByte :=
  aesBasisApply aesInputInverseColumns6 (gf256ToByte (gf256Inv (gf256FromByte (aesBasisApply aesOutputInverseColumns6 (aesByteXor a 99)))))

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis6_input_inverse (a : AesByte) :
    aesBasisApply aesInputInverseColumns6 (aesBasisApply aesInputColumns6 a) = a := by
  have h : ∀ a : AesByte, aesBasisApply aesInputInverseColumns6 (aesBasisApply aesInputColumns6 a) = a := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis6_input_inverse_other (a : AesByte) :
    aesBasisApply aesInputColumns6 (aesBasisApply aesInputInverseColumns6 a) = a := by
  have h : ∀ a : AesByte, aesBasisApply aesInputColumns6 (aesBasisApply aesInputInverseColumns6 a) = a := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis6_output_inverse (a : AesByte) :
    aesBasisApply aesOutputInverseColumns6 (aesBasisApply aesOutputColumns6 a) = a := by
  have h : ∀ a : AesByte, aesBasisApply aesOutputInverseColumns6 (aesBasisApply aesOutputColumns6 a) = a := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis6_output_inverse_other (a : AesByte) :
    aesBasisApply aesOutputColumns6 (aesBasisApply aesOutputInverseColumns6 a) = a := by
  have h : ∀ a : AesByte, aesBasisApply aesOutputColumns6 (aesBasisApply aesOutputInverseColumns6 a) = a := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis6_input_frobenius (a : AesByte) :
    aesBasisApply aesInputColumns6 a = aesBasisApply aesInputColumns0 (aesPolynomialPow a 64) := by
  have h : ∀ a : AesByte, aesBasisApply aesInputColumns6 a = aesBasisApply aesInputColumns0 (aesPolynomialPow a 64) := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_tower_sbox6_correct_certificate (a : AesByte) :
    aesTowerSbox6 a = aesCertifiedSbox a := by
  have h : ∀ a : AesByte, aesTowerSbox6 a = aesCertifiedSbox a := by decide
  exact h a

theorem aes_tower_sbox6_correct (a : AesByte) : aesTowerSbox6 a = aesReferenceSbox a :=
  (aes_tower_sbox6_correct_certificate a).trans (aes_certified_sbox_correct a)

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_tower_inverse_sbox6_correct_certificate (a : AesByte) :
    aesTowerInverseSbox6 a = aesCertifiedInverseSbox a := by
  have h : ∀ a : AesByte, aesTowerInverseSbox6 a = aesCertifiedInverseSbox a := by decide
  exact h a

theorem aes_tower_inverse_sbox6_correct (a : AesByte) : aesTowerInverseSbox6 a = aesReferenceInverseSbox a :=
  (aes_tower_inverse_sbox6_correct_certificate a).trans (aes_certified_inverse_sbox_correct a)

end CryptoQUBO
