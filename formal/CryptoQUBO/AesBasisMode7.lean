module
public import CryptoQUBO.AesBasisMode6
@[expose] public section
namespace CryptoQUBO

def aesInputColumns7 : List Nat := [47, 9, 21, 129, 71, 169, 113, 255]
def aesOutputColumns7 : List Nat := [228, 250, 95, 142, 210, 120, 111, 21]
def aesInputInverseColumns7 : List Nat := [215, 156, 147, 202, 135, 45, 126, 199]
def aesOutputInverseColumns7 : List Nat := [67, 223, 177, 147, 249, 173, 7, 63]

def aesTowerSbox7 (a : AesByte) : AesByte :=
  aesByteXor (aesBasisApply aesOutputColumns7 (gf256ToByte (gf256Inv (gf256FromByte (aesBasisApply aesInputColumns7 a))))) 99

def aesTowerInverseSbox7 (a : AesByte) : AesByte :=
  aesBasisApply aesInputInverseColumns7 (gf256ToByte (gf256Inv (gf256FromByte (aesBasisApply aesOutputInverseColumns7 (aesByteXor a 99)))))

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis7_input_inverse (a : AesByte) :
    aesBasisApply aesInputInverseColumns7 (aesBasisApply aesInputColumns7 a) = a := by
  have h : ∀ a : AesByte, aesBasisApply aesInputInverseColumns7 (aesBasisApply aesInputColumns7 a) = a := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis7_input_inverse_other (a : AesByte) :
    aesBasisApply aesInputColumns7 (aesBasisApply aesInputInverseColumns7 a) = a := by
  have h : ∀ a : AesByte, aesBasisApply aesInputColumns7 (aesBasisApply aesInputInverseColumns7 a) = a := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis7_output_inverse (a : AesByte) :
    aesBasisApply aesOutputInverseColumns7 (aesBasisApply aesOutputColumns7 a) = a := by
  have h : ∀ a : AesByte, aesBasisApply aesOutputInverseColumns7 (aesBasisApply aesOutputColumns7 a) = a := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis7_output_inverse_other (a : AesByte) :
    aesBasisApply aesOutputColumns7 (aesBasisApply aesOutputInverseColumns7 a) = a := by
  have h : ∀ a : AesByte, aesBasisApply aesOutputColumns7 (aesBasisApply aesOutputInverseColumns7 a) = a := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis7_input_frobenius (a : AesByte) :
    aesBasisApply aesInputColumns7 a = aesBasisApply aesInputColumns0 (aesPolynomialPow a 128) := by
  have h : ∀ a : AesByte, aesBasisApply aesInputColumns7 a = aesBasisApply aesInputColumns0 (aesPolynomialPow a 128) := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_tower_sbox7_correct_certificate (a : AesByte) :
    aesTowerSbox7 a = aesCertifiedSbox a := by
  have h : ∀ a : AesByte, aesTowerSbox7 a = aesCertifiedSbox a := by decide
  exact h a

theorem aes_tower_sbox7_correct (a : AesByte) : aesTowerSbox7 a = aesReferenceSbox a :=
  (aes_tower_sbox7_correct_certificate a).trans (aes_certified_sbox_correct a)

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_tower_inverse_sbox7_correct_certificate (a : AesByte) :
    aesTowerInverseSbox7 a = aesCertifiedInverseSbox a := by
  have h : ∀ a : AesByte, aesTowerInverseSbox7 a = aesCertifiedInverseSbox a := by decide
  exact h a

theorem aes_tower_inverse_sbox7_correct (a : AesByte) : aesTowerInverseSbox7 a = aesReferenceInverseSbox a :=
  (aes_tower_inverse_sbox7_correct_certificate a).trans (aes_certified_inverse_sbox_correct a)

end CryptoQUBO
