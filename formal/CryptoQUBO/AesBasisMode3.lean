module
public import CryptoQUBO.AesBasisMode2
@[expose] public section
namespace CryptoQUBO

def aesInputColumns3 : List Nat := [242, 144, 81, 24, 116, 154, 23, 255]
def aesOutputColumns3 : List Nat := [210, 120, 111, 21, 228, 250, 95, 142]
def aesInputInverseColumns3 : List Nat := [135, 45, 126, 199, 215, 156, 147, 202]
def aesOutputInverseColumns3 : List Nat := [52, 253, 27, 57, 159, 218, 112, 243]

def aesTowerSbox3 (a : AesByte) : AesByte :=
  aesByteXor (aesBasisApply aesOutputColumns3 (gf256ToByte (gf256Inv (gf256FromByte (aesBasisApply aesInputColumns3 a))))) 99

def aesTowerInverseSbox3 (a : AesByte) : AesByte :=
  aesBasisApply aesInputInverseColumns3 (gf256ToByte (gf256Inv (gf256FromByte (aesBasisApply aesOutputInverseColumns3 (aesByteXor a 99)))))

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis3_input_inverse (a : AesByte) :
    aesBasisApply aesInputInverseColumns3 (aesBasisApply aesInputColumns3 a) = a := by
  have h : ∀ a : AesByte, aesBasisApply aesInputInverseColumns3 (aesBasisApply aesInputColumns3 a) = a := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis3_input_inverse_other (a : AesByte) :
    aesBasisApply aesInputColumns3 (aesBasisApply aesInputInverseColumns3 a) = a := by
  have h : ∀ a : AesByte, aesBasisApply aesInputColumns3 (aesBasisApply aesInputInverseColumns3 a) = a := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis3_output_inverse (a : AesByte) :
    aesBasisApply aesOutputInverseColumns3 (aesBasisApply aesOutputColumns3 a) = a := by
  have h : ∀ a : AesByte, aesBasisApply aesOutputInverseColumns3 (aesBasisApply aesOutputColumns3 a) = a := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis3_output_inverse_other (a : AesByte) :
    aesBasisApply aesOutputColumns3 (aesBasisApply aesOutputInverseColumns3 a) = a := by
  have h : ∀ a : AesByte, aesBasisApply aesOutputColumns3 (aesBasisApply aesOutputInverseColumns3 a) = a := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_basis3_input_frobenius (a : AesByte) :
    aesBasisApply aesInputColumns3 a = aesBasisApply aesInputColumns0 (aesPolynomialPow a 8) := by
  have h : ∀ a : AesByte, aesBasisApply aesInputColumns3 a = aesBasisApply aesInputColumns0 (aesPolynomialPow a 8) := by decide
  exact h a

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_tower_sbox3_correct_certificate (a : AesByte) :
    aesTowerSbox3 a = aesCertifiedSbox a := by
  have h : ∀ a : AesByte, aesTowerSbox3 a = aesCertifiedSbox a := by decide
  exact h a

theorem aes_tower_sbox3_correct (a : AesByte) : aesTowerSbox3 a = aesReferenceSbox a :=
  (aes_tower_sbox3_correct_certificate a).trans (aes_certified_sbox_correct a)

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_tower_inverse_sbox3_correct_certificate (a : AesByte) :
    aesTowerInverseSbox3 a = aesCertifiedInverseSbox a := by
  have h : ∀ a : AesByte, aesTowerInverseSbox3 a = aesCertifiedInverseSbox a := by decide
  exact h a

theorem aes_tower_inverse_sbox3_correct (a : AesByte) : aesTowerInverseSbox3 a = aesReferenceInverseSbox a :=
  (aes_tower_inverse_sbox3_correct_certificate a).trans (aes_certified_inverse_sbox_correct a)

end CryptoQUBO
