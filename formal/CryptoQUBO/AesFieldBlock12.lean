module
public import CryptoQUBO.AesFieldBlock11
@[expose] public section
namespace CryptoQUBO

set_option maxHeartbeats 60000000 in
set_option maxRecDepth 12000 in
theorem aes_field_block12_add (low : Fin 16) (b : AesByte) :
    aesToTower (aesByteXor (aesByteBlock 12 low) b) =
      gf256Add (aesToTower (aesByteBlock 12 low)) (aesToTower b) := by
  have h : ∀ low : Fin 16, ∀ b : AesByte,
    aesToTower (aesByteXor (aesByteBlock 12 low) b) =
      gf256Add (aesToTower (aesByteBlock 12 low)) (aesToTower b) := by decide +kernel
  exact h low b

set_option maxHeartbeats 60000000 in
set_option maxRecDepth 12000 in
theorem aes_field_block12_mul (low : Fin 16) (b : AesByte) :
    aesToTower (aesPolynomialMul (aesByteBlock 12 low) b) =
      aesNormalProduct (aesToTower (aesByteBlock 12 low)) (aesToTower b) := by
  have h : ∀ low : Fin 16, ∀ b : AesByte,
    aesToTower (aesPolynomialMul (aesByteBlock 12 low) b) =
      aesNormalProduct (aesToTower (aesByteBlock 12 low)) (aesToTower b) := by decide +kernel
  exact h low b

end CryptoQUBO
