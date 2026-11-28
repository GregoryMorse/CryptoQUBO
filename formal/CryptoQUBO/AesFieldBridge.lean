module
public import CryptoQUBO.AesFieldBlock07
public import CryptoQUBO.AesFieldBlock15
@[expose] public section
namespace CryptoQUBO

theorem aes_field_block_add (high low : Fin 16) (b : AesByte) :
    aesToTower (aesByteXor (aesByteBlock high low) b) =
      gf256Add (aesToTower (aesByteBlock high low)) (aesToTower b) := by
  rcases high with ⟨n,hn⟩
  have h : n = 0 ∨ n = 1 ∨ n = 2 ∨ n = 3 ∨ n = 4 ∨ n = 5 ∨ n = 6 ∨ n = 7 ∨ n = 8 ∨ n = 9 ∨ n = 10 ∨ n = 11 ∨ n = 12 ∨ n = 13 ∨ n = 14 ∨ n = 15 := by omega
  rcases h with h0|h1|h2|h3|h4|h5|h6|h7|h8|h9|h10|h11|h12|h13|h14|h15
  · subst n
    exact aes_field_block00_add low b
  · subst n
    exact aes_field_block01_add low b
  · subst n
    exact aes_field_block02_add low b
  · subst n
    exact aes_field_block03_add low b
  · subst n
    exact aes_field_block04_add low b
  · subst n
    exact aes_field_block05_add low b
  · subst n
    exact aes_field_block06_add low b
  · subst n
    exact aes_field_block07_add low b
  · subst n
    exact aes_field_block08_add low b
  · subst n
    exact aes_field_block09_add low b
  · subst n
    exact aes_field_block10_add low b
  · subst n
    exact aes_field_block11_add low b
  · subst n
    exact aes_field_block12_add low b
  · subst n
    exact aes_field_block13_add low b
  · subst n
    exact aes_field_block14_add low b
  · subst n
    exact aes_field_block15_add low b

theorem aes_to_tower_add (a b : AesByte) :
    aesToTower (aesByteXor a b) = gf256Add (aesToTower a) (aesToTower b) := by
  have h := aes_field_block_add (aesByteHigh a) (aesByteLow a) b
  simpa only [aes_byte_block_inverse] using h

theorem aes_field_block_mul (high low : Fin 16) (b : AesByte) :
    aesToTower (aesPolynomialMul (aesByteBlock high low) b) =
      aesNormalProduct (aesToTower (aesByteBlock high low)) (aesToTower b) := by
  rcases high with ⟨n,hn⟩
  have h : n = 0 ∨ n = 1 ∨ n = 2 ∨ n = 3 ∨ n = 4 ∨ n = 5 ∨ n = 6 ∨ n = 7 ∨ n = 8 ∨ n = 9 ∨ n = 10 ∨ n = 11 ∨ n = 12 ∨ n = 13 ∨ n = 14 ∨ n = 15 := by omega
  rcases h with h0|h1|h2|h3|h4|h5|h6|h7|h8|h9|h10|h11|h12|h13|h14|h15
  · subst n
    exact aes_field_block00_mul low b
  · subst n
    exact aes_field_block01_mul low b
  · subst n
    exact aes_field_block02_mul low b
  · subst n
    exact aes_field_block03_mul low b
  · subst n
    exact aes_field_block04_mul low b
  · subst n
    exact aes_field_block05_mul low b
  · subst n
    exact aes_field_block06_mul low b
  · subst n
    exact aes_field_block07_mul low b
  · subst n
    exact aes_field_block08_mul low b
  · subst n
    exact aes_field_block09_mul low b
  · subst n
    exact aes_field_block10_mul low b
  · subst n
    exact aes_field_block11_mul low b
  · subst n
    exact aes_field_block12_mul low b
  · subst n
    exact aes_field_block13_mul low b
  · subst n
    exact aes_field_block14_mul low b
  · subst n
    exact aes_field_block15_mul low b

theorem aes_polynomial_multiplication_certificate (a b : AesByte) :
    aesToTower (aesPolynomialMul a b) = aesNormalProduct (aesToTower a) (aesToTower b) := by
  have h := aes_field_block_mul (aesByteHigh a) (aesByteLow a) b
  simpa only [aes_byte_block_inverse] using h

theorem aes_to_tower_mul (a b : AesByte) :
    aesToTower (aesPolynomialMul a b) = gf256Mul (aesToTower a) (aesToTower b) :=
  (aes_polynomial_multiplication_certificate a b).trans (aes_normal_product_correct _ _)

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
theorem aes_tower_inverse_certificate (a : AesByte) :
    aesToTower (aesCertifiedInverse a) = gf256Inv (aesToTower a) := by
  have h : ∀ a : AesByte, aesToTower (aesCertifiedInverse a) = gf256Inv (aesToTower a) := by decide
  exact h a

theorem aes_to_tower_inverse (a : AesByte) :
    aesToTower (aesPolynomialInv a) = gf256Inv (aesToTower a) := by
  rw [← aes_inverse_table_certificate]
  exact aes_tower_inverse_certificate a

theorem aes_byte_add_zero (a : AesByte) : aesByteXor a 0 = a := by
  apply aes_to_tower_injective
  simpa only [aes_to_tower_add,aes_to_tower_zero] using gf256_add_zero (aesToTower a)

theorem aes_byte_add_self (a : AesByte) : aesByteXor a a = 0 := by
  apply aes_to_tower_injective
  simpa only [aes_to_tower_add,aes_to_tower_zero] using gf256_add_self (aesToTower a)

theorem aes_byte_add_comm (a b : AesByte) : aesByteXor a b = aesByteXor b a := by
  apply aes_to_tower_injective
  simpa only [aes_to_tower_add] using gf256_add_comm (aesToTower a) (aesToTower b)

theorem aes_byte_add_assoc (a b c : AesByte) :
    aesByteXor (aesByteXor a b) c = aesByteXor a (aesByteXor b c) := by
  apply aes_to_tower_injective
  simpa only [aes_to_tower_add] using gf256_add_assoc (aesToTower a) (aesToTower b) (aesToTower c)

theorem aes_polynomial_mul_zero (a : AesByte) : aesPolynomialMul a 0 = 0 := by
  apply aes_to_tower_injective
  simpa only [aes_to_tower_mul,aes_to_tower_zero] using gf256_mul_zero (aesToTower a)

theorem aes_polynomial_mul_one (a : AesByte) : aesPolynomialMul a 1 = a := by
  apply aes_to_tower_injective
  simpa only [aes_to_tower_mul,aes_to_tower_one] using gf256_mul_one (aesToTower a)

theorem aes_polynomial_mul_comm (a b : AesByte) :
    aesPolynomialMul a b = aesPolynomialMul b a := by
  apply aes_to_tower_injective
  simpa only [aes_to_tower_mul] using gf256_mul_comm (aesToTower a) (aesToTower b)

theorem aes_polynomial_mul_assoc (a b c : AesByte) :
    aesPolynomialMul (aesPolynomialMul a b) c = aesPolynomialMul a (aesPolynomialMul b c) := by
  apply aes_to_tower_injective
  simpa only [aes_to_tower_mul] using gf256_mul_assoc (aesToTower a) (aesToTower b) (aesToTower c)

theorem aes_polynomial_distributive (a b c : AesByte) :
    aesPolynomialMul a (aesByteXor b c) =
      aesByteXor (aesPolynomialMul a b) (aesPolynomialMul a c) := by
  apply aes_to_tower_injective
  simpa only [aes_to_tower_mul,aes_to_tower_add] using
    gf256_distributive (aesToTower a) (aesToTower b) (aesToTower c)

/-- The independent FIPS byte arithmetic itself forms a field. -/
def aesPolynomialField : CharacteristicTwoField AesByte where
  zero := 0
  one := 1
  add := aesByteXor
  mul := aesPolynomialMul
  inv := aesPolynomialInv
  zero_ne_one := by decide
  add_zero := aes_byte_add_zero
  add_self := aes_byte_add_self
  add_comm := aes_byte_add_comm
  add_assoc := aes_byte_add_assoc
  mul_zero := aes_polynomial_mul_zero
  mul_one := aes_polynomial_mul_one
  mul_comm := aes_polynomial_mul_comm
  mul_assoc := aes_polynomial_mul_assoc
  distributive := aes_polynomial_distributive
  inv_zero := aes_polynomial_inverse_zero
  inverse := aes_polynomial_inverse_law

theorem aes_polynomial_field_certificate :
    ∃ F : CharacteristicTwoField AesByte,
      F.zero = 0 ∧ F.one = 1 ∧ F.add = aesByteXor ∧
      F.mul = aesPolynomialMul ∧ F.inv = aesPolynomialInv :=
  ⟨aesPolynomialField,rfl,rfl,rfl,rfl,rfl⟩

end CryptoQUBO
