module
public import CryptoQUBO.AesBasis
@[expose] public section
namespace CryptoQUBO

/-- FIPS polynomial coordinates to the source's nested normal coordinates. -/
def aesToTower (a : AesByte) : GF256 :=
  gf256FromByte (aesBasisApply aesInputColumns0 a)

def aesFromTower (a : GF256) : AesByte :=
  aesBasisApply aesInputInverseColumns0 (gf256ToByte a)

theorem aes_field_basis_inverse (a : AesByte) : aesFromTower (aesToTower a) = a := by
  simp only [aesFromTower,aesToTower,gf256_coordinate_inverse_other,aes_basis0_input_inverse]

theorem aes_field_basis_inverse_other (a : GF256) : aesToTower (aesFromTower a) = a := by
  simp only [aesFromTower,aesToTower,aes_basis0_input_inverse_other,gf256_coordinate_inverse]

theorem aes_to_tower_injective : Function.Injective aesToTower := by
  intro a b h
  have h' := congrArg aesFromTower h
  simpa only [aes_field_basis_inverse] using h'

theorem aes_from_tower_injective : Function.Injective aesFromTower := by
  intro a b h
  have h' := congrArg aesToTower h
  simpa only [aes_field_basis_inverse_other] using h'

theorem aes_to_tower_zero : aesToTower 0 = gf256Zero := by decide
theorem aes_to_tower_one : aesToTower 1 = gf256One := by decide

/-- Direct normal product for efficient checking, linked to the symbolic tower product. -/
def aesNormalProduct (a b : GF256) : GF256 :=
  let e := gf16Mul gf256Mu (gf16Mul (gf16Add a.1 a.2) (gf16Add b.1 b.2))
  (gf16Add (gf16Mul a.1 b.1) e,gf16Add (gf16Mul a.2 b.2) e)

theorem aes_normal_product_correct (a b : GF256) :
    aesNormalProduct a b = gf256Mul a b :=
  (gf256_mul_normal_formula a b).symm

/-- A byte assembled from its two little-endian nibbles. -/
def aesByteBlock (high low : Fin 16) : AesByte :=
  aesByteFromNat (16*high.val+low.val)

def aesByteHigh (a : AesByte) : Fin 16 :=
  ⟨(a.val/16)%16,Nat.mod_lt _ (by decide)⟩

def aesByteLow (a : AesByte) : Fin 16 :=
  ⟨a.val%16,Nat.mod_lt _ (by decide)⟩

set_option maxRecDepth 12000 in
theorem aes_byte_block_inverse (a : AesByte) :
    aesByteBlock (aesByteHigh a) (aesByteLow a) = a := by
  have h : ∀ a : AesByte, aesByteBlock (aesByteHigh a) (aesByteLow a) = a := by decide
  exact h a

end CryptoQUBO
