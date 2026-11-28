module
public import CryptoQUBO.TowerSource
@[expose] public section
namespace CryptoQUBO

/-- Little-endian packing of normal-basis coordinates, not the AES polynomial basis. -/
def gf4CoordinateNat (a : GF4) : Nat :=
  (if a.1 then 1 else 0) + (if a.2 then 2 else 0)
theorem gf4_coordinate_bound (a : GF4) : gf4CoordinateNat a < 4 := by
  have h : ∀ a0 a1 : Bool, gf4CoordinateNat (a0,a1) < 4 := by decide
  rcases a with ⟨a0,a1⟩
  exact h a0 a1

def gf4ToByte (a : GF4) : Fin 4 := ⟨gf4CoordinateNat a,gf4_coordinate_bound a⟩
def gf4FromByte (n : Fin 4) : GF4 :=
  (n.val.testBit 0,n.val.testBit 1)

set_option maxRecDepth 4000 in
theorem gf4_coordinate_inverse (a : GF4) : gf4FromByte (gf4ToByte a) = a := by
  have h : ∀ a0 a1 : Bool, gf4FromByte (gf4ToByte (a0,a1)) = (a0,a1) := by decide
  rcases a with ⟨a0,a1⟩
  exact h a0 a1

set_option maxRecDepth 4000 in
theorem gf4_coordinate_inverse_other (n : Fin 4) : gf4ToByte (gf4FromByte n) = n := by
  have h : ∀ n : Fin 4, gf4ToByte (gf4FromByte n) = n := by decide
  exact h n

theorem gf4_coordinate_bijective : Function.Injective gf4ToByte ∧ (∀ n : Fin 4, ∃ a : GF4, gf4ToByte a = n) := by
  constructor
  · intro a b h
    have h' := congrArg gf4FromByte h
    simpa only [gf4_coordinate_inverse] using h'
  · intro n
    exact ⟨gf4FromByte n,gf4_coordinate_inverse_other n⟩

theorem gf4_coordinate_zero : gf4ToByte gf4Zero = 0 := by decide
theorem gf4_coordinate_one : gf4ToByte gf4One = 3 := by decide

theorem gf4_field_certificate :
    ∃ F : CharacteristicTwoField GF4,
      F.zero = gf4Zero ∧ F.one = gf4One ∧
      F.add = gf4Add ∧ F.mul = gf4Mul ∧ F.inv = gf4Inv := by
  exact ⟨gf4Field,rfl,rfl,rfl,rfl,rfl⟩

/-- Little-endian packing of normal-basis coordinates, not the AES polynomial basis. -/
def gf16CoordinateNat (a : GF16) : Nat :=
  (if a.1.1 then 1 else 0) + (if a.1.2 then 2 else 0) + (if a.2.1 then 4 else 0) + (if a.2.2 then 8 else 0)
theorem gf16_coordinate_bound (a : GF16) : gf16CoordinateNat a < 16 := by
  have h : ∀ a0 a1 a2 a3 : Bool, gf16CoordinateNat ((a0,a1),(a2,a3)) < 16 := by decide
  rcases a with ⟨⟨a0,a1⟩,⟨a2,a3⟩⟩
  exact h a0 a1 a2 a3

def gf16ToByte (a : GF16) : Fin 16 := ⟨gf16CoordinateNat a,gf16_coordinate_bound a⟩
def gf16FromByte (n : Fin 16) : GF16 :=
  ((n.val.testBit 0,n.val.testBit 1),(n.val.testBit 2,n.val.testBit 3))

set_option maxRecDepth 4000 in
theorem gf16_coordinate_inverse (a : GF16) : gf16FromByte (gf16ToByte a) = a := by
  have h : ∀ a0 a1 a2 a3 : Bool, gf16FromByte (gf16ToByte ((a0,a1),(a2,a3))) = ((a0,a1),(a2,a3)) := by decide
  rcases a with ⟨⟨a0,a1⟩,⟨a2,a3⟩⟩
  exact h a0 a1 a2 a3

set_option maxRecDepth 4000 in
theorem gf16_coordinate_inverse_other (n : Fin 16) : gf16ToByte (gf16FromByte n) = n := by
  have h : ∀ n : Fin 16, gf16ToByte (gf16FromByte n) = n := by decide
  exact h n

theorem gf16_coordinate_bijective : Function.Injective gf16ToByte ∧ (∀ n : Fin 16, ∃ a : GF16, gf16ToByte a = n) := by
  constructor
  · intro a b h
    have h' := congrArg gf16FromByte h
    simpa only [gf16_coordinate_inverse] using h'
  · intro n
    exact ⟨gf16FromByte n,gf16_coordinate_inverse_other n⟩

theorem gf16_coordinate_zero : gf16ToByte gf16Zero = 0 := by decide
theorem gf16_coordinate_one : gf16ToByte gf16One = 15 := by decide

theorem gf16_field_certificate :
    ∃ F : CharacteristicTwoField GF16,
      F.zero = gf16Zero ∧ F.one = gf16One ∧
      F.add = gf16Add ∧ F.mul = gf16Mul ∧ F.inv = gf16Inv := by
  exact ⟨gf16Field,rfl,rfl,rfl,rfl,rfl⟩

/-- Little-endian packing of normal-basis coordinates, not the AES polynomial basis. -/
def gf256CoordinateNat (a : GF256) : Nat :=
  (if a.1.1.1 then 1 else 0) + (if a.1.1.2 then 2 else 0) + (if a.1.2.1 then 4 else 0) + (if a.1.2.2 then 8 else 0) + (if a.2.1.1 then 16 else 0) + (if a.2.1.2 then 32 else 0) + (if a.2.2.1 then 64 else 0) + (if a.2.2.2 then 128 else 0)
theorem gf256_coordinate_bound (a : GF256) : gf256CoordinateNat a < 256 := by
  have h : ∀ a0 a1 a2 a3 a4 a5 a6 a7 : Bool, gf256CoordinateNat (((a0,a1),(a2,a3)),((a4,a5),(a6,a7))) < 256 := by decide
  rcases a with ⟨⟨⟨a0,a1⟩,⟨a2,a3⟩⟩,⟨⟨a4,a5⟩,⟨a6,a7⟩⟩⟩
  exact h a0 a1 a2 a3 a4 a5 a6 a7

def gf256ToByte (a : GF256) : Fin 256 := ⟨gf256CoordinateNat a,gf256_coordinate_bound a⟩
def gf256FromByte (n : Fin 256) : GF256 :=
  (((n.val.testBit 0,n.val.testBit 1),(n.val.testBit 2,n.val.testBit 3)),((n.val.testBit 4,n.val.testBit 5),(n.val.testBit 6,n.val.testBit 7)))

set_option maxRecDepth 4000 in
theorem gf256_coordinate_inverse (a : GF256) : gf256FromByte (gf256ToByte a) = a := by
  have h : ∀ a0 a1 a2 a3 a4 a5 a6 a7 : Bool, gf256FromByte (gf256ToByte (((a0,a1),(a2,a3)),((a4,a5),(a6,a7)))) = (((a0,a1),(a2,a3)),((a4,a5),(a6,a7))) := by decide
  rcases a with ⟨⟨⟨a0,a1⟩,⟨a2,a3⟩⟩,⟨⟨a4,a5⟩,⟨a6,a7⟩⟩⟩
  exact h a0 a1 a2 a3 a4 a5 a6 a7

set_option maxRecDepth 4000 in
theorem gf256_coordinate_inverse_other (n : Fin 256) : gf256ToByte (gf256FromByte n) = n := by
  have h : ∀ n : Fin 256, gf256ToByte (gf256FromByte n) = n := by decide
  exact h n

theorem gf256_coordinate_bijective : Function.Injective gf256ToByte ∧ (∀ n : Fin 256, ∃ a : GF256, gf256ToByte a = n) := by
  constructor
  · intro a b h
    have h' := congrArg gf256FromByte h
    simpa only [gf256_coordinate_inverse] using h'
  · intro n
    exact ⟨gf256FromByte n,gf256_coordinate_inverse_other n⟩

theorem gf256_coordinate_zero : gf256ToByte gf256Zero = 0 := by decide
theorem gf256_coordinate_one : gf256ToByte gf256One = 255 := by decide

theorem gf256_field_certificate :
    ∃ F : CharacteristicTwoField GF256,
      F.zero = gf256Zero ∧ F.one = gf256One ∧
      F.add = gf256Add ∧ F.mul = gf256Mul ∧ F.inv = gf256Inv := by
  exact ⟨gf256Field,rfl,rfl,rfl,rfl,rfl⟩

end CryptoQUBO
