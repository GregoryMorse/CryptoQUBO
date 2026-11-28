module
public import CryptoQUBO.QuadraticExtension
public import CryptoQUBO.AesGadgets
@[expose] public section
namespace CryptoQUBO

abbrev GF256 := GF16 × GF16

/-- The scalar selected by square_scale_gf2_4: nu² in the first GF4 component. -/
def gf256Mu : GF16 := (gf4Square gf4Nu,gf4Zero)
def gf256Zero : GF256 := (gf16Zero,gf16Zero)
def gf256One : GF256 := (gf16One,gf16One)
def gf256Add (a b : GF256) : GF256 := quadraticAdd gf16Field a b
def gf256Mul (a b : GF256) : GF256 := quadraticNormalMul gf16Field gf256Mu a b
def gf256ToPoly (a : GF256) : GF16 × GF16 := quadraticToPoly gf16Field a
def gf256FromPoly (a : GF16 × GF16) : GF256 := quadraticFromPoly gf16Field a
def gf256PolyMul (a b : GF16 × GF16) : GF16 × GF16 :=
  quadraticPolyMul gf16Field gf256Mu a b

def gf16Square (a : GF16) : GF16 := gf16Mul a a
def gf16SquareScale (a : GF16) : GF16 := gf16Mul gf256Mu (gf16Square a)
def gf256Norm (a : GF256) : GF16 :=
  gf16Add (gf16SquareScale (gf16Add a.1 a.2)) (gf16Mul a.1 a.2)
def gf256Inv (a : GF256) : GF256 :=
  let n := gf16Inv (gf256Norm a)
  (gf16Mul n a.2,gf16Mul n a.1)

/-- Literal scalar arithmetic from the current source; no compiler wire operations. -/
def gf4SquareScaleArithmetic (a : GF4) : GF4 := (a.2,Bool.xor a.2 a.1)
def gf16SquareScaleArithmetic (a : GF16) : GF16 :=
  (gf4SquareScaleArithmetic (gf4Square a.1),gf4Square (gf4Add a.2 a.1))

def gf256InvArithmetic (a : GF256) : GF256 :=
  let e := gf16Mul a.2 a.1
  let n := gf16SourceInv (gf16Add (gf16SquareScaleArithmetic (gf16Add a.2 a.1)) e)
  (gf16Mul n a.2,gf16Mul n a.1)

theorem gf256_mul_assoc (a b c : GF256) :
    gf256Mul (gf256Mul a b) c = gf256Mul a (gf256Mul b c) :=
  quadraticNormal_mul_assoc gf16Field gf256Mu a b c

theorem gf256_mul_comm (a b : GF256) : gf256Mul a b = gf256Mul b a :=
  quadraticNormal_mul_comm gf16Field gf256Mu a b

theorem gf256_distributive (a b c : GF256) :
    gf256Mul a (gf256Add b c) = gf256Add (gf256Mul a b) (gf256Mul a c) :=
  quadraticNormal_distributive gf16Field gf256Mu a b c

theorem gf256_mul_zero (a : GF256) : gf256Mul a gf256Zero = gf256Zero :=
  quadraticNormal_mul_zero gf16Field gf256Mu a

theorem gf256_mul_one (a : GF256) : gf256Mul a gf256One = a :=
  quadraticNormal_mul_one gf16Field gf256Mu a

theorem gf256_add_assoc (a b c : GF256) :
    gf256Add (gf256Add a b) c = gf256Add a (gf256Add b c) :=
  quadratic_add_assoc gf16Field a b c

theorem gf256_add_comm (a b : GF256) : gf256Add a b = gf256Add b a :=
  quadratic_add_comm gf16Field a b

theorem gf256_add_zero (a : GF256) : gf256Add a gf256Zero = a :=
  quadratic_add_zero gf16Field a

theorem gf256_add_self (a : GF256) : gf256Add a a = gf256Zero :=
  quadratic_add_self gf16Field a

theorem gf256_basis_inverse (a : GF256) : gf256FromPoly (gf256ToPoly a) = a :=
  quadratic_basis_inverse gf16Field a

theorem gf256_basis_inverse_other (a : GF256) : gf256ToPoly (gf256FromPoly a) = a :=
  quadratic_basis_inverse_other gf16Field a

theorem gf256_mul_polynomial (a b : GF256) :
    gf256ToPoly (gf256Mul a b) = gf256PolyMul (gf256ToPoly a) (gf256ToPoly b) :=
  quadraticToPoly_mul gf16Field gf256Mu a b

theorem gf256_add_polynomial (a b : GF256) :
    gf256ToPoly (gf256Add a b) = gf256Add (gf256ToPoly a) (gf256ToPoly b) :=
  quadraticToPoly_add gf16Field a b

theorem gf256_mul_normal_formula (a b : GF256) :
    gf256Mul a b =
      let e := gf16Mul gf256Mu (gf16Mul (gf16Add a.1 a.2) (gf16Add b.1 b.2))
      (gf16Add (gf16Mul a.1 b.1) e,gf16Add (gf16Mul a.2 b.2) e) :=
  quadraticNormal_mul_formula gf16Field gf256Mu a b

set_option maxHeartbeats 12000000 in
theorem gf256_quadratic_no_root (a : GF16) :
    gf16Add (gf16Add (gf16Mul a a) a) gf256Mu ≠ gf16Zero := by
  have h : ∀ a0 a1 a2 a3 : Bool,
    gf16Add (gf16Add (gf16Mul ((a0,a1),(a2,a3)) ((a0,a1),(a2,a3))) ((a0,a1),(a2,a3))) gf256Mu ≠ gf16Zero := by decide
  rcases a with ⟨⟨a0,a1⟩,⟨a2,a3⟩⟩
  exact h a0 a1 a2 a3

set_option maxHeartbeats 12000000 in
theorem gf16_square_scale_arithmetic_correct (a : GF16) :
    gf16SquareScaleArithmetic a = gf16SquareScale a := by
  have h : ∀ a0 a1 a2 a3 : Bool,
    gf16SquareScaleArithmetic ((a0,a1),(a2,a3)) = gf16SquareScale ((a0,a1),(a2,a3)) := by decide
  rcases a with ⟨⟨a0,a1⟩,⟨a2,a3⟩⟩
  exact h a0 a1 a2 a3

set_option maxHeartbeats 12000000 in
theorem gf256_norm_zero_iff (a : GF256) :
    gf256Norm a = gf16Zero ↔ a = gf256Zero := by
  have h : ∀ a0 a1 a2 a3 a4 a5 a6 a7 : Bool,
    gf256Norm (((a0,a1),(a2,a3)),((a4,a5),(a6,a7))) = gf16Zero ↔ (((a0,a1),(a2,a3)),((a4,a5),(a6,a7))) = gf256Zero := by decide
  rcases a with ⟨⟨⟨a0,a1⟩,⟨a2,a3⟩⟩,⟨⟨a4,a5⟩,⟨a6,a7⟩⟩⟩
  exact h a0 a1 a2 a3 a4 a5 a6 a7

set_option maxHeartbeats 12000000 in
theorem gf256_inverse_law (a : GF256) (ha : a ≠ gf256Zero) :
    gf256Mul a (gf256Inv a) = gf256One := by
  have h : ∀ a0 a1 a2 a3 a4 a5 a6 a7 : Bool,
    (((a0,a1),(a2,a3)),((a4,a5),(a6,a7))) ≠ gf256Zero → gf256Mul (((a0,a1),(a2,a3)),((a4,a5),(a6,a7))) (gf256Inv (((a0,a1),(a2,a3)),((a4,a5),(a6,a7)))) = gf256One := by decide
  rcases a with ⟨⟨⟨a0,a1⟩,⟨a2,a3⟩⟩,⟨⟨a4,a5⟩,⟨a6,a7⟩⟩⟩
  exact h a0 a1 a2 a3 a4 a5 a6 a7 ha

set_option maxHeartbeats 12000000 in
theorem gf256_inverse_involution (a : GF256) :
    gf256Inv (gf256Inv a) = a := by
  have h : ∀ a0 a1 a2 a3 a4 a5 a6 a7 : Bool,
    gf256Inv (gf256Inv (((a0,a1),(a2,a3)),((a4,a5),(a6,a7)))) = (((a0,a1),(a2,a3)),((a4,a5),(a6,a7))) := by decide
  rcases a with ⟨⟨⟨a0,a1⟩,⟨a2,a3⟩⟩,⟨⟨a4,a5⟩,⟨a6,a7⟩⟩⟩
  exact h a0 a1 a2 a3 a4 a5 a6 a7

theorem gf256_inverse_zero : gf256Inv gf256Zero = gf256Zero := by decide

theorem gf256_inverse_arithmetic_correct (a : GF256) : gf256InvArithmetic a = gf256Inv a := by
  unfold gf256InvArithmetic gf256Inv gf256Norm
  simp only [gf16_source_inv_correct, gf16_square_scale_arithmetic_correct,
    gf16_add_comm a.2 a.1, gf16_mul_comm a.2 a.1]

def gf256Field : CharacteristicTwoField GF256 where
  zero := gf256Zero
  one := gf256One
  add := gf256Add
  mul := gf256Mul
  inv := gf256Inv
  zero_ne_one := by decide
  add_zero := gf256_add_zero
  add_self := gf256_add_self
  add_comm := gf256_add_comm
  add_assoc := gf256_add_assoc
  mul_zero := gf256_mul_zero
  mul_one := gf256_mul_one
  mul_comm := gf256_mul_comm
  mul_assoc := gf256_mul_assoc
  distributive := gf256_distributive
  inv_zero := gf256_inverse_zero
  inverse := gf256_inverse_law

end CryptoQUBO
