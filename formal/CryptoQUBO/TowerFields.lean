module
public import CryptoQUBO.Basic
@[expose] public section
namespace CryptoQUBO

/-- Coordinates (a0,a1) mean a0*t + a1*t^2, where t^2+t+1=0. -/
abbrev GF4 := Bool × Bool
abbrev GF16 := GF4 × GF4

def gf4Zero : GF4 := (false, false)
def gf4One : GF4 := (true, true)
def gf4Nu : GF4 := (false, true)
def gf4Add (a b : GF4) : GF4 := (Bool.xor a.1 b.1, Bool.xor a.2 b.2)

def gf4Mul (a b : GF4) : GF4 :=
  (Bool.xor (a.2 && b.2) (Bool.xor (a.2 && b.1) (a.1 && b.2)),
   Bool.xor (a.2 && b.1) (Bool.xor (a.1 && b.2) (a.1 && b.1)))

def gf4Square (a : GF4) : GF4 := (a.2, a.1)
def gf4Scale (a : GF4) : GF4 := (Bool.xor a.2 a.1, a.1)
def gf4Inv (a : GF4) : GF4 := gf4Square a

/-- Polynomial-basis multiplication reduced modulo t^2+t+1. -/
def gf4PolyMul (a b : Bool × Bool) : Bool × Bool :=
  (Bool.xor (a.1 && b.1) (a.2 && b.2),
   Bool.xor (Bool.xor (a.1 && b.2) (a.2 && b.1)) (a.2 && b.2))

def gf4ToPoly (a : GF4) : Bool × Bool := (a.2, Bool.xor a.1 a.2)
def gf4FromPoly (a : Bool × Bool) : GF4 := (Bool.xor a.1 a.2, a.1)

theorem gf4_basis_inverse (a : GF4) : gf4FromPoly (gf4ToPoly a) = a := by
  rcases a with ⟨a0,a1⟩
  cases a0 <;> cases a1 <;> decide

theorem gf4_mul_polynomial (a b : GF4) :
    gf4ToPoly (gf4Mul a b) = gf4PolyMul (gf4ToPoly a) (gf4ToPoly b) := by
  rcases a with ⟨a0,a1⟩
  rcases b with ⟨b0,b1⟩
  cases a0 <;> cases a1 <;> cases b0 <;> cases b1 <;> decide

theorem gf4_add_zero (a : GF4) : gf4Add a gf4Zero = a := by
  rcases a with ⟨a0,a1⟩
  cases a0 <;> cases a1 <;> decide

theorem gf4_add_self (a : GF4) : gf4Add a a = gf4Zero := by
  rcases a with ⟨a0,a1⟩
  cases a0 <;> cases a1 <;> decide

theorem gf4_add_comm (a b : GF4) : gf4Add a b = gf4Add b a := by
  rcases a with ⟨a0,a1⟩
  rcases b with ⟨b0,b1⟩
  cases a0 <;> cases a1 <;> cases b0 <;> cases b1 <;> decide

theorem gf4_add_assoc (a b c : GF4) : gf4Add (gf4Add a b) c = gf4Add a (gf4Add b c) := by
  rcases a with ⟨a0,a1⟩
  rcases b with ⟨b0,b1⟩
  rcases c with ⟨c0,c1⟩
  cases a0 <;> cases a1 <;> cases b0 <;> cases b1 <;> cases c0 <;> cases c1 <;> decide

theorem gf4_mul_zero (a : GF4) : gf4Mul a gf4Zero = gf4Zero := by
  rcases a with ⟨a0,a1⟩
  cases a0 <;> cases a1 <;> decide

theorem gf4_mul_one (a : GF4) : gf4Mul a gf4One = a := by
  rcases a with ⟨a0,a1⟩
  cases a0 <;> cases a1 <;> decide

theorem gf4_mul_comm (a b : GF4) : gf4Mul a b = gf4Mul b a := by
  rcases a with ⟨a0,a1⟩
  rcases b with ⟨b0,b1⟩
  cases a0 <;> cases a1 <;> cases b0 <;> cases b1 <;> decide

theorem gf4_mul_assoc (a b c : GF4) : gf4Mul (gf4Mul a b) c = gf4Mul a (gf4Mul b c) := by
  rcases a with ⟨a0,a1⟩
  rcases b with ⟨b0,b1⟩
  rcases c with ⟨c0,c1⟩
  cases a0 <;> cases a1 <;> cases b0 <;> cases b1 <;> cases c0 <;> cases c1 <;> decide

theorem gf4_distributive (a b c : GF4) :
    gf4Mul a (gf4Add b c) = gf4Add (gf4Mul a b) (gf4Mul a c) := by
  rcases a with ⟨a0,a1⟩
  rcases b with ⟨b0,b1⟩
  rcases c with ⟨c0,c1⟩
  cases a0 <;> cases a1 <;> cases b0 <;> cases b1 <;> cases c0 <;> cases c1 <;> decide

theorem gf4_square_mul (a : GF4) : gf4Square a = gf4Mul a a := by
  rcases a with ⟨a0,a1⟩
  cases a0 <;> cases a1 <;> decide

theorem gf4_scale_mul (a : GF4) : gf4Scale a = gf4Mul gf4Nu a := by
  rcases a with ⟨a0,a1⟩
  cases a0 <;> cases a1 <;> decide

theorem gf4_inverse_zero : gf4Inv gf4Zero = gf4Zero := rfl

theorem gf4_inverse_law (a : GF4) (ha : a ≠ gf4Zero) : gf4Mul a (gf4Inv a) = gf4One := by
  rcases a with ⟨a0,a1⟩
  cases a0 <;> cases a1 <;> simp_all [gf4Zero] <;> decide

/-- The next quadratic extension has no base-field root. -/
theorem gf16_quadratic_no_root (a : GF4) :
    gf4Add (gf4Add (gf4Mul a a) a) gf4Nu ≠ gf4Zero := by
  rcases a with ⟨a0,a1⟩
  cases a0 <;> cases a1 <;> decide

/-- Coordinates A*b+B*(b+1), with b^2+b+nu=0 over GF4. -/
def gf16Zero : GF16 := (gf4Zero,gf4Zero)
def gf16One : GF16 := (gf4One,gf4One)
def gf16Add (a b : GF16) : GF16 := (gf4Add a.1 b.1,gf4Add a.2 b.2)
def gf16Mul (a b : GF16) : GF16 :=
  let e := gf4Scale (gf4Mul (gf4Add a.1 a.2) (gf4Add b.1 b.2))
  (gf4Add (gf4Mul a.1 b.1) e,gf4Add (gf4Mul a.2 b.2) e)

def gf16Norm (a : GF16) : GF4 :=
  gf4Add (gf4Scale (gf4Square (gf4Add a.1 a.2))) (gf4Mul a.1 a.2)

def gf16Inv (a : GF16) : GF16 :=
  let n := gf4Inv (gf16Norm a)
  (gf4Mul n a.2,gf4Mul n a.1)

def gf16ToPoly (a : GF16) : GF4 × GF4 := (a.2,gf4Add a.1 a.2)
def gf16FromPoly (a : GF4 × GF4) : GF16 := (gf4Add a.1 a.2,a.1)
def gf16PolyMul (a b : GF4 × GF4) : GF4 × GF4 :=
  (gf4Add (gf4Mul a.1 b.1) (gf4Mul gf4Nu (gf4Mul a.2 b.2)),
   gf4Add (gf4Add (gf4Mul a.1 b.2) (gf4Mul a.2 b.1)) (gf4Mul a.2 b.2))

set_option maxHeartbeats 8000000 in
theorem gf16_mul_assoc (a b c : GF16) :
    gf16Mul (gf16Mul a b) c = gf16Mul a (gf16Mul b c) := by
  have h : ∀ a0 a1 a2 a3 b0 b1 b2 b3 c0 c1 c2 c3 : Bool,
    gf16Mul (gf16Mul ((a0,a1),(a2,a3)) ((b0,b1),(b2,b3))) ((c0,c1),(c2,c3)) =
    gf16Mul ((a0,a1),(a2,a3)) (gf16Mul ((b0,b1),(b2,b3)) ((c0,c1),(c2,c3))) := by decide
  rcases a with ⟨⟨a0,a1⟩,⟨a2,a3⟩⟩
  rcases b with ⟨⟨b0,b1⟩,⟨b2,b3⟩⟩
  rcases c with ⟨⟨c0,c1⟩,⟨c2,c3⟩⟩
  exact h a0 a1 a2 a3 b0 b1 b2 b3 c0 c1 c2 c3

set_option maxHeartbeats 8000000 in
theorem gf16_distributive (a b c : GF16) :
    gf16Mul a (gf16Add b c) = gf16Add (gf16Mul a b) (gf16Mul a c) := by
  have h : ∀ a0 a1 a2 a3 b0 b1 b2 b3 c0 c1 c2 c3 : Bool,
    gf16Mul ((a0,a1),(a2,a3)) (gf16Add ((b0,b1),(b2,b3)) ((c0,c1),(c2,c3))) =
    gf16Add (gf16Mul ((a0,a1),(a2,a3)) ((b0,b1),(b2,b3)))
      (gf16Mul ((a0,a1),(a2,a3)) ((c0,c1),(c2,c3))) := by decide
  rcases a with ⟨⟨a0,a1⟩,⟨a2,a3⟩⟩
  rcases b with ⟨⟨b0,b1⟩,⟨b2,b3⟩⟩
  rcases c with ⟨⟨c0,c1⟩,⟨c2,c3⟩⟩
  exact h a0 a1 a2 a3 b0 b1 b2 b3 c0 c1 c2 c3

set_option maxHeartbeats 8000000 in
theorem gf16_basis_inverse (a : GF16) : gf16FromPoly (gf16ToPoly a) = a := by
  have h : ∀ a0 a1 a2 a3 : Bool, gf16FromPoly (gf16ToPoly ((a0,a1),(a2,a3))) = ((a0,a1),(a2,a3)) := by decide
  rcases a with ⟨⟨a0,a1⟩,⟨a2,a3⟩⟩
  exact h a0 a1 a2 a3

set_option maxHeartbeats 8000000 in
theorem gf16_basis_inverse_other (a : GF16) : gf16ToPoly (gf16FromPoly a) = a := by
  have h : ∀ a0 a1 a2 a3 : Bool, gf16ToPoly (gf16FromPoly ((a0,a1),(a2,a3))) = ((a0,a1),(a2,a3)) := by decide
  rcases a with ⟨⟨a0,a1⟩,⟨a2,a3⟩⟩
  exact h a0 a1 a2 a3

set_option maxHeartbeats 8000000 in
theorem gf16_mul_polynomial (a b : GF16) : gf16ToPoly (gf16Mul a b) = gf16PolyMul (gf16ToPoly a) (gf16ToPoly b) := by
  have h : ∀ a0 a1 a2 a3 b0 b1 b2 b3 : Bool, gf16ToPoly (gf16Mul ((a0,a1),(a2,a3)) ((b0,b1),(b2,b3))) = gf16PolyMul (gf16ToPoly ((a0,a1),(a2,a3))) (gf16ToPoly ((b0,b1),(b2,b3))) := by decide
  rcases a with ⟨⟨a0,a1⟩,⟨a2,a3⟩⟩
  rcases b with ⟨⟨b0,b1⟩,⟨b2,b3⟩⟩
  exact h a0 a1 a2 a3 b0 b1 b2 b3

set_option maxHeartbeats 8000000 in
theorem gf16_add_zero (a : GF16) : gf16Add a gf16Zero = a := by
  have h : ∀ a0 a1 a2 a3 : Bool, gf16Add ((a0,a1),(a2,a3)) gf16Zero = ((a0,a1),(a2,a3)) := by decide
  rcases a with ⟨⟨a0,a1⟩,⟨a2,a3⟩⟩
  exact h a0 a1 a2 a3

set_option maxHeartbeats 8000000 in
theorem gf16_add_self (a : GF16) : gf16Add a a = gf16Zero := by
  have h : ∀ a0 a1 a2 a3 : Bool, gf16Add ((a0,a1),(a2,a3)) ((a0,a1),(a2,a3)) = gf16Zero := by decide
  rcases a with ⟨⟨a0,a1⟩,⟨a2,a3⟩⟩
  exact h a0 a1 a2 a3

set_option maxHeartbeats 8000000 in
theorem gf16_add_comm (a b : GF16) : gf16Add a b = gf16Add b a := by
  have h : ∀ a0 a1 a2 a3 b0 b1 b2 b3 : Bool, gf16Add ((a0,a1),(a2,a3)) ((b0,b1),(b2,b3)) = gf16Add ((b0,b1),(b2,b3)) ((a0,a1),(a2,a3)) := by decide
  rcases a with ⟨⟨a0,a1⟩,⟨a2,a3⟩⟩
  rcases b with ⟨⟨b0,b1⟩,⟨b2,b3⟩⟩
  exact h a0 a1 a2 a3 b0 b1 b2 b3

set_option maxHeartbeats 8000000 in
theorem gf16_add_assoc (a b c : GF16) : gf16Add (gf16Add a b) c = gf16Add a (gf16Add b c) := by
  have h : ∀ a0 a1 a2 a3 b0 b1 b2 b3 c0 c1 c2 c3 : Bool, gf16Add (gf16Add ((a0,a1),(a2,a3)) ((b0,b1),(b2,b3))) ((c0,c1),(c2,c3)) = gf16Add ((a0,a1),(a2,a3)) (gf16Add ((b0,b1),(b2,b3)) ((c0,c1),(c2,c3))) := by decide
  rcases a with ⟨⟨a0,a1⟩,⟨a2,a3⟩⟩
  rcases b with ⟨⟨b0,b1⟩,⟨b2,b3⟩⟩
  rcases c with ⟨⟨c0,c1⟩,⟨c2,c3⟩⟩
  exact h a0 a1 a2 a3 b0 b1 b2 b3 c0 c1 c2 c3

set_option maxHeartbeats 8000000 in
theorem gf16_mul_zero (a : GF16) : gf16Mul a gf16Zero = gf16Zero := by
  have h : ∀ a0 a1 a2 a3 : Bool, gf16Mul ((a0,a1),(a2,a3)) gf16Zero = gf16Zero := by decide
  rcases a with ⟨⟨a0,a1⟩,⟨a2,a3⟩⟩
  exact h a0 a1 a2 a3

set_option maxHeartbeats 8000000 in
theorem gf16_mul_one (a : GF16) : gf16Mul a gf16One = a := by
  have h : ∀ a0 a1 a2 a3 : Bool, gf16Mul ((a0,a1),(a2,a3)) gf16One = ((a0,a1),(a2,a3)) := by decide
  rcases a with ⟨⟨a0,a1⟩,⟨a2,a3⟩⟩
  exact h a0 a1 a2 a3

set_option maxHeartbeats 8000000 in
theorem gf16_mul_comm (a b : GF16) : gf16Mul a b = gf16Mul b a := by
  have h : ∀ a0 a1 a2 a3 b0 b1 b2 b3 : Bool, gf16Mul ((a0,a1),(a2,a3)) ((b0,b1),(b2,b3)) = gf16Mul ((b0,b1),(b2,b3)) ((a0,a1),(a2,a3)) := by decide
  rcases a with ⟨⟨a0,a1⟩,⟨a2,a3⟩⟩
  rcases b with ⟨⟨b0,b1⟩,⟨b2,b3⟩⟩
  exact h a0 a1 a2 a3 b0 b1 b2 b3

set_option maxHeartbeats 8000000 in
theorem gf16_norm_zero_iff (a : GF16) : gf16Norm a = gf4Zero ↔ a = gf16Zero := by
  have h : ∀ a0 a1 a2 a3 : Bool, gf16Norm ((a0,a1),(a2,a3)) = gf4Zero ↔ ((a0,a1),(a2,a3)) = gf16Zero := by decide
  rcases a with ⟨⟨a0,a1⟩,⟨a2,a3⟩⟩
  exact h a0 a1 a2 a3

theorem gf16_inverse_zero : gf16Inv gf16Zero = gf16Zero := by decide

set_option maxHeartbeats 8000000 in
theorem gf16_inverse_law (a : GF16) (ha : a ≠ gf16Zero) : gf16Mul a (gf16Inv a) = gf16One := by
  have h : ∀ a0 a1 a2 a3 : Bool, ((a0,a1),(a2,a3)) ≠ gf16Zero → gf16Mul ((a0,a1),(a2,a3)) (gf16Inv ((a0,a1),(a2,a3))) = gf16One := by decide
  rcases a with ⟨⟨a0,a1⟩,⟨a2,a3⟩⟩
  exact h a0 a1 a2 a3 ha

set_option maxHeartbeats 8000000 in
theorem gf16_inverse_involution (a : GF16) : gf16Inv (gf16Inv a) = a := by
  have h : ∀ a0 a1 a2 a3 : Bool, gf16Inv (gf16Inv ((a0,a1),(a2,a3))) = ((a0,a1),(a2,a3)) := by decide
  rcases a with ⟨⟨a0,a1⟩,⟨a2,a3⟩⟩
  exact h a0 a1 a2 a3

/-- Core-only field interface: additive inverses are each element itself. -/
structure CharacteristicTwoField (A : Type) where
  zero : A
  one : A
  add : A → A → A
  mul : A → A → A
  inv : A → A
  zero_ne_one : zero ≠ one
  add_zero : ∀ a, add a zero = a
  add_self : ∀ a, add a a = zero
  add_comm : ∀ a b, add a b = add b a
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  mul_zero : ∀ a, mul a zero = zero
  mul_one : ∀ a, mul a one = a
  mul_comm : ∀ a b, mul a b = mul b a
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  distributive : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)
  inv_zero : inv zero = zero
  inverse : ∀ a, a ≠ zero → mul a (inv a) = one

def gf4Field : CharacteristicTwoField GF4 where
  zero := gf4Zero
  one := gf4One
  add := gf4Add
  mul := gf4Mul
  inv := gf4Inv
  zero_ne_one := by decide
  add_zero := gf4_add_zero
  add_self := gf4_add_self
  add_comm := gf4_add_comm
  add_assoc := gf4_add_assoc
  mul_zero := gf4_mul_zero
  mul_one := gf4_mul_one
  mul_comm := gf4_mul_comm
  mul_assoc := gf4_mul_assoc
  distributive := gf4_distributive
  inv_zero := gf4_inverse_zero
  inverse := gf4_inverse_law

def gf16Field : CharacteristicTwoField GF16 where
  zero := gf16Zero
  one := gf16One
  add := gf16Add
  mul := gf16Mul
  inv := gf16Inv
  zero_ne_one := by decide
  add_zero := gf16_add_zero
  add_self := gf16_add_self
  add_comm := gf16_add_comm
  add_assoc := gf16_add_assoc
  mul_zero := gf16_mul_zero
  mul_one := gf16_mul_one
  mul_comm := gf16_mul_comm
  mul_assoc := gf16_mul_assoc
  distributive := gf16_distributive
  inv_zero := gf16_inverse_zero
  inverse := gf16_inverse_law

end CryptoQUBO
