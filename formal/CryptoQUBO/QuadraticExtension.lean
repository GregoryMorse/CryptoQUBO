module
public import CryptoQUBO.TowerFields
@[expose] public section
namespace CryptoQUBO
variable {A : Type}

theorem field_add_zero_left (F : CharacteristicTwoField A) (a : A) :
    F.add F.zero a = a := by rw [F.add_comm, F.add_zero]

theorem field_mul_zero_left (F : CharacteristicTwoField A) (a : A) :
    F.mul F.zero a = F.zero := by rw [F.mul_comm, F.mul_zero]

theorem field_add_left_comm (F : CharacteristicTwoField A) (a b c : A) :
    F.add a (F.add b c) = F.add b (F.add a c) := by
  rw [← F.add_assoc, F.add_comm a b, F.add_assoc]

theorem field_mul_left_comm (F : CharacteristicTwoField A) (a b c : A) :
    F.mul a (F.mul b c) = F.mul b (F.mul a c) := by
  rw [← F.mul_assoc, F.mul_comm a b, F.mul_assoc]

theorem field_mul_add_right (F : CharacteristicTwoField A) (a b c : A) :
    F.mul (F.add a b) c = F.add (F.mul a c) (F.mul b c) := by
  rw [F.mul_comm, F.distributive, F.mul_comm c a, F.mul_comm c b]

theorem field_add_cancel_left (F : CharacteristicTwoField A) (a b : A) :
    F.add a (F.add a b) = b := by
  rw [← F.add_assoc, F.add_self, field_add_zero_left]

theorem field_add_pair_cancel (F : CharacteristicTwoField A) (a b e : A) :
    F.add (F.add a e) (F.add b e) = F.add a b := by
  rw [F.add_assoc, field_add_left_comm F e b e, F.add_self, F.add_zero]

def quadraticAdd (F : CharacteristicTwoField A) (x y : A × A) : A × A :=
  (F.add x.1 y.1, F.add x.2 y.2)

/-- Coefficients constant + linear*u, reduced modulo u²+u+mu. -/
def quadraticPolyMul (F : CharacteristicTwoField A) (mu : A) (x y : A × A) : A × A :=
  (F.add (F.mul x.1 y.1) (F.mul mu (F.mul x.2 y.2)),
   F.add (F.add (F.mul x.1 y.2) (F.mul x.2 y.1)) (F.mul x.2 y.2))

theorem quadraticPoly_mul_comm (F : CharacteristicTwoField A) (mu : A) (x y : A × A) :
    quadraticPolyMul F mu x y = quadraticPolyMul F mu y x := by
  apply Prod.ext <;>
    simp only [quadraticPolyMul, F.add_assoc, F.add_comm, field_add_left_comm,
      F.mul_assoc, F.mul_comm, field_mul_left_comm]

theorem quadraticPoly_mul_assoc (F : CharacteristicTwoField A) (mu : A)
    (x y z : A × A) :
    quadraticPolyMul F mu (quadraticPolyMul F mu x y) z =
      quadraticPolyMul F mu x (quadraticPolyMul F mu y z) := by
  apply Prod.ext <;>
    simp only [quadraticPolyMul, F.distributive, field_mul_add_right,
      F.add_assoc, F.add_comm, field_add_left_comm,
      F.mul_assoc, F.mul_comm, field_mul_left_comm]

theorem quadraticPoly_distributive (F : CharacteristicTwoField A) (mu : A)
    (x y z : A × A) :
    quadraticPolyMul F mu x (quadraticAdd F y z) =
      quadraticAdd F (quadraticPolyMul F mu x y) (quadraticPolyMul F mu x z) := by
  apply Prod.ext <;>
    simp only [quadraticPolyMul, quadraticAdd, F.distributive,
      F.add_assoc, F.add_comm, field_add_left_comm]

theorem quadraticPoly_mul_zero (F : CharacteristicTwoField A) (mu : A) (x : A × A) :
    quadraticPolyMul F mu x (F.zero,F.zero) = (F.zero,F.zero) := by
  apply Prod.ext <;>
    simp only [quadraticPolyMul, F.mul_zero, F.add_zero]

theorem quadraticPoly_mul_one (F : CharacteristicTwoField A) (mu : A) (x : A × A) :
    quadraticPolyMul F mu x (F.one,F.zero) = x := by
  apply Prod.ext <;>
    simp only [quadraticPolyMul, F.mul_one, F.mul_zero, F.add_zero, field_add_zero_left]

/-- Normal coordinates a*u + b*(u+1) in characteristic two. -/
def quadraticToPoly (F : CharacteristicTwoField A) (x : A × A) : A × A :=
  (x.2,F.add x.1 x.2)

def quadraticFromPoly (F : CharacteristicTwoField A) (x : A × A) : A × A :=
  (F.add x.1 x.2,x.1)

theorem quadratic_basis_inverse (F : CharacteristicTwoField A) (x : A × A) :
    quadraticFromPoly F (quadraticToPoly F x) = x := by
  apply Prod.ext <;>
    simp only [quadraticFromPoly, quadraticToPoly,
      F.add_assoc, F.add_comm, field_add_left_comm, F.add_self, F.add_zero, field_add_zero_left,
      field_add_cancel_left]

theorem quadratic_basis_inverse_other (F : CharacteristicTwoField A) (x : A × A) :
    quadraticToPoly F (quadraticFromPoly F x) = x := by
  apply Prod.ext <;>
    simp only [quadraticFromPoly, quadraticToPoly,
      F.add_assoc, F.add_comm, field_add_left_comm, F.add_self, F.add_zero, field_add_zero_left,
      field_add_cancel_left]

theorem quadraticToPoly_injective (F : CharacteristicTwoField A) :
    Function.Injective (quadraticToPoly F) := by
  intro x y h
  have h' := congrArg (quadraticFromPoly F) h
  simpa only [quadratic_basis_inverse] using h'

theorem quadraticToPoly_add (F : CharacteristicTwoField A) (x y : A × A) :
    quadraticToPoly F (quadraticAdd F x y) =
      quadraticAdd F (quadraticToPoly F x) (quadraticToPoly F y) := by
  apply Prod.ext <;>
    simp only [quadraticToPoly, quadraticAdd, F.add_assoc, F.add_comm, field_add_left_comm]

def quadraticNormalMul (F : CharacteristicTwoField A) (mu : A) (x y : A × A) : A × A :=
  quadraticFromPoly F (quadraticPolyMul F mu (quadraticToPoly F x) (quadraticToPoly F y))

theorem quadraticToPoly_mul (F : CharacteristicTwoField A) (mu : A) (x y : A × A) :
    quadraticToPoly F (quadraticNormalMul F mu x y) =
      quadraticPolyMul F mu (quadraticToPoly F x) (quadraticToPoly F y) :=
  quadratic_basis_inverse_other F _

theorem quadraticNormal_mul_formula (F : CharacteristicTwoField A) (mu : A) (x y : A × A) :
    quadraticNormalMul F mu x y =
      let e := F.mul mu (F.mul (F.add x.1 x.2) (F.add y.1 y.2))
      (F.add (F.mul x.1 y.1) e,F.add (F.mul x.2 y.2) e) := by
  apply Prod.ext <;>
    simp only [quadraticNormalMul, quadraticFromPoly, quadraticPolyMul, quadraticToPoly,
      F.distributive, field_mul_add_right, F.add_assoc, F.add_comm, field_add_left_comm,
      F.add_self, F.add_zero, field_add_zero_left, field_add_cancel_left]

theorem quadraticNormal_mul_assoc (F : CharacteristicTwoField A) (mu : A)
    (x y z : A × A) :
    quadraticNormalMul F mu (quadraticNormalMul F mu x y) z =
      quadraticNormalMul F mu x (quadraticNormalMul F mu y z) := by
  apply quadraticToPoly_injective F
  simp only [quadraticToPoly_mul]
  exact quadraticPoly_mul_assoc F mu _ _ _

theorem quadraticNormal_mul_comm (F : CharacteristicTwoField A) (mu : A) (x y : A × A) :
    quadraticNormalMul F mu x y = quadraticNormalMul F mu y x := by
  apply quadraticToPoly_injective F
  simp only [quadraticToPoly_mul]
  exact quadraticPoly_mul_comm F mu _ _

theorem quadraticNormal_distributive (F : CharacteristicTwoField A) (mu : A)
    (x y z : A × A) :
    quadraticNormalMul F mu x (quadraticAdd F y z) =
      quadraticAdd F (quadraticNormalMul F mu x y) (quadraticNormalMul F mu x z) := by
  apply quadraticToPoly_injective F
  simp only [quadraticToPoly_mul, quadraticToPoly_add]
  exact quadraticPoly_distributive F mu _ _ _

theorem quadraticNormal_mul_zero (F : CharacteristicTwoField A) (mu : A) (x : A × A) :
    quadraticNormalMul F mu x (F.zero,F.zero) = (F.zero,F.zero) := by
  rw [quadraticNormal_mul_formula]
  apply Prod.ext <;>
    simp only [F.add_zero, F.mul_zero]

theorem quadraticNormal_mul_one (F : CharacteristicTwoField A) (mu : A) (x : A × A) :
    quadraticNormalMul F mu x (F.one,F.one) = x := by
  rw [quadraticNormal_mul_formula]
  apply Prod.ext <;>
    simp only [F.add_self, F.mul_zero, F.mul_one, F.add_zero]

theorem quadratic_add_assoc (F : CharacteristicTwoField A) (x y z : A × A) :
    quadraticAdd F (quadraticAdd F x y) z = quadraticAdd F x (quadraticAdd F y z) := by
  apply Prod.ext <;> exact F.add_assoc _ _ _

theorem quadratic_add_comm (F : CharacteristicTwoField A) (x y : A × A) :
    quadraticAdd F x y = quadraticAdd F y x := by
  apply Prod.ext <;> exact F.add_comm _ _

theorem quadratic_add_self (F : CharacteristicTwoField A) (x : A × A) :
    quadraticAdd F x x = (F.zero,F.zero) := by
  apply Prod.ext <;> exact F.add_self _

theorem quadratic_add_zero (F : CharacteristicTwoField A) (x : A × A) :
    quadraticAdd F x (F.zero,F.zero) = x := by
  apply Prod.ext <;> exact F.add_zero _

theorem gf4_basis_inverse_other (a : GF4) : gf4ToPoly (gf4FromPoly a) = a := by
  rcases a with ⟨a0,a1⟩
  cases a0 <;> cases a1 <;> decide

theorem gf4_add_polynomial (a b : GF4) :
    gf4ToPoly (gf4Add a b) = gf4Add (gf4ToPoly a) (gf4ToPoly b) := by
  rcases a with ⟨a0,a1⟩
  rcases b with ⟨b0,b1⟩
  cases a0 <;> cases a1 <;> cases b0 <;> cases b1 <;> decide

theorem gf16_add_polynomial (a b : GF16) :
    gf16ToPoly (gf16Add a b) = gf16Add (gf16ToPoly a) (gf16ToPoly b) :=
  quadraticToPoly_add gf4Field a b

end CryptoQUBO
