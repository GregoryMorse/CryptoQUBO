module
public import CryptoQUBO.AesSmallGadgetCoefficientBounds
public import CryptoQUBO.TowerForward4Source
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO

/-- Boolean diagonal reduction retains the affine row's nonzero offset. -/
theorem affine_square_offset_linear {n : Nat} (a : Affine n) (i : Fin n) :
    (affineProductQubo a a).linear i=
      affineWireCoefficient a i*(2*affineScalarConstant a+affineWireCoefficient a i) := by
  have h := affineProductQubo_correct a a (coefficientOneAssignment i)
  rw [quadratic_coefficient_one_eval,affine_coefficient_one_eval,
    affine_square_constant_coefficient] at h
  simp only [Int.add_mul,Int.mul_add,←Int.mul_assoc] at h ⊢
  have hc := Int.mul_comm (affineScalarConstant a) (affineWireCoefficient a i)
  have hd := Int.mul_comm (affineWireCoefficient a i) (2 : Int)
  have he : affineWireCoefficient a i*2*affineScalarConstant a=2*(affineScalarConstant a*affineWireCoefficient a i) := by
    rw [hd,Int.mul_assoc,Int.mul_comm (affineWireCoefficient a i)]
  omega

/-- Offsets cancel from the pair coefficient,but not from the diagonal. -/
theorem affine_square_offset_pair {n : Nat} (a : Affine n) (i j : Fin n)
    (hij : i.val<j.val) :
    (affineProductQubo a a).pair i j=2*(affineWireCoefficient a i*affineWireCoefficient a j) := by
  have hne : i≠j := by intro h; subst j; omega
  have h := affineProductQubo_correct a a (coefficientTwoAssignment i j)
  rw [quadratic_coefficient_two_eval _ _ _ hij,affine_coefficient_two_eval _ _ _ hne,
    affine_square_constant_coefficient,affine_square_offset_linear,
    affine_square_offset_linear] at h
  simp only [Int.add_mul,Int.mul_add] at h
  have hn (x y : Int) : x*(2*y)=2*(y*x) := by
    rw [Int.mul_left_comm,Int.mul_comm x y]
  rw [hn,hn] at h
  have hc := Int.mul_comm (affineScalarConstant a) (affineWireCoefficient a i)
  have hd := Int.mul_comm (affineScalarConstant a) (affineWireCoefficient a j)
  have he := Int.mul_comm (affineWireCoefficient a i) (affineWireCoefficient a j)
  omega

def towerBlockLinearContribution {n : Nat} (b : TowerSourceBlock n) (i : Fin n) : Int :=
  match b with
  | .gf4 w => (termsCompile (reindexTerms w currentGF4Terms)).linear i
  | .gf16 w => (termsCompile (reindexTerms w currentGF16Terms)).linear i
  | .xor row => affineWireCoefficient row i*(2*affineScalarConstant row+affineWireCoefficient row i)

def towerBlockPairContribution {n : Nat} (b : TowerSourceBlock n) (i j : Fin n) : Int :=
  match b with
  | .gf4 w => (termsCompile (reindexTerms w currentGF4Terms)).pair i j
  | .gf16 w => (termsCompile (reindexTerms w currentGF16Terms)).pair i j
  | .xor row => 2*(affineWireCoefficient row i*affineWireCoefficient row j)

theorem tower_block_linear_contribution_exact {n : Nat} (b : TowerSourceBlock n) (i : Fin n) :
    (termsCompile (towerSourceBlockTerms b)).linear i=towerBlockLinearContribution b i := by
  cases b with
  | gf4 w => rfl
  | gf16 w => rfl
  | xor row => exact affine_square_offset_linear row i

theorem tower_block_pair_contribution_exact {n : Nat} (b : TowerSourceBlock n)
    (i j : Fin n) (hij : i.val<j.val) :
    (termsCompile (towerSourceBlockTerms b)).pair i j=towerBlockPairContribution b i j := by
  cases b with
  | gf4 w => rfl
  | gf16 w => rfl
  | xor row => exact affine_square_offset_pair row i j hij

/-- Every block incident on a shared wire contributes to the merged coefficient. -/
theorem tower_program_linear_contributions {n : Nat} (bs : List (TowerSourceBlock n)) (i : Fin n) :
    (termsCompile (towerSourceProgramTerms bs)).linear i=
      (bs.map (fun b => towerBlockLinearContribution b i)).sum := by
  induction bs with
  | nil => rfl
  | cons b bs ih =>
    rw [towerSourceProgramTerms,terms_compile_linear_append,tower_block_linear_contribution_exact,ih]
    rfl

theorem tower_program_pair_contributions {n : Nat} (bs : List (TowerSourceBlock n))
    (i j : Fin n) (hij : i.val<j.val) :
    (termsCompile (towerSourceProgramTerms bs)).pair i j=
      (bs.map (fun b => towerBlockPairContribution b i j)).sum := by
  induction bs with
  | nil => rfl
  | cons b bs ih =>
    rw [towerSourceProgramTerms,terms_compile_pair_append,tower_block_pair_contribution_exact _ _ _ hij,ih]
    rfl

/-- A bound on the merged mathematical block program,including all shared wires. -/
theorem tower_forward4_program_diagonal_bound :
    ∀ i : Fin 110,
      ((towerForward4Blocks.map (fun b => towerBlockLinearContribution b i)).sum).natAbs≤49 := by
  decide +kernel

theorem tower_forward4_compiled_program_diagonal_bound (i : Fin 110) :
    ((termsCompile (towerSourceProgramTerms towerForward4Blocks)).linear i).natAbs≤49 := by
  rw [tower_program_linear_contributions]
  exact tower_forward4_program_diagonal_bound i

/-- At wire82 the GF16 input contribution36 and affine-row contribution13 add. -/
theorem tower_forward4_compiled_program_diagonal_attained :
    (termsCompile (towerSourceProgramTerms towerForward4Blocks)).linear 82=49 := by
  rw [tower_program_linear_contributions]
  decide +kernel

end CryptoQUBO
