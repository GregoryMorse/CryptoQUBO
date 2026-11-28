module
public import CryptoQUBO.XagExplicitBoundAssembly
public import CryptoQUBO.OptimizedInverse34Layout
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- Radius of a materialized parity factor on unrestricted Boolean assignments. -/
def paperXagFactorRadius {n : Nat} (f : XagMaterializedFactor n) : Nat :=
  max f.support.length (2*(2^registerWidth (f.support.length/2)-1)) +
    if f.constant then 1 else 0

theorem paper_xag_factor_radius_bound {n : Nat} (f : XagMaterializedFactor n)
    (z : Assignment n) :
    -(paperXagFactorRadius f : Int) ≤ affineEval (xagFactorAffine f) z ∧
      affineEval (xagFactorAffine f) z ≤ (paperXagFactorRadius f : Int) := by
  have hp := xag_support_population_bound f.support z
  have hq := binaryValue_bound (registerWidth (f.support.length/2)) (fun i => z (f.quotient i))
  have hq' : xagFactorQuotient f z ≤ 2^registerWidth (f.support.length/2)-1 := by
    unfold xagFactorQuotient
    omega
  have hm0 := Nat.le_max_left f.support.length (2*(2^registerWidth (f.support.length/2)-1))
  have hm1 := Nat.le_max_right f.support.length (2*(2^registerWidth (f.support.length/2)-1))
  have hp' : (xagSupportPopulation f.support z : Int) ≤
      ((max f.support.length (2*(2^registerWidth (f.support.length/2)-1)) : Nat) : Int) := by omega
  have hq'' : 2*(xagFactorQuotient f z : Int) ≤
      ((max f.support.length (2*(2^registerWidth (f.support.length/2)-1)) : Nat) : Int) := by
    have ht := Int.ofNat_le.mpr (Nat.le_trans (Nat.mul_le_mul_left 2 hq') hm1)
    simpa only [Int.natCast_mul, Int.ofNat_two] using ht
  rw [xag_factor_affine_eval]
  cases hc : f.constant <;>
    simp only [xagFactorValue,xagMaterializedValue,paperXagFactorRadius,hc,
      Bool.false_eq_true,↓reduceIte,Nat.add_zero,Int.natCast_add,Int.natCast_one] <;> omega

/-- A local gate estimate; no cache-validity assumption is used. -/
theorem paper_xag_integer_and_radius_lower (A B : Nat) (a b : Int) (out : Bool)
    (ha : -(A:Int) ≤ a ∧ a ≤ (A:Int))
    (hb : -(B:Int) ≤ b ∧ b ≤ (B:Int)) :
    -((A*B+2*A+2*B : Nat):Int) ≤ xagIntegerAndPenalty a b out := by
  have hA : 0 ≤ (A:Int) := Int.natCast_nonneg A
  have hB : 0 ≤ (B:Int) := Int.natCast_nonneg B
  have hab : -((A:Int)*(B:Int)) ≤ a*b := by
    by_cases hb0 : 0 ≤ b
    · have h1 := Int.mul_le_mul_of_nonneg_right ha.1 hb0
      have h2 := Int.mul_le_mul_of_nonpos_left (by omega : -(A:Int) ≤ 0) hb.2
      simp only [Int.neg_mul] at h1 h2
      omega
    · have hb0' : b ≤ 0 := by omega
      have h1 := Int.mul_le_mul_of_nonpos_right ha.2 hb0'
      have h2 := Int.mul_le_mul_of_nonneg_left hb.1 hA
      simp only [Int.mul_neg] at h2
      omega
  simp only [Int.natCast_add,Int.natCast_mul]
  cases out <;> simp only [xagIntegerAndPenalty,bit,Bool.false_eq_true,↓reduceIte,
    Int.mul_zero,Int.mul_one,Int.sub_zero,Int.add_zero] <;> omega

def paperXagGateRadiusBudget {n : Nat} (g : XagFactoredGate n) : Nat :=
  paperXagFactorRadius g.left*paperXagFactorRadius g.right+
    2*paperXagFactorRadius g.left+2*paperXagFactorRadius g.right

def paperXagAtomRadiusBudget {n : Nat} (gates : List (XagFactoredGate n)) : Nat :=
  (gates.map paperXagGateRadiusBudget).sum

theorem paper_xag_factored_atom_radius_lower {n : Nat}
    (gates : List (XagFactoredGate n)) (z : Assignment n) :
    -(paperXagAtomRadiusBudget gates : Int) ≤ termsEval (xagFactoredAtomTerms gates) z := by
  induction gates with
  | nil => exact Int.le_refl 0
  | cons g gs ih =>
    have hg := paper_xag_integer_and_radius_lower
      (paperXagFactorRadius g.left) (paperXagFactorRadius g.right)
      (affineEval (xagFactorAffine g.left) z) (affineEval (xagFactorAffine g.right) z)
      (z g.output) (paper_xag_factor_radius_bound g.left z) (paper_xag_factor_radius_bound g.right z)
    rw [xagFactoredAtomTerms,termsEval_append,xag_factored_gate_terms_eval]
    simp only [paperXagAtomRadiusBudget,List.map_cons,List.sum_cons,Int.natCast_add]
    change -((paperXagGateRadiusBudget g:Int)+(paperXagAtomRadiusBudget gs:Int)) ≤ _
    change -(paperXagGateRadiusBudget g:Int) ≤ _ at hg
    omega

theorem paper_inverse34_factored_radius_budget :
    paperXagAtomRadiusBudget optimizedInverse34LayoutGates=3437 := by decide +kernel

theorem paper_inverse34_factored_atom_lower (z : Assignment 141) :
    -(6520:Int) ≤ (termsCompile (xagFactoredAtomTerms optimizedInverse34LayoutGates)).eval z := by
  rw [termsCompile_correct]
  have h := paper_xag_factored_atom_radius_lower optimizedInverse34LayoutGates z
  rw [paper_inverse34_factored_radius_budget] at h
  omega

theorem paper_inverse34_direct_program_nonnegative (outputs : List (Affine 141))
    (z : Assignment 141) :
    0 ≤ (xagDirectFactoredProgramQubo optimizedInverse34LayoutGates
      optimizedInverse34LayoutCache outputs 6520).eval z :=
  xag_explicit_bound_factored_nonnegative _ _ _ _ z
    (paper_inverse34_factored_atom_lower z) optimized_inverse34_layout_source_cache_coverage

theorem paper_inverse34_direct_program_zero_iff (outputs : List (Affine 141))
    (z : Assignment 141) :
    (xagDirectFactoredProgramQubo optimizedInverse34LayoutGates
      optimizedInverse34LayoutCache outputs 6520).eval z=0 ↔
    XagFactorCacheValid optimizedInverse34LayoutCache z ∧
    (∀ g ∈ optimizedInverse34LayoutGates,
      z g.output=(xagFactorParity g.left z && xagFactorParity g.right z)) ∧
    (∀ row ∈ outputs, affineEval row z=0) :=
  xag_explicit_bound_factored_zero_iff _ _ _ _ z
    (paper_inverse34_factored_atom_lower z) optimized_inverse34_layout_source_cache_coverage

end CryptoQUBO
