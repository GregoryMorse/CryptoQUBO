module
public import CryptoQUBO.XagFactoredProgram
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

-- Keep the atom's sparse quadratic coefficients; check the chosen bound separately.
def xagDirectAssemblyQubo {n : Nat} (q : Quadratic n)
    (ranges outputs : List (Affine n)) (bound : Nat) : Quadratic n :=
  quadAdd q (termsCompile (xagSquareRowsTerms outputs ++
    scaleTerms (xagDominanceWeight bound) (xagAffineRangesTerms ranges)))

theorem xag_direct_assembly_eval {n : Nat} (q : Quadratic n)
    (ranges outputs : List (Affine n)) (bound : Nat) (z : Assignment n) :
    (xagDirectAssemblyQubo q ranges outputs bound).eval z=
      q.eval z+termsEval (xagSquareRowsTerms outputs) z+
        xagDominanceWeight bound*xagRangeGuard (ranges.map (fun row => affineEval row z)) := by
  rw [xagDirectAssemblyQubo,quadAdd_eval,termsCompile_correct,termsEval_append,
    scale_terms_eval,xag_affine_ranges_terms_eval]
  omega

theorem xag_direct_canonical_assembly_eval {n : Nat} (q : Quadratic n)
    (ranges outputs : List (Affine n)) (bound : Nat) (z : Assignment n)
    (hbound : bound=xagCanonicalCoefficientBound q) :
    (xagDirectAssemblyQubo q ranges outputs bound).eval z=
      (xagCanonicalAffineAssemblyQubo q ranges outputs).eval z := by
  rw [xag_direct_assembly_eval,xag_canonical_assembly_eval,hbound]

theorem xag_direct_assembly_nonnegative {n : Nat} (q : Quadratic n)
    (ranges outputs : List (Affine n)) (bound : Nat) (z : Assignment n)
    (hbound : bound=xagCanonicalCoefficientBound q)
    (hgood : (∀ row ∈ ranges, affineEval row z=0 ∨ affineEval row z=1) → 0 ≤ q.eval z) :
    0 ≤ (xagDirectAssemblyQubo q ranges outputs bound).eval z := by
  rw [xag_direct_canonical_assembly_eval q ranges outputs bound z hbound]
  exact xag_canonical_assembly_nonnegative q ranges outputs z hgood

theorem xag_direct_assembly_zero_iff {n : Nat} (q : Quadratic n)
    (ranges outputs : List (Affine n)) (bound : Nat) (z : Assignment n)
    (hbound : bound=xagCanonicalCoefficientBound q)
    (hgood : (∀ row ∈ ranges, affineEval row z=0 ∨ affineEval row z=1) → 0 ≤ q.eval z) :
    (xagDirectAssemblyQubo q ranges outputs bound).eval z=0 ↔
      (∀ row ∈ ranges, affineEval row z=0 ∨ affineEval row z=1) ∧
      q.eval z=0 ∧ (∀ row ∈ outputs, affineEval row z=0) := by
  rw [xag_direct_canonical_assembly_eval q ranges outputs bound z hbound]
  exact xag_canonical_assembly_zero_iff q ranges outputs z hgood

def xagDirectFactoredProgramQubo {n : Nat} (gates : List (XagFactoredGate n))
    (cache : List (XagMaterializedFactor n)) (outputs : List (Affine n))
    (bound : Nat) : Quadratic n :=
  xagDirectAssemblyQubo (termsCompile (xagFactoredAtomTerms gates))
    (cache.map xagFactorAffine) outputs bound

theorem xag_direct_factored_program_eval {n : Nat}
    (gates : List (XagFactoredGate n)) (cache : List (XagMaterializedFactor n))
    (outputs : List (Affine n)) (bound : Nat) (z : Assignment n)
    (hbound : bound=xagCanonicalCoefficientBound (termsCompile (xagFactoredAtomTerms gates))) :
    (xagDirectFactoredProgramQubo gates cache outputs bound).eval z=
      (xagFactoredProgramQubo gates cache outputs).eval z := by
  exact xag_direct_canonical_assembly_eval _ _ _ _ _ hbound

theorem xag_direct_factored_program_nonnegative {n : Nat}
    (gates : List (XagFactoredGate n)) (cache : List (XagMaterializedFactor n))
    (outputs : List (Affine n)) (bound : Nat) (z : Assignment n)
    (hbound : bound=xagCanonicalCoefficientBound (termsCompile (xagFactoredAtomTerms gates)))
    (hcover : XagFactoredGatesCovered cache gates) :
    0 ≤ (xagDirectFactoredProgramQubo gates cache outputs bound).eval z := by
  rw [xag_direct_factored_program_eval gates cache outputs bound z hbound]
  exact xag_factored_program_nonnegative gates cache outputs z hcover

theorem xag_direct_factored_program_zero_iff {n : Nat}
    (gates : List (XagFactoredGate n)) (cache : List (XagMaterializedFactor n))
    (outputs : List (Affine n)) (bound : Nat) (z : Assignment n)
    (hbound : bound=xagCanonicalCoefficientBound (termsCompile (xagFactoredAtomTerms gates)))
    (hcover : XagFactoredGatesCovered cache gates) :
    (xagDirectFactoredProgramQubo gates cache outputs bound).eval z=0 ↔
      XagFactorCacheValid cache z ∧
      (∀ g ∈ gates, z g.output=(xagFactorParity g.left z && xagFactorParity g.right z)) ∧
      (∀ row ∈ outputs, affineEval row z=0) := by
  rw [xag_direct_factored_program_eval gates cache outputs bound z hbound]
  exact xag_factored_program_zero_iff gates cache outputs z hcover

theorem xag_quadratic_coefficients_eval_extensional {n : Nat} (q p : Quadratic n)
    (hconstant : q.constant=p.constant) (hlinear : ∀ i, q.linear i=p.linear i)
    (hpair : ∀ i j, i.val<j.val → q.pair i j=p.pair i j) (z : Assignment n) :
    q.eval z=p.eval z := by
  have hl : q.linear=p.linear := funext hlinear
  have hp (i j : Fin n) :
      (if i.val<j.val then q.pair i j*bit (z i)*bit (z j) else 0)=
      (if i.val<j.val then p.pair i j*bit (z i)*bit (z j) else 0) := by
    by_cases hij : i.val<j.val
    · simp only [hij,↓reduceIte,hpair i j hij]
    · simp only [hij,↓reduceIte]
  unfold Quadratic.eval
  rw [hconstant,hl]
  congr 1
  exact sumFn_congr n _ _ (fun i => sumFn_congr n _ _ (hp i))

end CryptoQUBO
