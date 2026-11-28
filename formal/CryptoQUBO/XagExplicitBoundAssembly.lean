module
public import CryptoQUBO.XagDirectAssembly
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

theorem xag_explicit_bound_assembly_nonnegative {n : Nat} (q : Quadratic n)
    (ranges outputs : List (Affine n)) (bound : Nat) (z : Assignment n)
    (hbound : -(bound : Int) ≤ q.eval z)
    (hgood : (∀ row ∈ ranges, affineEval row z=0 ∨ affineEval row z=1) → 0 ≤ q.eval z) :
    0 ≤ (xagDirectAssemblyQubo q ranges outputs bound).eval z := by
  rw [xag_direct_assembly_eval]
  apply xag_dominance_nonnegative bound _ _ _ hbound
    (xag_square_rows_nonnegative outputs z) (xag_range_guard_gap _)
  intro hz
  apply hgood
  have hr := (xag_range_guard_zero_iff _).mp hz
  intro row hrow
  exact hr (affineEval row z) (List.mem_map.mpr ⟨row,hrow,rfl⟩)

theorem xag_explicit_bound_assembly_zero_iff {n : Nat} (q : Quadratic n)
    (ranges outputs : List (Affine n)) (bound : Nat) (z : Assignment n)
    (hbound : -(bound : Int) ≤ q.eval z)
    (hgood : (∀ row ∈ ranges, affineEval row z=0 ∨ affineEval row z=1) → 0 ≤ q.eval z) :
    (xagDirectAssemblyQubo q ranges outputs bound).eval z=0 ↔
      (∀ row ∈ ranges, affineEval row z=0 ∨ affineEval row z=1) ∧
      q.eval z=0 ∧ (∀ row ∈ outputs, affineEval row z=0) := by
  have hg : xagRangeGuard (ranges.map (fun row => affineEval row z))=0 → 0 ≤ q.eval z := by
    intro hz
    apply hgood
    have hr := (xag_range_guard_zero_iff _).mp hz
    intro row hrow
    exact hr (affineEval row z) (List.mem_map.mpr ⟨row,hrow,rfl⟩)
  rw [xag_direct_assembly_eval,xag_dominance_zero_iff bound _ _ _ hbound
    (xag_square_rows_nonnegative outputs z) (xag_range_guard_gap _) hg,
    xag_range_guard_zero_iff,xag_square_rows_zero_iff]
  simp only [List.forall_mem_map]

theorem xag_explicit_bound_factored_nonnegative {n : Nat}
    (gates : List (XagFactoredGate n)) (cache : List (XagMaterializedFactor n))
    (outputs : List (Affine n)) (bound : Nat) (z : Assignment n)
    (hbound : -(bound : Int) ≤ (termsCompile (xagFactoredAtomTerms gates)).eval z)
    (hcover : XagFactoredGatesCovered cache gates) :
    0 ≤ (xagDirectFactoredProgramQubo gates cache outputs bound).eval z := by
  apply xag_explicit_bound_assembly_nonnegative _ _ _ _ _ hbound
  intro hc
  rw [termsCompile_correct]
  exact xag_factored_atom_nonnegative cache gates z hcover
    (by simpa only [XagFactorCacheValid,List.forall_mem_map] using hc)

theorem xag_explicit_bound_factored_zero_iff {n : Nat}
    (gates : List (XagFactoredGate n)) (cache : List (XagMaterializedFactor n))
    (outputs : List (Affine n)) (bound : Nat) (z : Assignment n)
    (hbound : -(bound : Int) ≤ (termsCompile (xagFactoredAtomTerms gates)).eval z)
    (hcover : XagFactoredGatesCovered cache gates) :
    (xagDirectFactoredProgramQubo gates cache outputs bound).eval z=0 ↔
      XagFactorCacheValid cache z ∧
      (∀ g ∈ gates, z g.output=(xagFactorParity g.left z && xagFactorParity g.right z)) ∧
      (∀ row ∈ outputs, affineEval row z=0) := by
  have hgood : (∀ row ∈ cache.map xagFactorAffine, affineEval row z=0 ∨ affineEval row z=1) →
      0 ≤ (termsCompile (xagFactoredAtomTerms gates)).eval z := by
    intro hc
    rw [termsCompile_correct]
    exact xag_factored_atom_nonnegative cache gates z hcover
      (by simpa only [XagFactorCacheValid,List.forall_mem_map] using hc)
  rw [xagDirectFactoredProgramQubo,xag_explicit_bound_assembly_zero_iff _ _ _ _ _ hbound hgood,
    termsCompile_correct]
  simp only [List.forall_mem_map]
  change (XagFactorCacheValid cache z ∧ termsEval (xagFactoredAtomTerms gates) z=0 ∧
    (∀ row ∈ outputs, affineEval row z=0)) ↔ _
  constructor
  · rintro ⟨hc,ha,ho⟩
    exact ⟨hc,(xag_factored_atom_zero_iff cache gates z hcover hc).mp ha,ho⟩
  · rintro ⟨hc,ha,ho⟩
    exact ⟨hc,(xag_factored_atom_zero_iff cache gates z hcover hc).mpr ha,ho⟩

end CryptoQUBO
