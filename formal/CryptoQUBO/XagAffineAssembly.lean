module
public import CryptoQUBO.XagDominance
public import CryptoQUBO.AffineProduct
public import CryptoQUBO.QuadraticTransport
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def xagSquareTerms {n : Nat} (row : Affine n) : List (QTerm n) :=
  affineProduct row row

theorem xag_square_terms_eval {n : Nat} (row : Affine n) (x : Assignment n) :
    termsEval (xagSquareTerms row) x=(affineEval row x)^2 := by
  rw [xagSquareTerms,affineProduct_eval]
  simp only [Int.pow_succ,Int.pow_zero,Int.one_mul]

def xagSquareRowsTerms {n : Nat} : List (Affine n) → List (QTerm n)
  | [] => []
  | row::rows => xagSquareTerms row ++ xagSquareRowsTerms rows

theorem xag_square_rows_terms_eval {n : Nat} (rows : List (Affine n))
    (x : Assignment n) :
    termsEval (xagSquareRowsTerms rows) x=
      (rows.map (fun row => (affineEval row x)^2)).sum := by
  induction rows with
  | nil => rfl
  | cons row rows ih =>
    rw [xagSquareRowsTerms,termsEval_append,xag_square_terms_eval,ih]
    rfl

theorem xag_square_rows_nonnegative {n : Nat} (rows : List (Affine n))
    (x : Assignment n) : 0 ≤ termsEval (xagSquareRowsTerms rows) x := by
  induction rows with
  | nil => exact Int.le_refl 0
  | cons row rows ih =>
    rw [xagSquareRowsTerms,termsEval_append,xag_square_terms_eval]
    have hs := Int.sq_nonneg (affineEval row x)
    omega

theorem xag_square_rows_zero_iff {n : Nat} (rows : List (Affine n))
    (x : Assignment n) :
    termsEval (xagSquareRowsTerms rows) x=0 ↔ ∀ row ∈ rows, affineEval row x=0 := by
  induction rows with
  | nil => simp [xagSquareRowsTerms,termsEval]
  | cons row rows ih =>
    rw [xagSquareRowsTerms,termsEval_append,xag_square_terms_eval,List.forall_mem_cons]
    have hn := xag_square_rows_nonnegative rows x
    have hs := Int.sq_nonneg (affineEval row x)
    have hz : (affineEval row x)^2=0 ↔ affineEval row x=0 := by
      simpa [squarePenalty] using squarePenalty_zero_iff (affineEval row x) 0
    constructor
    · intro h
      exact ⟨hz.mp (by omega),ih.mp (by omega)⟩
    · rintro ⟨hr,ht⟩
      rw [hz.mpr hr,ih.mpr ht]
      rfl

def xagAffineRangeTerms {n : Nat} (row : Affine n) : List (QTerm n) :=
  affineProduct row row ++ affineProduct (affineScale (-1) row) [.constant 1]

theorem xag_affine_range_terms_eval {n : Nat} (row : Affine n)
    (x : Assignment n) :
    termsEval (xagAffineRangeTerms row) x=adjacentPenalty (affineEval row x) 0 := by
  rw [xagAffineRangeTerms,termsEval_append,affineProduct_eval,affineProduct_eval,
    affineScale_eval]
  simp only [affineEval,linearTermEval,List.map_cons,List.map_nil,List.sum_cons,
    List.sum_nil,Int.add_zero,Int.mul_one,Int.neg_mul,Int.one_mul,
    adjacentPenalty,Int.sub_zero,Int.mul_sub]
  omega

def xagAffineRangesTerms {n : Nat} : List (Affine n) → List (QTerm n)
  | [] => []
  | row::rows => xagAffineRangeTerms row ++ xagAffineRangesTerms rows

theorem xag_affine_ranges_terms_eval {n : Nat} (rows : List (Affine n))
    (x : Assignment n) :
    termsEval (xagAffineRangesTerms rows) x=
      xagRangeGuard (rows.map (fun row => affineEval row x)) := by
  induction rows with
  | nil => rfl
  | cons row rows ih =>
    rw [xagAffineRangesTerms,termsEval_append,xag_affine_range_terms_eval,ih]
    rfl

def xagAffineAssemblyTerms {n : Nat} (atom : List (QTerm n))
    (ranges outputs : List (Affine n)) : List (QTerm n) :=
  atom ++ xagSquareRowsTerms outputs ++
    scaleTerms (xagDominanceWeight (xagTermsAbsoluteBound atom)) (xagAffineRangesTerms ranges)

def xagAffineAssemblyQubo {n : Nat} (atom : List (QTerm n))
    (ranges outputs : List (Affine n)) : Quadratic n :=
  termsCompile (xagAffineAssemblyTerms atom ranges outputs)

theorem xag_affine_assembly_terms_eval {n : Nat} (atom : List (QTerm n))
    (ranges outputs : List (Affine n)) (x : Assignment n) :
    termsEval (xagAffineAssemblyTerms atom ranges outputs) x =
      termsEval atom x + termsEval (xagSquareRowsTerms outputs) x +
        xagDominanceWeight (xagTermsAbsoluteBound atom)*
          xagRangeGuard (ranges.map (fun row => affineEval row x)) := by
  rw [xagAffineAssemblyTerms,termsEval_append,termsEval_append,scale_terms_eval,
    xag_affine_ranges_terms_eval]

theorem xag_affine_assembly_qubo_eval {n : Nat} (atom : List (QTerm n))
    (ranges outputs : List (Affine n)) (x : Assignment n) :
    (xagAffineAssemblyQubo atom ranges outputs).eval x =
      termsEval atom x + termsEval (xagSquareRowsTerms outputs) x +
        xagDominanceWeight (xagTermsAbsoluteBound atom)*
          xagRangeGuard (ranges.map (fun row => affineEval row x)) := by
  rw [xagAffineAssemblyQubo,termsCompile_correct,xag_affine_assembly_terms_eval]

theorem xag_affine_assembly_qubo_nonnegative {n : Nat} (atom : List (QTerm n))
    (ranges outputs : List (Affine n)) (x : Assignment n)
    (hgood : (∀ row ∈ ranges, affineEval row x=0 ∨ affineEval row x=1) →
      0 ≤ termsEval atom x) :
    0 ≤ (xagAffineAssemblyQubo atom ranges outputs).eval x := by
  rw [xag_affine_assembly_qubo_eval]
  apply xag_dominance_nonnegative (xagTermsAbsoluteBound atom) _ _ _
    (xag_terms_absolute_lower_bound atom x) (xag_square_rows_nonnegative outputs x)
    (xag_range_guard_gap _)
  intro hz
  apply hgood
  have hr := (xag_range_guard_zero_iff _).mp hz
  intro row hrow
  exact hr (affineEval row x) (List.mem_map.mpr ⟨row,hrow,rfl⟩)

theorem xag_affine_assembly_qubo_zero_iff {n : Nat} (atom : List (QTerm n))
    (ranges outputs : List (Affine n)) (x : Assignment n)
    (hgood : (∀ row ∈ ranges, affineEval row x=0 ∨ affineEval row x=1) →
      0 ≤ termsEval atom x) :
    (xagAffineAssemblyQubo atom ranges outputs).eval x=0 ↔
      (∀ row ∈ ranges, affineEval row x=0 ∨ affineEval row x=1) ∧
      termsEval atom x=0 ∧ (∀ row ∈ outputs, affineEval row x=0) := by
  have hg : xagRangeGuard (ranges.map (fun row => affineEval row x))=0 →
      0 ≤ termsEval atom x := by
    intro hz
    apply hgood
    have hr := (xag_range_guard_zero_iff _).mp hz
    intro row hrow
    exact hr (affineEval row x) (List.mem_map.mpr ⟨row,hrow,rfl⟩)
  rw [xag_affine_assembly_qubo_eval,xag_dominance_zero_iff
    (xagTermsAbsoluteBound atom) _ _ _ (xag_terms_absolute_lower_bound atom x)
    (xag_square_rows_nonnegative outputs x) (xag_range_guard_gap _) hg,
    xag_range_guard_zero_iff,xag_square_rows_zero_iff]
  simp only [List.forall_mem_map]

end CryptoQUBO
