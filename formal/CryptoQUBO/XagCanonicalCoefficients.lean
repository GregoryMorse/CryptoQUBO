module
public import CryptoQUBO.XagAffineAssembly
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

theorem xag_terms_eval_flatten {n : Nat} (rows : List (List (QTerm n)))
    (x : Assignment n) :
    termsEval rows.flatten x=(rows.map (fun row => termsEval row x)).sum := by
  induction rows with
  | nil => rfl
  | cons row rows ih =>
    change termsEval (row++rows.flatten) x=_
    rw [termsEval_append,ih]
    rfl

def xagCanonicalPairTerms {n : Nat} (q : Quadratic n) : List (QTerm n) :=
  (List.ofFn fun i => List.ofFn fun j =>
    QTerm.product (if i.val<j.val then q.pair i j else 0) i j).flatten

def xagCanonicalTerms {n : Nat} (q : Quadratic n) : List (QTerm n) :=
  [.constant q.constant] ++ (List.ofFn fun i => QTerm.linear (q.linear i) i) ++
    xagCanonicalPairTerms q

def xagCanonicalCoefficientBound {n : Nat} (q : Quadratic n) : Nat :=
  q.constant.natAbs+(List.ofFn fun i => (q.linear i).natAbs).sum+
    (List.ofFn fun i => (List.ofFn fun j =>
      if i.val<j.val then (q.pair i j).natAbs else 0).sum).sum

theorem xag_canonical_pair_terms_eval {n : Nat} (q : Quadratic n)
    (x : Assignment n) :
    termsEval (xagCanonicalPairTerms q) x=
      (List.ofFn fun i => (List.ofFn fun j =>
        if i.val<j.val then q.pair i j*bit (x i)*bit (x j) else 0).sum).sum := by
  have ht (i j : Fin n) :
      termEval x (QTerm.product (if i.val<j.val then q.pair i j else 0) i j)=
        if i.val<j.val then q.pair i j*bit (x i)*bit (x j) else 0 := by
    by_cases h : i.val<j.val <;> simp [termEval,h]
  rw [xagCanonicalPairTerms,xag_terms_eval_flatten]
  simp only [List.map_ofFn,termsEval,Function.comp_def,ht]

theorem xag_canonical_terms_eval {n : Nat} (q : Quadratic n)
    (x : Assignment n) : termsEval (xagCanonicalTerms q) x=q.eval x := by
  rw [xagCanonicalTerms,termsEval_append,termsEval_append,xag_canonical_pair_terms_eval]
  simp only [termsEval,List.map_cons,List.map_nil,List.sum_cons,List.sum_nil,
    List.map_ofFn,Function.comp_def,termEval,Int.add_zero,Quadratic.eval]

theorem xag_terms_bound_flatten {n : Nat} (rows : List (List (QTerm n))) :
    xagTermsAbsoluteBound rows.flatten=(rows.map xagTermsAbsoluteBound).sum := by
  induction rows with
  | nil => rfl
  | cons row rows ih =>
    change xagTermsAbsoluteBound (row++rows.flatten)=_
    simp only [xagTermsAbsoluteBound,List.map_append,List.sum_append,
      List.map_cons,List.sum_cons] at ih ⊢
    rw [ih]

theorem xag_canonical_terms_bound {n : Nat} (q : Quadratic n) :
    xagTermsAbsoluteBound (xagCanonicalTerms q)=xagCanonicalCoefficientBound q := by
  have ha (a b : List (QTerm n)) :
      xagTermsAbsoluteBound (a++b)=xagTermsAbsoluteBound a+xagTermsAbsoluteBound b := by
    simp only [xagTermsAbsoluteBound,List.map_append,List.sum_append]
  have hp (i j : Fin n) :
      (if i.val<j.val then q.pair i j else 0).natAbs=
        if i.val<j.val then (q.pair i j).natAbs else 0 := by
    by_cases h : i.val<j.val <;> simp [h]
  rw [xagCanonicalTerms,ha,ha,xagCanonicalPairTerms,xag_terms_bound_flatten]
  simp only [xagTermsAbsoluteBound,List.map_cons,List.map_nil,List.sum_cons,
    List.sum_nil,List.map_ofFn,Function.comp_def,xagTermAbsoluteBound,
    Nat.add_zero,hp,xagCanonicalCoefficientBound]

theorem xag_canonical_coefficient_lower_bound {n : Nat} (q : Quadratic n)
    (x : Assignment n) : -(xagCanonicalCoefficientBound q : Int) ≤ q.eval x := by
  have h := xag_terms_absolute_lower_bound (xagCanonicalTerms q) x
  rw [xag_canonical_terms_bound,xag_canonical_terms_eval] at h
  exact h

theorem xag_canonical_terms_recompile_eval {n : Nat} (q : Quadratic n)
    (x : Assignment n) : (termsCompile (xagCanonicalTerms q)).eval x=q.eval x := by
  rw [termsCompile_correct,xag_canonical_terms_eval]

def xagCanonicalAffineAssemblyQubo {n : Nat} (q : Quadratic n)
    (ranges outputs : List (Affine n)) : Quadratic n :=
  xagAffineAssemblyQubo (xagCanonicalTerms q) ranges outputs

theorem xag_canonical_assembly_eval {n : Nat} (q : Quadratic n)
    (ranges outputs : List (Affine n)) (x : Assignment n) :
    (xagCanonicalAffineAssemblyQubo q ranges outputs).eval x=
      q.eval x+termsEval (xagSquareRowsTerms outputs) x+
        xagDominanceWeight (xagCanonicalCoefficientBound q)*
          xagRangeGuard (ranges.map (fun row => affineEval row x)) := by
  rw [xagCanonicalAffineAssemblyQubo,xag_affine_assembly_qubo_eval,
    xag_canonical_terms_eval,xag_canonical_terms_bound]

theorem xag_canonical_assembly_nonnegative {n : Nat} (q : Quadratic n)
    (ranges outputs : List (Affine n)) (x : Assignment n)
    (hgood : (∀ row ∈ ranges, affineEval row x=0 ∨ affineEval row x=1) →
      0 ≤ q.eval x) :
    0 ≤ (xagCanonicalAffineAssemblyQubo q ranges outputs).eval x := by
  apply xag_affine_assembly_qubo_nonnegative
  simpa only [xag_canonical_terms_eval] using hgood

theorem xag_canonical_assembly_zero_iff {n : Nat} (q : Quadratic n)
    (ranges outputs : List (Affine n)) (x : Assignment n)
    (hgood : (∀ row ∈ ranges, affineEval row x=0 ∨ affineEval row x=1) →
      0 ≤ q.eval x) :
    (xagCanonicalAffineAssemblyQubo q ranges outputs).eval x=0 ↔
      (∀ row ∈ ranges, affineEval row x=0 ∨ affineEval row x=1) ∧
      q.eval x=0 ∧ (∀ row ∈ outputs, affineEval row x=0) := by
  have h := xag_affine_assembly_qubo_zero_iff (xagCanonicalTerms q)
    ranges outputs x (by simpa only [xag_canonical_terms_eval] using hgood)
  simpa only [xagCanonicalAffineAssemblyQubo,xag_canonical_terms_eval] using h

end CryptoQUBO
