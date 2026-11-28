module
public import CryptoQUBO.RealQuadraticMatrix
public import Mathlib.Algebra.MvPolynomial.Degrees
public import Mathlib.Algebra.BigOperators.Fin
public import CryptoQUBO.BooleanPopulation
@[expose] public section
namespace CryptoQUBO
open scoped BigOperators
open Finset

abbrev RealBooleanDegreeAssignment (n : Nat) := Fin n → Bool

noncomputable def realBooleanDegreeSign {n : Nat}
    (x : RealBooleanDegreeAssignment n) : ℝ :=
  ∏ i : Fin n, if x i then (-1 : ℝ) else 1

def realBooleanDegreeFlip {n : Nat} (i : Fin n)
    (x : RealBooleanDegreeAssignment n) : RealBooleanDegreeAssignment n :=
  Function.update x i (!x i)

noncomputable def realBooleanMonomial {n : Nat} (d : Fin n →₀ Nat)
    (x : RealBooleanDegreeAssignment n) : ℝ :=
  ∏ i : Fin n, realBit (x i) ^ d i

noncomputable def realBooleanAlternating {n : Nat}
    (p : MvPolynomial (Fin n) ℝ) : ℝ :=
  ∑ x : RealBooleanDegreeAssignment n,
    realBooleanDegreeSign x * MvPolynomial.eval (realBoolVector x) p

theorem real_boolean_degree_flip_involution {n : Nat} (i : Fin n)
    (x : RealBooleanDegreeAssignment n) :
    realBooleanDegreeFlip i (realBooleanDegreeFlip i x)=x := by
  funext j
  by_cases h : j=i
  · subst j
    simp [realBooleanDegreeFlip]
  · simp [realBooleanDegreeFlip,Function.update_of_ne h]

theorem real_boolean_degree_flip_ne {n : Nat} (i : Fin n)
    (x : RealBooleanDegreeAssignment n) : realBooleanDegreeFlip i x≠x := by
  intro h
  have hi:=congrFun h i
  cases hx : x i <;> simp [realBooleanDegreeFlip,hx] at hi

theorem real_boolean_degree_sign_flip {n : Nat} (i : Fin n)
    (x : RealBooleanDegreeAssignment n) :
    realBooleanDegreeSign (realBooleanDegreeFlip i x) = -realBooleanDegreeSign x := by
  classical
  unfold realBooleanDegreeSign
  rw [←Finset.mul_prod_erase Finset.univ
      (fun j : Fin n => if realBooleanDegreeFlip i x j then (-1 : ℝ) else 1)
      (Finset.mem_univ i)]
  rw [←Finset.mul_prod_erase Finset.univ
      (fun j : Fin n => if x j then (-1 : ℝ) else 1)
      (Finset.mem_univ i)]
  have he :
      (∏ j ∈ (Finset.univ : Finset (Fin n)).erase i,
        if realBooleanDegreeFlip i x j then (-1 : ℝ) else 1) =
      ∏ j ∈ (Finset.univ : Finset (Fin n)).erase i,
        if x j then (-1 : ℝ) else 1 := by
    apply Finset.prod_congr rfl
    intro j hj
    exact congrArg (fun b : Bool => if b then (-1 : ℝ) else 1)
      (Function.update_of_ne (Finset.mem_erase.mp hj).1 _ _)
  rw [he]
  cases hx : x i <;> simp [realBooleanDegreeFlip,hx]

theorem real_boolean_degree_sign_values {n : Nat}
    (x : RealBooleanDegreeAssignment n) :
    realBooleanDegreeSign x=1 ∨ realBooleanDegreeSign x= -1 := by
  classical
  have h : ∀ s : Finset (Fin n),
      (∏ i ∈ s, if x i then (-1 : ℝ) else 1)=1 ∨
      (∏ i ∈ s, if x i then (-1 : ℝ) else 1)= -1 := by
    intro s
    induction s using Finset.induction_on with
    | empty => simp
    | @insert i s hi ih =>
      rw [Finset.prod_insert hi]
      cases hx : x i <;> rcases ih with ih|ih <;> simp [ih]
  exact h Finset.univ

theorem real_boolean_degree_sign_false (n : Nat) :
    realBooleanDegreeSign (fun _ : Fin n => false)=1 := by
  simp [realBooleanDegreeSign]

theorem real_boolean_monomial_flip {n : Nat} (d : Fin n →₀ Nat)
    (i : Fin n) (hi : d i=0) (x : RealBooleanDegreeAssignment n) :
    realBooleanMonomial d (realBooleanDegreeFlip i x)=realBooleanMonomial d x := by
  classical
  unfold realBooleanMonomial
  apply Finset.prod_congr rfl
  intro j _
  by_cases h : j=i
  · subst j
    simp [hi]
  · simp [realBooleanDegreeFlip,Function.update_of_ne h]

theorem real_boolean_monomial_alternating_zero {n : Nat}
    (d : Fin n →₀ Nat) (c : ℝ) (i : Fin n) (hi : d i=0) :
    (∑ x : RealBooleanDegreeAssignment n,
      realBooleanDegreeSign x * (c*realBooleanMonomial d x))=0 := by
  classical
  apply Finset.sum_involution
    (fun x (_ : x ∈ (Finset.univ : Finset (RealBooleanDegreeAssignment n))) =>
      realBooleanDegreeFlip i x)
  · intro x _
    rw [real_boolean_degree_sign_flip,real_boolean_monomial_flip d i hi]
    rw [neg_mul,add_neg_cancel]
  · intro x _ _
    exact real_boolean_degree_flip_ne i x
  · intro x _
    exact Finset.mem_univ _
  · intro x _
    exact real_boolean_degree_flip_involution i x

theorem real_boolean_polynomial_alternating_zero {n : Nat}
    (p : MvPolynomial (Fin n) ℝ) (hdegree : p.totalDegree<n) :
    realBooleanAlternating p=0 := by
  classical
  unfold realBooleanAlternating
  simp_rw [MvPolynomial.eval_eq',Finset.mul_sum]
  rw [Finset.sum_comm]
  apply Finset.sum_eq_zero
  intro d hd
  obtain ⟨i,hi⟩:=MvPolynomial.exists_degree_lt p 1 (by simpa using hdegree) hd
  have hi0 : d i=0 := by omega
  simpa [realBooleanMonomial,realBoolVector] using
    real_boolean_monomial_alternating_zero d (p.coeff d) i hi0

theorem real_boolean_or_polynomial_degree_lower_bound {n : Nat}
    (p : MvPolynomial (Fin n) ℝ)
    (hzero : MvPolynomial.eval (realBoolVector (fun _ : Fin n => false)) p≠0)
    (hvanish : ∀ x : RealBooleanDegreeAssignment n,
      x≠(fun _ => false) → MvPolynomial.eval (realBoolVector x) p=0) :
    n≤p.totalDegree := by
  classical
  by_contra h
  have hdegree : p.totalDegree<n := Nat.lt_of_not_ge h
  have hcancel:=real_boolean_polynomial_alternating_zero p hdegree
  have heq : realBooleanAlternating p=
      MvPolynomial.eval (realBoolVector (fun _ : Fin n => false)) p := by
    unfold realBooleanAlternating
    rw [Finset.sum_eq_single (fun _ : Fin n => false)]
    · rw [real_boolean_degree_sign_false,one_mul]
    · intro x _ hx
      rw [hvanish x hx,mul_zero]
    · simp
  exact hzero (heq.symm.trans hcancel)

noncomputable def realBooleanDegreeCount {n : Nat}
    (x : RealBooleanDegreeAssignment n) : Nat :=
  ∑ i : Fin n, if x i then 1 else 0

def realBooleanDegreeXor {n : Nat} (x : RealBooleanDegreeAssignment n) : Prop :=
  realBooleanDegreeCount x % 2=1

theorem real_boolean_degree_sign_count {n : Nat}
    (x : RealBooleanDegreeAssignment n) :
    realBooleanDegreeSign x=(-1 : ℝ)^realBooleanDegreeCount x := by
  classical
  unfold realBooleanDegreeSign realBooleanDegreeCount
  rw [←Finset.prod_pow_eq_pow_sum]
  apply Finset.prod_congr rfl
  intro i _
  cases hx : x i <;> simp

theorem real_boolean_degree_sign_xor {n : Nat}
    (x : RealBooleanDegreeAssignment n) :
    realBooleanDegreeSign x= -1 ↔ realBooleanDegreeXor x := by
  rw [real_boolean_degree_sign_count,neg_one_pow_eq_pow_mod_two]
  have hlt : realBooleanDegreeCount x % 2<2 := Nat.mod_lt _ (by decide)
  have hcases : realBooleanDegreeCount x % 2=0 ∨ realBooleanDegreeCount x % 2=1 := by
    omega
  rcases hcases with h|h
  · norm_num [realBooleanDegreeXor,h]
    exact (ne_of_lt (lt_trans (neg_neg_of_pos (zero_lt_one : (0 : ℝ)<1)) zero_lt_one)).symm
  · simp [realBooleanDegreeXor,h]

theorem real_boolean_degree_xor_false (n : Nat) :
    ¬realBooleanDegreeXor (fun _ : Fin n => false) := by
  simp [realBooleanDegreeXor,realBooleanDegreeCount]

theorem real_boolean_parity_polynomial_degree_lower_bound {n : Nat}
    (p : MvPolynomial (Fin n) ℝ)
    (hnonneg : ∀ x : RealBooleanDegreeAssignment n,
      0≤MvPolynomial.eval (realBoolVector x) p)
    (hpositive : 0<MvPolynomial.eval (realBoolVector (fun _ : Fin n => false)) p)
    (hvanish : ∀ x : RealBooleanDegreeAssignment n,
      realBooleanDegreeXor x → MvPolynomial.eval (realBoolVector x) p=0) :
    n≤p.totalDegree := by
  classical
  have hweighted : ∀ x ∈ (Finset.univ : Finset (RealBooleanDegreeAssignment n)),
      0≤realBooleanDegreeSign x*MvPolynomial.eval (realBoolVector x) p := by
    intro x _
    rcases real_boolean_degree_sign_values x with hx|hx
    · rw [hx,one_mul]
      exact hnonneg x
    · rw [hvanish x ((real_boolean_degree_sign_xor x).mp hx),mul_zero]
  have hpositive_sum : 0<realBooleanAlternating p := by
    apply (Finset.sum_pos_iff_of_nonneg hweighted).mpr
    refine ⟨(fun _ : Fin n => false),Finset.mem_univ _,?_⟩
    rw [real_boolean_degree_sign_false,one_mul]
    exact hpositive
  by_contra h
  have hdegree : p.totalDegree<n := Nat.lt_of_not_ge h
  rw [real_boolean_polynomial_alternating_zero p hdegree] at hpositive_sum
  exact (lt_irrefl (0 : ℝ)) hpositive_sum


theorem real_boolean_degree_count_population (n : Nat) (x : Assignment n) :
    realBooleanDegreeCount x=population n x := by
  rw [population_sum,List.sum_ofFn]
  simp [realBooleanDegreeCount,natBit]

theorem real_boolean_degree_xor_parity (n : Nat) (x : Assignment n) :
    realBooleanDegreeXor x ↔ parity n x=true := by
  unfold realBooleanDegreeXor
  rw [real_boolean_degree_count_population,population_mod_two]
  cases hx : parity n x <;> simp [natBit]

theorem real_auxiliary_log_lower_of_degree_capacity (n m : Nat)
    (hcapacity : n≤2^(m+1)) : (n-1).log2≤m := by
  have hwidth:=ceilLog2_least n (m+1) hcapacity
  by_cases h : n-1=0
  · simp [h]
  · simp only [ceilLog2,registerWidth,h,↓reduceIte] at hwidth
    omega


end CryptoQUBO
