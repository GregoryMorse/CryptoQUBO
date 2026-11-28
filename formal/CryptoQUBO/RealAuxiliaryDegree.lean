module
public import CryptoQUBO.RealBooleanDegree
@[expose] public section
namespace CryptoQUBO
open scoped BigOperators
open Finset

def realBooleanDegreeJoin {n m : Nat}
    (x : RealBooleanDegreeAssignment n) (a : RealBooleanDegreeAssignment m)
    (i : Fin (n+m)) : Bool :=
  if h : i.val<n then x ⟨i.val,h⟩ else a ⟨i.val-n,by omega⟩

noncomputable def realAuxiliaryCoordinate {n m : Nat}
    (a : RealBooleanDegreeAssignment m) (i : Fin (n+m)) :
    MvPolynomial (Fin n) ℝ :=
  if h : i.val<n then MvPolynomial.X ⟨i.val,h⟩
  else MvPolynomial.C (realBit (a ⟨i.val-n,by omega⟩))

noncomputable def realAuxiliaryQuadratic {n m : Nat}
    (c : ℝ) (Q : Fin (n+m) → Fin (n+m) → ℝ)
    (a : RealBooleanDegreeAssignment m) : MvPolynomial (Fin n) ℝ :=
  MvPolynomial.C c+
    ∑ i : Fin (n+m), ∑ j : Fin (n+m),
      realAuxiliaryCoordinate a i * MvPolynomial.C (Q i j) *
        realAuxiliaryCoordinate a j

noncomputable def realAuxiliaryProduct {n m : Nat}
    (c : ℝ) (Q : Fin (n+m) → Fin (n+m) → ℝ) :
    MvPolynomial (Fin n) ℝ :=
  ∏ a : RealBooleanDegreeAssignment m, realAuxiliaryQuadratic c Q a

def realBooleanDegreeOr {n : Nat} (x : RealBooleanDegreeAssignment n) : Prop :=
  ∃ i, x i=true

theorem real_auxiliary_coordinate_eval {n m : Nat}
    (a : RealBooleanDegreeAssignment m) (i : Fin (n+m))
    (x : RealBooleanDegreeAssignment n) :
    MvPolynomial.eval (realBoolVector x) (realAuxiliaryCoordinate a i)=
      realBit (realBooleanDegreeJoin x a i) := by
  unfold realAuxiliaryCoordinate realBooleanDegreeJoin
  split_ifs <;> simp [realBoolVector]

theorem real_auxiliary_coordinate_degree {n m : Nat}
    (a : RealBooleanDegreeAssignment m) (i : Fin (n+m)) :
    (realAuxiliaryCoordinate (n:=n) a i).totalDegree≤1 := by
  unfold realAuxiliaryCoordinate
  split_ifs <;> simp [MvPolynomial.totalDegree_X,MvPolynomial.totalDegree_C]

theorem real_auxiliary_quadratic_eval {n m : Nat}
    (c : ℝ) (Q : Fin (n+m) → Fin (n+m) → ℝ)
    (a : RealBooleanDegreeAssignment m) (x : RealBooleanDegreeAssignment n) :
    MvPolynomial.eval (realBoolVector x) (realAuxiliaryQuadratic c Q a)=
      c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x a) := by
  unfold realAuxiliaryQuadratic
  simp only [MvPolynomial.eval_add,MvPolynomial.eval_C,MvPolynomial.eval_sum,
    MvPolynomial.eval_mul,real_auxiliary_coordinate_eval]
  rfl

theorem real_auxiliary_quadratic_degree {n m : Nat}
    (c : ℝ) (Q : Fin (n+m) → Fin (n+m) → ℝ)
    (a : RealBooleanDegreeAssignment m) :
    (realAuxiliaryQuadratic c Q a).totalDegree≤2 := by
  classical
  unfold realAuxiliaryQuadratic
  apply le_trans (MvPolynomial.totalDegree_add _ _)
  apply max_le
  · simp [MvPolynomial.totalDegree_C]
  · apply MvPolynomial.totalDegree_finsetSum_le
    intro i _
    apply MvPolynomial.totalDegree_finsetSum_le
    intro j _
    have h₁:=real_auxiliary_coordinate_degree (n:=n) a i
    have h₂:=real_auxiliary_coordinate_degree (n:=n) a j
    have h₃:=MvPolynomial.totalDegree_mul
      (realAuxiliaryCoordinate (n:=n) a i) (MvPolynomial.C (Q i j))
    have h₄:=MvPolynomial.totalDegree_mul
      (realAuxiliaryCoordinate a i * MvPolynomial.C (Q i j))
      (realAuxiliaryCoordinate a j)
    simp only [MvPolynomial.totalDegree_C] at h₃
    omega

theorem real_auxiliary_assignment_cardinality (m : Nat) :
    Fintype.card (RealBooleanDegreeAssignment m)=2^m := by
  simp [RealBooleanDegreeAssignment]

theorem real_auxiliary_product_eval {n m : Nat}
    (c : ℝ) (Q : Fin (n+m) → Fin (n+m) → ℝ)
    (x : RealBooleanDegreeAssignment n) :
    MvPolynomial.eval (realBoolVector x) (realAuxiliaryProduct c Q)=
      ∏ a : RealBooleanDegreeAssignment m,
        (c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x a)) := by
  classical
  unfold realAuxiliaryProduct
  rw [MvPolynomial.eval_prod]
  apply Finset.prod_congr rfl
  intro a _
  exact real_auxiliary_quadratic_eval c Q a x

theorem real_auxiliary_product_degree {n m : Nat}
    (c : ℝ) (Q : Fin (n+m) → Fin (n+m) → ℝ) :
    (realAuxiliaryProduct (n:=n) (m:=m) c Q).totalDegree≤2^(m+1) := by
  classical
  unfold realAuxiliaryProduct
  apply le_trans (MvPolynomial.totalDegree_finsetProd _ _)
  have h :
      (∑ a : RealBooleanDegreeAssignment m,
        (realAuxiliaryQuadratic (n:=n) c Q a).totalDegree)≤
      ∑ _a : RealBooleanDegreeAssignment m, 2 :=
    Finset.sum_le_sum (fun a _ => real_auxiliary_quadratic_degree c Q a)
  simpa [real_auxiliary_assignment_cardinality,Nat.pow_succ,Nat.mul_comm] using h

theorem real_boolean_degree_or_iff_nonzero {n : Nat}
    (x : RealBooleanDegreeAssignment n) :
    realBooleanDegreeOr x ↔ x≠(fun _ => false) := by
  constructor
  · rintro ⟨i,hi⟩ h
    have he:=congrFun h i
    simp [hi] at he
  · intro hx
    by_contra h
    apply hx
    funext i
    cases hi : x i
    · rfl
    · exact False.elim (h ⟨i,hi⟩)

theorem real_OR_arbitrary_real_auxiliary_lower_bound {n m : Nat}
    (c : ℝ) (Q : Fin (n+m) → Fin (n+m) → ℝ)
    (hencoding : ∀ x : RealBooleanDegreeAssignment n,
      (∃ a : RealBooleanDegreeAssignment m,
        c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x a)=0) ↔
      realBooleanDegreeOr x) :
    n≤2^(m+1) := by
  classical
  have hzero :
      MvPolynomial.eval (realBoolVector (fun _ : Fin n => false))
        (realAuxiliaryProduct c Q)≠0 := by
    rw [real_auxiliary_product_eval]
    apply Finset.prod_ne_zero_iff.mpr
    intro a _ ha
    obtain ⟨i,hi⟩:=(hencoding (fun _ : Fin n => false)).mp ⟨a,ha⟩
    cases hi
  have hvanish : ∀ x : RealBooleanDegreeAssignment n,
      x≠(fun _ => false) →
      MvPolynomial.eval (realBoolVector x) (realAuxiliaryProduct c Q)=0 := by
    intro x hx
    rw [real_auxiliary_product_eval]
    obtain ⟨a,ha⟩:=(hencoding x).mpr ((real_boolean_degree_or_iff_nonzero x).mpr hx)
    exact Finset.prod_eq_zero (Finset.mem_univ a) ha
  exact (real_boolean_or_polynomial_degree_lower_bound _ hzero hvanish).trans
    (real_auxiliary_product_degree c Q)

theorem real_auxiliary_product_nonnegative {n m : Nat}
    (c : ℝ) (Q : Fin (n+m) → Fin (n+m) → ℝ)
    (x : RealBooleanDegreeAssignment n)
    (hnonneg : ∀ a : RealBooleanDegreeAssignment m,
      0≤c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x a)) :
    0≤MvPolynomial.eval (realBoolVector x) (realAuxiliaryProduct c Q) := by
  classical
  rw [real_auxiliary_product_eval]
  have h : ∀ s : Finset (RealBooleanDegreeAssignment m),
      0≤∏ a ∈ s,(c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x a)) := by
    intro s
    induction s using Finset.induction_on with
    | empty => simp
    | @insert a s ha ih =>
      rw [Finset.prod_insert ha]
      exact mul_nonneg (hnonneg a) ih
  exact h Finset.univ

theorem real_auxiliary_product_positive {n m : Nat}
    (c : ℝ) (Q : Fin (n+m) → Fin (n+m) → ℝ)
    (x : RealBooleanDegreeAssignment n)
    (hpositive : ∀ a : RealBooleanDegreeAssignment m,
      0<c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x a)) :
    0<MvPolynomial.eval (realBoolVector x) (realAuxiliaryProduct c Q) := by
  classical
  rw [real_auxiliary_product_eval]
  have h : ∀ s : Finset (RealBooleanDegreeAssignment m),
      0<∏ a ∈ s,(c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x a)) := by
    intro s
    induction s using Finset.induction_on with
    | empty => simp
    | @insert a s ha ih =>
      rw [Finset.prod_insert ha]
      exact mul_pos (hpositive a) ih
  exact h Finset.univ

theorem real_XOR_arbitrary_real_auxiliary_lower_bound {n m : Nat}
    (c : ℝ) (Q : Fin (n+m) → Fin (n+m) → ℝ)
    (hnonneg : ∀ (x : RealBooleanDegreeAssignment n)
      (a : RealBooleanDegreeAssignment m),
      0≤c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x a))
    (hencoding : ∀ x : RealBooleanDegreeAssignment n,
      (∃ a : RealBooleanDegreeAssignment m,
        c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x a)=0) ↔
      realBooleanDegreeXor x) :
    n≤2^(m+1) := by
  classical
  have hpositive :
      0<MvPolynomial.eval (realBoolVector (fun _ : Fin n => false))
        (realAuxiliaryProduct c Q) := by
    apply real_auxiliary_product_positive
    intro a
    have hnonzero :
        c+realBoolMatrixEnergy Q (realBooleanDegreeJoin (fun _ : Fin n => false) a)≠0 := by
      intro ha
      exact real_boolean_degree_xor_false n ((hencoding _).mp ⟨a,ha⟩)
    exact lt_of_le_of_ne (hnonneg _ a) (Ne.symm hnonzero)
  have hvanish : ∀ x : RealBooleanDegreeAssignment n,
      realBooleanDegreeXor x →
      MvPolynomial.eval (realBoolVector x) (realAuxiliaryProduct c Q)=0 := by
    intro x hx
    rw [real_auxiliary_product_eval]
    obtain ⟨a,ha⟩:=(hencoding x).mpr hx
    exact Finset.prod_eq_zero (Finset.mem_univ a) ha
  exact (real_boolean_parity_polynomial_degree_lower_bound _
    (fun x => real_auxiliary_product_nonnegative c Q x (hnonneg x))
    hpositive hvanish).trans (real_auxiliary_product_degree c Q)

theorem real_boolean_degree_or_disjunction (n : Nat) (x : Assignment n) :
    realBooleanDegreeOr x ↔ disjunction n x=true := by
  have h : disjunction n x=true ↔ ∃ i : Fin n,x i=true := by
    induction n with
    | zero => simp [disjunction]
    | succ n ih =>
      simp only [disjunction,Bool.or_eq_true,Fin.exists_fin_succ]
      rw [ih]
  exact h.symm

theorem real_OR_arbitrary_real_auxiliary_log_lower_bound {n m : Nat}
    (c : ℝ) (Q : Fin (n+m) → Fin (n+m) → ℝ)
    (hencoding : ∀ x : Assignment n,
      (∃ a : Assignment m,
        c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x a)=0) ↔
      disjunction n x=true) :
    (n-1).log2≤m := by
  apply real_auxiliary_log_lower_of_degree_capacity
  apply real_OR_arbitrary_real_auxiliary_lower_bound c Q
  intro x
  rw [hencoding,real_boolean_degree_or_disjunction]

theorem real_XOR_arbitrary_real_auxiliary_log_lower_bound {n m : Nat}
    (c : ℝ) (Q : Fin (n+m) → Fin (n+m) → ℝ)
    (hnonneg : ∀ (x : Assignment n) (a : Assignment m),
      0≤c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x a))
    (hencoding : ∀ x : Assignment n,
      (∃ a : Assignment m,
        c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x a)=0) ↔
      parity n x=true) :
    (n-1).log2≤m := by
  apply real_auxiliary_log_lower_of_degree_capacity
  apply real_XOR_arbitrary_real_auxiliary_lower_bound c Q hnonneg
  intro x
  rw [hencoding,real_boolean_degree_xor_parity]


end CryptoQUBO
