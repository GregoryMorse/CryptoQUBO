module
public import Mathlib.Basic.Real.Basic
public import Mathlib.Algebra.BigOperators.Ring.Finset
public import Mathlib.Algebra.Order.BigOperators.Group.Finset
public import Mathlib.Data.Fintype.Lattice
public import Mathlib.Data.Fintype.Pi
public import Mathlib.Tactic.Ring
@[expose] public section
namespace CryptoQUBO
open scoped BigOperators
open Finset

def realBit (b : Bool) : ℝ := if b then 1 else 0

def realBoolVector {n : Nat} (x : Fin n → Bool) : Fin n → ℝ :=
  fun i => realBit (x i)

def realBinaryVector {n : Nat} (x : Fin n → ℝ) : Prop :=
  ∀ i, x i=0 ∨ x i=1

noncomputable def realBoolDecode {n : Nat} (x : Fin n → ℝ) : Fin n → Bool := by
  classical
  exact fun i => decide (x i=1)

noncomputable def realQuadraticMatrix {n : Nat}
    (Q : Fin n → Fin n → ℝ) (x : Fin n → ℝ) : ℝ :=
  ∑ i, ∑ j, x i * Q i j * x j

noncomputable def realBoolMatrixEnergy {n : Nat}
    (Q : Fin n → Fin n → ℝ) (x : Fin n → Bool) : ℝ :=
  realQuadraticMatrix Q (realBoolVector x)

def realMatrixMinimizes {n : Nat} (Q : Fin n → Fin n → ℝ)
    (x : Fin n → ℝ) : Prop :=
  realBinaryVector x ∧
    ∀ y, realBinaryVector y → realQuadraticMatrix Q x ≤ realQuadraticMatrix Q y

theorem real_bit_false : realBit false=0 := rfl

theorem real_bit_true : realBit true=1 := rfl

theorem real_bit_binary (b : Bool) : realBit b=0 ∨ realBit b=1 := by
  cases b <;> simp [realBit]

theorem real_bit_square (b : Bool) : realBit b * realBit b=realBit b := by
  cases b <;> simp [realBit]

theorem real_bool_vector_binary {n : Nat} (x : Fin n → Bool) :
    realBinaryVector (realBoolVector x) := fun i => real_bit_binary (x i)

theorem real_bool_decode_encode {n : Nat} (x : Fin n → Bool) :
    realBoolDecode (realBoolVector x)=x := by
  funext i
  cases h : x i <;> simp [realBoolDecode,realBoolVector,realBit,h]

theorem real_bool_encode_decode {n : Nat} (x : Fin n → ℝ)
    (hx : realBinaryVector x) : realBoolVector (realBoolDecode x)=x := by
  funext i
  rcases hx i with hi | hi <;>
    simp [realBoolVector,realBoolDecode,realBit,hi]

theorem real_binary_vector_iff_bool_vector {n : Nat} (x : Fin n → ℝ) :
    realBinaryVector x ↔ ∃ b : Fin n → Bool, realBoolVector b=x := by
  constructor
  · intro hx
    exact ⟨realBoolDecode x,real_bool_encode_decode x hx⟩
  · rintro ⟨b,rfl⟩
    exact real_bool_vector_binary b

theorem real_bool_vector_injective {n : Nat} :
    Function.Injective (realBoolVector (n:=n)) := by
  intro x y h
  have hd := congrArg realBoolDecode h
  simpa only [real_bool_decode_encode] using hd

theorem real_quadratic_matrix_eq_double_sum {n : Nat}
    (Q : Fin n → Fin n → ℝ) (x : Fin n → ℝ) :
    realQuadraticMatrix Q x=∑ i, ∑ j, x i * Q i j * x j := rfl

theorem real_bool_matrix_eq_double_sum {n : Nat}
    (Q : Fin n → Fin n → ℝ) (x : Fin n → Bool) :
    realBoolMatrixEnergy Q x=
      ∑ i, ∑ j, realBit (x i) * Q i j * realBit (x j) := rfl

theorem real_bool_matrix_eq_masked_sum {n : Nat}
    (Q : Fin n → Fin n → ℝ) (x : Fin n → Bool) :
    realBoolMatrixEnergy Q x=∑ i, ∑ j, if x i && x j then Q i j else 0 := by
  unfold realBoolMatrixEnergy realQuadraticMatrix realBoolVector
  apply Finset.sum_congr rfl
  intro i _
  apply Finset.sum_congr rfl
  intro j _
  cases hi : x i <;> cases hj : x j <;> simp_all [realBit]

theorem real_quadratic_matrix_zero_dimension
    (Q : Fin 0 → Fin 0 → ℝ) (x : Fin 0 → ℝ) :
    realQuadraticMatrix Q x=0 := by simp [realQuadraticMatrix]

theorem real_quadratic_matrix_zero_coefficients {n : Nat} (x : Fin n → ℝ) :
    realQuadraticMatrix (fun _ _ => 0) x=0 := by simp [realQuadraticMatrix]

theorem real_quadratic_matrix_add {n : Nat}
    (Q R : Fin n → Fin n → ℝ) (x : Fin n → ℝ) :
    realQuadraticMatrix (fun i j => Q i j+R i j) x=
      realQuadraticMatrix Q x+realQuadraticMatrix R x := by
  simp only [realQuadraticMatrix,mul_add,add_mul,Finset.sum_add_distrib]

theorem real_quadratic_matrix_scale {n : Nat} (c : ℝ)
    (Q : Fin n → Fin n → ℝ) (x : Fin n → ℝ) :
    realQuadraticMatrix (fun i j => c * Q i j) x=c * realQuadraticMatrix Q x := by
  unfold realQuadraticMatrix
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i _
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro j _
  ring

theorem real_quadratic_matrix_transpose {n : Nat}
    (Q : Fin n → Fin n → ℝ) (x : Fin n → ℝ) :
    realQuadraticMatrix (fun i j => Q j i) x=realQuadraticMatrix Q x := by
  unfold realQuadraticMatrix
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro i _
  apply Finset.sum_congr rfl
  intro j _
  ring

theorem real_matrix_minimizes_iff_bool_minimizes {n : Nat}
    (Q : Fin n → Fin n → ℝ) (x : Fin n → Bool) :
    realMatrixMinimizes Q (realBoolVector x) ↔
      ∀ y : Fin n → Bool, realBoolMatrixEnergy Q x ≤ realBoolMatrixEnergy Q y := by
  constructor
  · intro hx y
    exact hx.2 (realBoolVector y) (real_bool_vector_binary y)
  · intro hx
    refine ⟨real_bool_vector_binary x,?_⟩
    intro y hy
    obtain ⟨b,rfl⟩ := (real_binary_vector_iff_bool_vector y).mp hy
    exact hx b

theorem real_matrix_global_minimizer_exists {n : Nat}
    (Q : Fin n → Fin n → ℝ) :
    ∃ x : Fin n → ℝ, realMatrixMinimizes Q x := by
  obtain ⟨b,hb⟩ := Finite.exists_min (realBoolMatrixEnergy Q)
  exact ⟨realBoolVector b,(real_matrix_minimizes_iff_bool_minimizes Q b).mpr hb⟩

theorem real_minimizer_constant_shift_iff {n : Nat}
    (E : (Fin n → Bool) → ℝ) (c : ℝ) (x : Fin n → Bool) :
    (∀ y, E x+c ≤ E y+c) ↔ ∀ y, E x ≤ E y := by
  simp only [add_le_add_iff_right]


theorem real_bool_matrix_l1_bound {n : Nat}
    (Q : Fin n → Fin n → ℝ) (x : Fin n → Bool) :
    |realBoolMatrixEnergy Q x| ≤ ∑ i, ∑ j, |Q i j| := by
  rw [real_bool_matrix_eq_masked_sum]
  refine (Finset.abs_sum_le_sum_abs _ _).trans ?_
  apply Finset.sum_le_sum
  intro i _
  refine (Finset.abs_sum_le_sum_abs _ _).trans ?_
  apply Finset.sum_le_sum
  intro j _
  cases hi : x i <;> cases hj : x j <;> simp_all

theorem real_bool_matrix_coefficient_nonnegative {n : Nat}
    (Q : Fin n → Fin n → ℝ) (hQ : ∀ i j, 0 ≤ Q i j) (x : Fin n → Bool) :
    0 ≤ realBoolMatrixEnergy Q x := by
  rw [real_bool_matrix_eq_masked_sum]
  apply Finset.sum_nonneg
  intro i _
  apply Finset.sum_nonneg
  intro j _
  split
  · exact hQ i j
  · exact le_rfl

theorem real_quadratic_matrix_symmetric_average {n : Nat}
    (Q : Fin n → Fin n → ℝ) (x : Fin n → ℝ) :
    realQuadraticMatrix (fun i j => (1/2 : ℝ) * (Q i j+Q j i)) x=
      realQuadraticMatrix Q x := by
  rw [real_quadratic_matrix_scale,real_quadratic_matrix_add,
    real_quadratic_matrix_transpose]
  ring

theorem real_symmetric_average_is_symmetric {n : Nat}
    (Q : Fin n → Fin n → ℝ) :
    ∀ i j, (1/2 : ℝ) * (Q i j+Q j i)=(1/2 : ℝ) * (Q j i+Q i j) := by
  intro i j
  rw [add_comm]

theorem real_bool_matrix_zero_input {n : Nat}
    (Q : Fin n → Fin n → ℝ) :
    realBoolMatrixEnergy Q (fun _ => false)=0 := by
  simp [realBoolMatrixEnergy,realQuadraticMatrix,realBoolVector,realBit]

theorem real_binary_vector_square {n : Nat}
    (x : Fin n → ℝ) (hx : realBinaryVector x) :
    ∀ i, x i * x i=x i := by
  intro i
  rcases hx i with hi | hi <;> simp [hi]



noncomputable def realUpperMatrix {n : Nat}
    (Q : Fin n → Fin n → ℝ) : Fin n → Fin n → ℝ :=
  fun i j => if i=j then Q i i else if i<j then Q i j+Q j i else 0

theorem real_quadratic_matrix_diagonal_and_pairs {n : Nat}
    (Q : Fin n → Fin n → ℝ) (x : Fin n → ℝ) :
    realQuadraticMatrix Q x=
      (∑ i, x i * Q i i * x i)+
      ∑ i, ∑ j, if i<j then x i * (Q i j+Q j i) * x j else 0 := by
  let f : Fin n → Fin n → ℝ := fun i j => x i * Q i j * x j
  have partition : ∀ i j,
      f i j=(if i=j then f i j else 0)+
        (if i<j then f i j else 0)+(if j<i then f i j else 0) := by
    intro i j
    rcases lt_trichotomy i j with h | h | h
    · have hij : i≠j := ne_of_lt h
      have hnot : ¬j<i := not_lt_of_ge (le_of_lt h)
      simp only [hij,h,hnot,ite_true,ite_false,zero_add,add_zero]
    · subst j
      simp
    · have hij : i≠j := Ne.symm (ne_of_lt h)
      have hnot : ¬i<j := not_lt_of_ge (le_of_lt h)
      simp only [hij,h,hnot,ite_true,ite_false,zero_add,add_zero]
  have split_sum : realQuadraticMatrix Q x=
      (∑ i, f i i)+(∑ i, ∑ j, if i<j then f i j else 0)+
        (∑ i, ∑ j, if j<i then f i j else 0) := by
    unfold realQuadraticMatrix
    calc
      (∑ i, ∑ j, x i * Q i j * x j)=
          ∑ i, ∑ j, ((if i=j then f i j else 0)+
            (if i<j then f i j else 0)+(if j<i then f i j else 0)) := by
        apply Finset.sum_congr rfl
        intro i _
        apply Finset.sum_congr rfl
        intro j _
        exact partition i j
      _ = _ := by simp only [Finset.sum_add_distrib,Finset.sum_ite_eq,Finset.mem_univ,ite_true]
  have flipped : (∑ i, ∑ j, if j<i then f i j else 0)=
      ∑ i, ∑ j, if i<j then x i * Q j i * x j else 0 := by
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl
    intro i _
    apply Finset.sum_congr rfl
    intro j _
    by_cases h : i<j
    · simp only [h,ite_true,f]
      ring
    · simp only [h,ite_false]
  rw [split_sum,flipped,add_assoc]
  congr 1
  rw [← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro i _
  rw [← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro j _
  by_cases h : i<j <;> simp [h,f,mul_add,add_mul]

theorem real_bool_matrix_diagonal_and_pairs {n : Nat}
    (Q : Fin n → Fin n → ℝ) (x : Fin n → Bool) :
    realBoolMatrixEnergy Q x=
      (∑ i, Q i i * realBit (x i))+
      ∑ i, ∑ j, if i<j then realBit (x i) * (Q i j+Q j i) * realBit (x j) else 0 := by
  rw [realBoolMatrixEnergy,real_quadratic_matrix_diagonal_and_pairs]
  congr 1
  apply Finset.sum_congr rfl
  intro i _
  cases h : x i <;> simp [realBoolVector,realBit,h]

theorem real_quadratic_matrix_upper_normalization {n : Nat}
    (Q : Fin n → Fin n → ℝ) (x : Fin n → ℝ) :
    realQuadraticMatrix (realUpperMatrix Q) x=realQuadraticMatrix Q x := by
  rw [real_quadratic_matrix_diagonal_and_pairs,real_quadratic_matrix_diagonal_and_pairs]
  congr 1
  · apply Finset.sum_congr rfl
    intro i _
    simp [realUpperMatrix]
  · apply Finset.sum_congr rfl
    intro i _
    apply Finset.sum_congr rfl
    intro j _
    by_cases h : i<j
    · have hij : i≠j := ne_of_lt h
      have hji : j≠i := Ne.symm hij
      have hnot : ¬j<i := not_lt_of_ge (le_of_lt h)
      simp only [h,hij,hji,hnot,realUpperMatrix,ite_true,ite_false,add_zero]
    · simp only [h,ite_false]

theorem real_upper_matrix_diagonal {n : Nat}
    (Q : Fin n → Fin n → ℝ) (i : Fin n) :
    realUpperMatrix Q i i=Q i i := by simp [realUpperMatrix]

theorem real_upper_matrix_pair {n : Nat}
    (Q : Fin n → Fin n → ℝ) (i j : Fin n) (h : i<j) :
    realUpperMatrix Q i j=Q i j+Q j i := by
  have hij : i≠j := ne_of_lt h
  simp [realUpperMatrix,hij,h]

theorem real_upper_matrix_lower_zero {n : Nat}
    (Q : Fin n → Fin n → ℝ) (i j : Fin n) (h : j<i) :
    realUpperMatrix Q i j=0 := by
  have hij : i≠j := Ne.symm (ne_of_lt h)
  have hnot : ¬i<j := not_lt_of_ge (le_of_lt h)
  simp [realUpperMatrix,hij,hnot]

theorem real_upper_matrix_minimizers_iff {n : Nat}
    (Q : Fin n → Fin n → ℝ) (x : Fin n → ℝ) :
    realMatrixMinimizes (realUpperMatrix Q) x ↔ realMatrixMinimizes Q x := by
  simp only [realMatrixMinimizes,real_quadratic_matrix_upper_normalization]


end CryptoQUBO
