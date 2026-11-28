module
public import CryptoQUBO.RealQuadraticMatrix
@[expose] public section
namespace CryptoQUBO
open scoped BigOperators

def realMatrixMaximizes {n : Nat} (Q : Fin n → Fin n → ℝ)
    (x : Fin n → ℝ) : Prop :=
  realBinaryVector x ∧
    ∀ y, realBinaryVector y → realQuadraticMatrix Q y ≤ realQuadraticMatrix Q x

theorem real_quadratic_matrix_neg {n : Nat}
    (Q : Fin n → Fin n → ℝ) (x : Fin n → ℝ) :
    realQuadraticMatrix (fun i j => -Q i j) x= -realQuadraticMatrix Q x := by
  simpa only [neg_one_mul] using real_quadratic_matrix_scale (-1) Q x

theorem real_matrix_maximizes_iff_neg_minimizes {n : Nat}
    (Q : Fin n → Fin n → ℝ) (x : Fin n → ℝ) :
    realMatrixMaximizes Q x ↔ realMatrixMinimizes (fun i j => -Q i j) x := by
  simp only [realMatrixMaximizes,realMatrixMinimizes,
    real_quadratic_matrix_neg,neg_le_neg_iff]

theorem real_matrix_global_maximizer_exists {n : Nat}
    (Q : Fin n → Fin n → ℝ) :
    ∃ x : Fin n → ℝ, realMatrixMaximizes Q x := by
  obtain ⟨x,hx⟩ := real_matrix_global_minimizer_exists (fun i j => -Q i j)
  exact ⟨x,(real_matrix_maximizes_iff_neg_minimizes Q x).mpr hx⟩

theorem real_matrix_maximizes_iff_bool_maximizes {n : Nat}
    (Q : Fin n → Fin n → ℝ) (x : Fin n → Bool) :
    realMatrixMaximizes Q (realBoolVector x) ↔
      ∀ y : Fin n → Bool, realBoolMatrixEnergy Q y ≤ realBoolMatrixEnergy Q x := by
  rw [real_matrix_maximizes_iff_neg_minimizes,
    real_matrix_minimizes_iff_bool_minimizes]
  simp only [realBoolMatrixEnergy,real_quadratic_matrix_neg,neg_le_neg_iff]

theorem real_upper_matrix_maximizers_iff {n : Nat}
    (Q : Fin n → Fin n → ℝ) (x : Fin n → ℝ) :
    realMatrixMaximizes (realUpperMatrix Q) x ↔ realMatrixMaximizes Q x := by
  simp only [realMatrixMaximizes,real_quadratic_matrix_upper_normalization]

theorem real_maximizer_constant_shift_iff {n : Nat}
    (E : (Fin n → Bool) → ℝ) (c : ℝ) (x : Fin n → Bool) :
    (∀ y, E y+c ≤ E x+c) ↔ ∀ y, E y ≤ E x := by
  simp only [add_le_add_iff_right]

theorem real_symmetric_average_minimizers_iff {n : Nat}
    (Q : Fin n → Fin n → ℝ) (x : Fin n → ℝ) :
    realMatrixMinimizes (fun i j => (1/2 : ℝ)*(Q i j+Q j i)) x ↔
      realMatrixMinimizes Q x := by
  simp only [realMatrixMinimizes,real_quadratic_matrix_symmetric_average]

theorem real_symmetric_average_maximizers_iff {n : Nat}
    (Q : Fin n → Fin n → ℝ) (x : Fin n → ℝ) :
    realMatrixMaximizes (fun i j => (1/2 : ℝ)*(Q i j+Q j i)) x ↔
      realMatrixMaximizes Q x := by
  simp only [realMatrixMaximizes,real_quadratic_matrix_symmetric_average]

end CryptoQUBO
