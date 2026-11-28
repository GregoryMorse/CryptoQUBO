module
public import CryptoQUBO.AesStructuralPolynomialMetrics
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO
attribute [local irreducible] termsCompile aesStructuralInverse34Polynomial

/-- The structural byte generator has the factored gate/guard energy directly;
no saved polynomial normalization certificate is a premise or dependency. -/
theorem aes_structural_inverse34_coefficient_energy (z : Assignment 141) :
    aesStructuralInverse34Polynomial.eval z=inverse34LayoutCoefficientEnergy z := by
  rw [aesStructuralInverse34Polynomial,termsCompile_correct,optimizedInverse34SourceProgramTerms,
    termsEval_append,termsEval_append,scale_terms_eval,xag_affine_ranges_terms_eval,
    xag_factored_atom_terms_eval,xag_square_rows_terms_eval]
  simp only [inverse34LayoutCoefficientEnergy,factoredLayoutCoefficientEnergy,List.map_map,
    Function.comp_def]

theorem aes_structural_inverse34_linear_layout (i : Fin 141) :
    aesStructuralInverse34Polynomial.linear i=inverse34LayoutLinear i :=
  quadratic_linear_from_coefficient_energy aesStructuralInverse34Polynomial
    inverse34LayoutCoefficientEnergy aes_structural_inverse34_coefficient_energy i

theorem aes_structural_inverse34_pair_layout (i j : Fin 141) (hij : i.val<j.val) :
    aesStructuralInverse34Polynomial.pair i j=inverse34LayoutPair i j :=
  quadratic_pair_from_coefficient_energy aesStructuralInverse34Polynomial
    inverse34LayoutCoefficientEnergy aes_structural_inverse34_coefficient_energy i j hij

/-- Full merged byte coefficients, with the exact private attaining entry. -/
theorem aes_structural_inverse34_coefficient_bounds :
    (∀ i : Fin 141, (aesStructuralInverse34Polynomial.linear i).natAbs≤234808) ∧
    (∀ i j : Fin 141, i.val<j.val → (aesStructuralInverse34Polynomial.pair i j).natAbs≤418176) ∧
    aesStructuralInverse34Polynomial.linear 91=234808 := by
  refine ⟨?_,?_,?_⟩
  · intro i
    rw [aes_structural_inverse34_linear_layout]
    exact inverse34_layout_diagonal_bound i
  · intro i j hij
    rw [aes_structural_inverse34_pair_layout i j hij]
    exact inverse34_layout_pair_bound i j (fun h => by subst j; omega)
  · exact (aes_structural_inverse34_linear_layout 91).trans inverse34_layout_private_diagonal_attained

theorem aes_structural_inverse34_symmetric_maximum :
    (∀ i j : Fin 141, (if i=j then 2*aesStructuralInverse34Polynomial.linear i
      else if i.val<j.val then aesStructuralInverse34Polynomial.pair i j
      else aesStructuralInverse34Polynomial.pair j i).natAbs≤469616) ∧
      2*aesStructuralInverse34Polynomial.linear 91=469616 := by
  apply coefficient_twice_symmetric_bound_attained 141 234808 aesStructuralInverse34Polynomial
    aes_structural_inverse34_coefficient_bounds.1
    (fun i j hij => (aes_structural_inverse34_coefficient_bounds.2.1 i j hij).trans (by decide))
    91 aes_structural_inverse34_coefficient_bounds.2.2

theorem aes_structural_inverse34_port_intervals (i : Fin 8) :
    (-6≤aesStructuralInverse34Polynomial.linear ⟨i.val,by omega⟩ ∧
      aesStructuralInverse34Polynomial.linear ⟨i.val,by omega⟩≤1) ∧
    (1≤aesStructuralInverse34Polynomial.linear ⟨8+i.val,by omega⟩ ∧
      aesStructuralInverse34Polynomial.linear ⟨8+i.val,by omega⟩≤6) := by
  rw [aes_structural_inverse34_linear_layout,aes_structural_inverse34_linear_layout]
  exact ⟨inverse34_layout_input_diagonal_interval i,inverse34_layout_output_diagonal_interval i⟩

end CryptoQUBO
