module
public import CryptoQUBO.AesSelectedPolynomialMetrics
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- Boolean evaluations determine the compiler's canonical upper-triangular polynomial. -/
theorem terms_compile_eq_of_all_boolean_evals {n : Nat} (ts us : List (QTerm n))
    (he : ∀ z, (termsCompile ts).eval z=(termsCompile us).eval z) :
    termsCompile ts=termsCompile us := by
  obtain ⟨hc,hl,hp⟩ := quadratic_eval_coefficient_transport _ _ he
  have hlin := funext hl
  have hpair : (termsCompile ts).pair=(termsCompile us).pair := by
    funext i j
    by_cases hij : i.val<j.val
    · exact hp i j hij
    · rw [terms_compile_pair_outside_upper ts i j hij,
        terms_compile_pair_outside_upper us i j hij]
  cases hq : termsCompile ts with
  | mk qc ql qp =>
    cases hr : termsCompile us with
    | mk rc rl rp =>
      rw [hq,hr] at hc hlin hpair
      cases hc
      cases hlin
      cases hpair
      rfl

/-- Compose the small tower gadgets and affine rows, without a saved term export. -/
def aesStructuralForward0Polynomial : Quadratic (16+94) :=
  aesLsbToMsbQubo (a:=94) (termsCompile (towerSourceProgramTerms towerForward0Blocks))

def aesStructuralForward4Polynomial : Quadratic (16+94) :=
  aesLsbToMsbQubo (a:=94) (termsCompile (towerSourceProgramTerms towerForward4Blocks))

/-- Compose the inverse34 factored gates, output squares and dominance guards. -/
def aesStructuralInverse34Polynomial : Quadratic (16+125) :=
  termsCompile optimizedInverse34SourceProgramTerms

def aesStructuralSelectedKeyPolynomial (size : AesKeySize) : Quadratic (16+94) :=
  match size with
  | .aes128 => aesStructuralForward4Polynomial
  | .aes192 => aesStructuralForward4Polynomial
  | .aes256 => aesStructuralForward0Polynomial

def aesStructuralSelectedInverse34PolynomialQubo (size : AesKeySize) :=
  aesInverseCipherPolynomialFlatQubo (aesStructuralSelectedKeyPolynomial size)
    aesStructuralInverse34Polynomial size

theorem aes_structural_forward0_polynomial_source :
    aesStructuralForward0Polynomial=towerForward0MsbQubo := by
  apply congrArg (aesLsbToMsbQubo (a:=94))
  apply terms_compile_eq_of_all_boolean_evals
  intro z
  rw [termsCompile_correct]
  exact (tower_forward0_source_program_eval z).symm

theorem aes_structural_forward4_polynomial_source :
    aesStructuralForward4Polynomial=towerForward4MsbQubo := by
  apply congrArg (aesLsbToMsbQubo (a:=94))
  apply terms_compile_eq_of_all_boolean_evals
  intro z
  rw [termsCompile_correct]
  exact (tower_forward4_source_program_eval z).symm

theorem aes_structural_inverse34_polynomial_source :
    aesStructuralInverse34Polynomial=optimizedInverse34SourceQubo := by
  apply terms_compile_eq_of_all_boolean_evals
  intro z
  rw [termsCompile_correct,termsCompile_correct]
  exact xag_sparse_normalized_equality_eval _ _ optimized_inverse34_source_full_coefficients.symm z

theorem aes_structural_selected_key_polynomial_source (size : AesKeySize) :
    aesStructuralSelectedKeyPolynomial size=aesSelectedKeyPolynomial size := by
  cases size with
  | aes128 => exact aes_structural_forward4_polynomial_source
  | aes192 => exact aes_structural_forward4_polynomial_source
  | aes256 => exact aes_structural_forward0_polynomial_source

theorem aes_structural_selected_inverse34_polynomial_auxiliary_count (size : AesKeySize) :
    polynomialFamilyAuxiliaryCount (aesInverseCipherPolynomialData
      (aesStructuralSelectedKeyPolynomial size) aesStructuralInverse34Polynomial size)=
    polynomialFamilyAuxiliaryCount (aesInverseCipherPolynomialData
      (aesSelectedKeyPolynomial size) optimizedInverse34SourceQubo size) := by
  rw [aes_structural_selected_key_polynomial_source,aes_structural_inverse34_polynomial_source]

theorem aes_structural_selected_inverse34_polynomial_source (size : AesKeySize) :
    HEq (aesStructuralSelectedInverse34PolynomialQubo size)
      (aesSelectedInverse34PolynomialQubo size) := by
  unfold aesStructuralSelectedInverse34PolynomialQubo aesSelectedInverse34PolynomialQubo
  rw [aes_structural_selected_key_polynomial_source,aes_structural_inverse34_polynomial_source]

theorem aes_structural_selected_inverse34_polynomial_metrics (size : AesKeySize) :
    (∀ i, ((aesStructuralSelectedInverse34PolynomialQubo size).linear i).natAbs ≤ 234808) ∧
    (∀ i j, i.val < j.val → ((aesStructuralSelectedInverse34PolynomialQubo size).pair i j).natAbs ≤ 442614) ∧
    (∀ i j, (if i=j then 2*(aesStructuralSelectedInverse34PolynomialQubo size).linear i
      else if i.val<j.val then (aesStructuralSelectedInverse34PolynomialQubo size).pair i j
      else (aesStructuralSelectedInverse34PolynomialQubo size).pair j i).natAbs ≤ 469616) ∧
    (∃ i, 2*(aesStructuralSelectedInverse34PolynomialQubo size).linear i=469616) := by
  unfold aesStructuralSelectedInverse34PolynomialQubo
  rw [aes_structural_selected_key_polynomial_source,aes_structural_inverse34_polynomial_source]
  exact aes_selected_inverse34_polynomial_metrics size

end CryptoQUBO
