module
public import CryptoQUBO.PaperInverse34CipherEncoding
public import CryptoQUBO.AesGenericLayerCipherBounds
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 10000
set_option maxHeartbeats 800000
namespace CryptoQUBO
attribute [local irreducible] termsCompile paperInverse34ProgramQubo aesStructuralInverse34Polynomial

theorem paper_inverse34_program_coefficient_energy (z : Assignment 141) :
    paperInverse34ProgramQubo.eval z=inverse34LayoutCoefficientEnergy z := by
  unfold paperInverse34ProgramQubo inverse34LayoutCoefficientEnergy
  exact direct_factored_program_coefficient_energy _ _ _ _ z

theorem paper_inverse34_program_linear_layout (i : Fin 141) :
    paperInverse34ProgramQubo.linear i=inverse34LayoutLinear i :=
  quadratic_linear_from_coefficient_energy _ _ paper_inverse34_program_coefficient_energy i

theorem paper_inverse34_program_pair_layout (i j : Fin 141) (hij : i.val<j.val) :
    paperInverse34ProgramQubo.pair i j=inverse34LayoutPair i j :=
  quadratic_pair_from_coefficient_energy _ _ paper_inverse34_program_coefficient_energy i j hij

/-- Equality with the mathematical term generator, without any saved-source
    normalization theorem. All shared monomial contributions are retained. -/
theorem paper_inverse34_program_structural_polynomial :
    paperInverse34ProgramQubo=aesStructuralInverse34Polynomial := by
  have he : ∀ z, paperInverse34ProgramQubo.eval z=aesStructuralInverse34Polynomial.eval z := by
    intro z
    rw [paper_inverse34_program_coefficient_energy,aes_structural_inverse34_coefficient_energy]
  obtain ⟨hc,hl,hp⟩ := quadratic_eval_coefficient_transport _ _ he
  have hlin := funext hl
  have hpair : paperInverse34ProgramQubo.pair=aesStructuralInverse34Polynomial.pair := by
    funext i j
    by_cases hij : i.val<j.val
    · exact hp i j hij
    · have hz : paperInverse34ProgramQubo.pair i j=0 := by
        unfold paperInverse34ProgramQubo xagDirectFactoredProgramQubo xagDirectAssemblyQubo
        change (termsCompile _).pair i j+(termsCompile _).pair i j=0
        rw [terms_compile_pair_outside_upper _ i j hij,terms_compile_pair_outside_upper _ i j hij]
        rfl
      rw [hz]
      unfold aesStructuralInverse34Polynomial
      exact (terms_compile_pair_outside_upper _ i j hij).symm
  cases hq : paperInverse34ProgramQubo with
  | mk qc ql qp =>
    cases hr : aesStructuralInverse34Polynomial with
    | mk rc rl rp =>
      rw [hq,hr] at hc hlin hpair
      cases hc
      cases hlin
      cases hpair
      rfl

theorem paper_inverse34_program_merged_bounds :
    (∀ i : Fin 141, (paperInverse34ProgramQubo.linear i).natAbs≤234808) ∧
    (∀ i j : Fin 141, i.val<j.val → (paperInverse34ProgramQubo.pair i j).natAbs≤418176) ∧
    paperInverse34ProgramQubo.linear 91=234808 := by
  rw [paper_inverse34_program_structural_polynomial]
  exact aes_structural_inverse34_coefficient_bounds

theorem paper_inverse34_program_symmetric_maximum :
    (∀ i j : Fin 141, (if i=j then 2*paperInverse34ProgramQubo.linear i
      else if i.val<j.val then paperInverse34ProgramQubo.pair i j
      else paperInverse34ProgramQubo.pair j i).natAbs≤469616) ∧
      2*paperInverse34ProgramQubo.linear 91=469616 := by
  rw [paper_inverse34_program_structural_polynomial]
  exact aes_structural_inverse34_symmetric_maximum

theorem paper_inverse34_structural_key_polynomial (size : AesKeySize) :
    aesStructuralSelectedKeyPolynomial size=(aesTowerDefaultInverseKeyByteCertificate size).qubo :=
  (aes_structural_selected_key_polynomial_source size).trans (aes_selected_key_polynomial_source size)

/-- The count equality is proved, not assumed when transporting the full QUBO. -/
theorem paper_inverse34_cipher_polynomial_auxiliary_count (size : AesKeySize) :
    polynomialFamilyAuxiliaryCount (aesInverseCipherPolynomialData
      (aesStructuralSelectedKeyPolynomial size) aesStructuralInverse34Polynomial size)=
    constraintFamilyAuxiliaryCount (aesSourceInverseCipherConstraints
      (aesTowerDefaultInverseKeyByteCertificate size) paperInverse34ByteCertificate size) := by
  rw [paper_inverse34_structural_key_polynomial,← paper_inverse34_program_structural_polynomial]
  exact aes_inverse_cipher_polynomial_auxiliary_count (a:=94) (b:=125)
    (aesTowerDefaultInverseKeyByteCertificate size) paperInverse34ByteCertificate size

theorem paper_inverse34_cipher_structural_polynomial (size : AesKeySize) :
    HEq (aesStructuralSelectedInverse34PolynomialQubo size) (paperInverse34CipherQubo size) := by
  have h := aes_inverse_cipher_polynomial_flat_source (a:=94) (b:=125)
    (aesTowerDefaultInverseKeyByteCertificate size) paperInverse34ByteCertificate size
  rw [paper_inverse34_cipher_byte_formula,← paper_inverse34_structural_key_polynomial,
    paper_inverse34_program_structural_polynomial] at h
  exact h

def paperInverse34MergedCipherMetrics {n : Nat} (q : Quadratic n) : Prop :=
  (∀ i, (q.linear i).natAbs≤234808) ∧
  (∀ i j, i.val<j.val → (q.pair i j).natAbs≤442614) ∧
  (∀ i j, (if i=j then 2*q.linear i else if i.val<j.val then q.pair i j else q.pair j i).natAbs≤469616) ∧
  (∃ i, 2*q.linear i=469616)

/-- Transport the complete merged bound and actual attaining entry across the
    proved equality of both dimensions and mathematical generator polynomials. -/
theorem paper_inverse34_cipher_merged_metrics (size : AesKeySize) :
    paperInverse34MergedCipherMetrics (paperInverse34CipherQubo size) := by
  have hn := congrArg (fun a => aesCipherExternalCount size+(aesCipherIntermediateCount size+a))
    (paper_inverse34_cipher_polynomial_auxiliary_count size)
  have hq := paper_inverse34_cipher_structural_polynomial size
  have packet {n m : Nat} (q : Quadratic n) (p : Quadratic m)
      (hn : n=m) (hp : HEq q p) :
      (⟨n,q⟩ : (n : Nat) × Quadratic n)=⟨m,p⟩ := by
    cases hn
    exact congrArg (fun r => (⟨n,r⟩ : (n : Nat) × Quadratic n)) (eq_of_heq hp)
  have he := packet _ _ hn hq
  have ht := congrArg (fun p : (n : Nat) × Quadratic n => paperInverse34MergedCipherMetrics p.2) he
  exact ht.mp (aes_structural_selected_inverse34_polynomial_direct_metrics_composed_generic_layer size)

end CryptoQUBO
