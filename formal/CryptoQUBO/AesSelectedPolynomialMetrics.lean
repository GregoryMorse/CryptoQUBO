module
public import CryptoQUBO.AesInverseCipherPolynomialData
public import CryptoQUBO.AesAllSizeSymmetricMaximum
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- Mathematical selected key polynomial: basis4 for128/192 and basis0 for256. -/
def aesSelectedKeyPolynomial (size : AesKeySize) : Quadratic (16+94) :=
  match size with
  | .aes128 => towerForward4MsbQubo
  | .aes192 => towerForward4MsbQubo
  | .aes256 => towerForward0MsbQubo

/-- Actual selected generator, depending only on polynomial data and the key size. -/
def aesSelectedInverse34PolynomialQubo (size : AesKeySize) :=
  aesInverseCipherPolynomialFlatQubo (aesSelectedKeyPolynomial size)
    optimizedInverse34SourceQubo size

theorem aes_selected_key_polynomial_source (size : AesKeySize) :
    aesSelectedKeyPolynomial size = (aesTowerDefaultInverseKeyByteCertificate size).qubo := by
  cases size <;> rfl

theorem aes_selected_inverse34_polynomial_auxiliary_count (size : AesKeySize) :
    polynomialFamilyAuxiliaryCount (aesInverseCipherPolynomialData
      (aesSelectedKeyPolynomial size) optimizedInverse34SourceQubo size) =
    constraintFamilyAuxiliaryCount (aesSourceInverseCipherConstraints
      (aesTowerDefaultInverseKeyByteCertificate size) optimizedInverse34SelectedByteCertificate size) := by
  rw [aes_selected_key_polynomial_source size]
  exact aes_inverse_cipher_polynomial_auxiliary_count
    (aesTowerDefaultInverseKeyByteCertificate size) optimizedInverse34SelectedByteCertificate size

theorem aes_selected_inverse34_polynomial_source (size : AesKeySize) :
    HEq (aesSelectedInverse34PolynomialQubo size) (optimizedInverse34SelectedCipherQubo size) := by
  unfold aesSelectedInverse34PolynomialQubo
  rw [aes_selected_key_polynomial_source size]
  exact aes_inverse_cipher_polynomial_flat_source
    (aesTowerDefaultInverseKeyByteCertificate size) optimizedInverse34SelectedByteCertificate size

/-- Coefficients are those of the merged generator, including shared-wire sums.
The doubled symmetric maximum is attained, for each of the three key sizes. -/
theorem aes_selected_inverse34_polynomial_metrics (size : AesKeySize) :
    (∀ i, ((aesSelectedInverse34PolynomialQubo size).linear i).natAbs ≤ 234808) ∧
    (∀ i j, i.val < j.val → ((aesSelectedInverse34PolynomialQubo size).pair i j).natAbs ≤ 442614) ∧
    (∀ i j, (if i=j then 2*(aesSelectedInverse34PolynomialQubo size).linear i
      else if i.val<j.val then (aesSelectedInverse34PolynomialQubo size).pair i j
      else (aesSelectedInverse34PolynomialQubo size).pair j i).natAbs ≤ 469616) ∧
    (∃ i, 2*(aesSelectedInverse34PolynomialQubo size).linear i=469616) := by
  let P (n : Nat) (q : Quadratic n) : Prop :=
    (∀ i, (q.linear i).natAbs ≤ 234808) ∧
    (∀ i j, i.val < j.val → (q.pair i j).natAbs ≤ 442614) ∧
    (∀ i j, (if i=j then 2*q.linear i else if i.val<j.val then q.pair i j
      else q.pair j i).natAbs ≤ 469616) ∧ (∃ i, 2*q.linear i=469616)
  have transport (n m : Nat) (q : Quadratic n) (r : Quadratic m)
      (h : n=m) (hq : HEq q r) : P n q ↔ P m r := by
    subst m
    cases eq_of_heq hq
    rfl
  have hdim := congrArg (fun a => aesCipherExternalCount size+(aesCipherIntermediateCount size+a))
    (aes_selected_inverse34_polynomial_auxiliary_count size)
  exact (transport _ _ _ _ hdim (aes_selected_inverse34_polynomial_source size)).mpr
    ⟨inverse34_all_size_flat_cipher_all_diagonal_bound size,
      inverse34_all_size_flat_cipher_all_pair_bound size,
      inverse34_all_size_flat_cipher_twice_symmetric_maximum size⟩

end CryptoQUBO
