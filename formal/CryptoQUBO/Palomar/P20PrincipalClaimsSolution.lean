module
public import CryptoQUBO.PaperSymmetricRealMetrics

@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 400000
set_option Elab.async false
namespace CryptoQUBO

/-- The selected circuit family before the final variable reindexing. -/
def inverse34MetricFamily (size : AesKeySize) :=
  aesInverseCipherPolynomialData (aesStructuralSelectedKeyPolynomial size)
    aesStructuralInverse34Polynomial size

theorem inverse34_metric_diagonal_bound_from_parts (size : AesKeySize)
    (logical : ∀ i, ((polynomialFamilyQubo (inverse34MetricFamily size)).linear
      (inputIndex _ _ i)).natAbs ≤ 187388)
    (privateDiagonal : ∀ i, ((polynomialFamilyQubo (inverse34MetricFamily size)).linear
      (auxIndex _ _ i)).natAbs ≤ 234808) :
    ∀ i, ((aesStructuralSelectedInverse34PolynomialQubo size).linear i).natAbs ≤ 234808 := by
  apply existential_primary_all_linear_bound
  rw [← qubo_lift_eq_primary_pullback]
  apply lifted_all_linear_bound _ (aes_cipher_flat_logical_wires_bijective size).1
  exact quadratic_all_diagonal_bound_from_parts _
    (fun i => (logical i).trans (by decide)) privateDiagonal

theorem inverse34_metric_diagonal_maximum {n : Nat} (q : Quadratic n)
    (diagonal : ∀ i, (q.linear i).natAbs ≤ 234808)
    (witness : ∃ i, q.linear i = 234808) :
    (∀ i, (q.linear i).natAbs ≤ 234808) ∧ (∃ i, q.linear i = 234808) :=
  ⟨diagonal, witness⟩

theorem inverse34_metric_assemble {n : Nat} (q : Quadratic n)
    (diagonal : ∀ i, (q.linear i).natAbs ≤ 234808)
    (pair : ∀ i j, i.val < j.val → (q.pair i j).natAbs ≤ 442614)
    (witness : ∃ i, q.linear i = 234808) :
    paperInverse34MergedCipherMetrics q := by
  obtain ⟨w, hw⟩ := witness
  refine ⟨diagonal, pair, ?_, ⟨w, by rw [hw]; decide⟩⟩
  intro i j
  split_ifs with same order
  · rw [Int.natAbs_mul]
    have h := diagonal i
    change 2 * (q.linear i).natAbs ≤ 469616
    omega
  · exact (pair i j order).trans (by decide)
  · have ne : i.val ≠ j.val := fun h => same (Fin.ext h)
    exact (pair j i (by omega)).trans (by decide)

theorem inverse34_metric_transport {n m : Nat} (q : Quadratic n) (p : Quadratic m)
    (width : n = m) (polynomial : HEq q p) (metrics : paperInverse34MergedCipherMetrics q) :
    paperInverse34MergedCipherMetrics p := by
  cases width
  cases eq_of_heq polynomial
  exact metrics

theorem inverse34_real_maximum_from_metrics {n : Nat} (q : Quadratic n)
    (metrics : paperInverse34MergedCipherMetrics q) :
    (∀ i j, |paperSymmetricRealMatrix q i j| ≤ 234808) ∧
      (∃ i, paperSymmetricRealMatrix q i i = 234808) :=
  ⟨paper_symmetric_real_matrix_bound _ 234808 metrics.2.2.1, paper_symmetric_real_matrix_attained _ 234808 metrics.2.2.2⟩

/-- The checked logical and private bounds account for every flattened diagonal. -/
theorem p20_diagonal_bound_reassembled (size : AesKeySize) :
    ∀ i, ((aesStructuralSelectedInverse34PolynomialQubo size).linear i).natAbs ≤ 234808 :=
  inverse34_metric_diagonal_bound_from_parts size
    (aes_structural_inverse_cipher_logical_diagonal_bound_composed_generic_layer size)
    (aes_structural_inverse_cipher_private_diagonal_bound_composed_generic_layer size)

theorem p20_diagonal_maximum_reassembled (size : AesKeySize) :
    (∀ i, ((aesStructuralSelectedInverse34PolynomialQubo size).linear i).natAbs ≤ 234808) ∧
    (∃ i, (aesStructuralSelectedInverse34PolynomialQubo size).linear i = 234808) :=
  inverse34_metric_diagonal_maximum _ (p20_diagonal_bound_reassembled size)
    (aes_structural_selected_inverse34_polynomial_diagonal_attained size)

theorem p20_direct_metrics_reassembled (size : AesKeySize) :
    paperInverse34MergedCipherMetrics (aesStructuralSelectedInverse34PolynomialQubo size) :=
  inverse34_metric_assemble _ (p20_diagonal_bound_reassembled size)
    (aes_structural_selected_inverse34_polynomial_pair_bound_composed_generic_layer size)
    (p20_diagonal_maximum_reassembled size).2

theorem p20_symmetric_maximum_reassembled (size : AesKeySize) :
    (∀ i j, (paperTwiceSymmetricEntry (aesStructuralSelectedInverse34PolynomialQubo size) i j).natAbs ≤ 469616) ∧
    (∃ i, 2*(aesStructuralSelectedInverse34PolynomialQubo size).linear i = 469616) :=
  (p20_direct_metrics_reassembled size).2.2

theorem p07_merged_metrics_reassembled (size : AesKeySize) :
    paperInverse34MergedCipherMetrics (paperInverse34CipherQubo size) :=
  inverse34_metric_transport _ _
    (congrArg (fun a => aesCipherExternalCount size+(aesCipherIntermediateCount size+a))
      (paper_inverse34_cipher_polynomial_auxiliary_count size))
    (paper_inverse34_cipher_structural_polynomial size) (p20_direct_metrics_reassembled size)

theorem p07_real_symmetric_maximum_reassembled (size : AesKeySize) :
    (∀ i j, |paperSymmetricRealMatrix (paperInverse34CipherQubo size) i j| ≤ 234808) ∧
    (∃ i, paperSymmetricRealMatrix (paperInverse34CipherQubo size) i i = 234808) :=
  inverse34_real_maximum_from_metrics _ (p07_merged_metrics_reassembled size)

example : @p20_diagonal_bound_reassembled = @aes_structural_selected_inverse34_polynomial_diagonal_bound_composed_generic_layer := rfl
example : @p20_diagonal_maximum_reassembled = @aes_structural_selected_inverse34_polynomial_diagonal_maximum_composed_generic_layer := rfl
example : @p20_direct_metrics_reassembled = @aes_structural_selected_inverse34_polynomial_direct_metrics_composed_generic_layer := rfl
example : @p20_symmetric_maximum_reassembled = @aes_structural_selected_inverse34_polynomial_symmetric_maximum_composed_generic_layer := rfl
example : @p07_merged_metrics_reassembled = @paper_inverse34_cipher_merged_metrics := rfl
example : @p07_real_symmetric_maximum_reassembled = @paper_inverse34_cipher_real_symmetric_maximum := rfl


/-- The magnitude of every diagonal of the selected inverse-cipher polynomial. -/
def p20DiagonalBound (size : AesKeySize) : Prop :=
  ∀ i, ((aesStructuralSelectedInverse34PolynomialQubo size).linear i).natAbs ≤ 234808

/-- The positive diagonal attaining the absolute diagonal maximum. -/
def p20DiagonalMaximum (size : AesKeySize) : Prop :=
  p20DiagonalBound size ∧
    ∃ i, (aesStructuralSelectedInverse34PolynomialQubo size).linear i = 234808

/-- The doubled symmetric matrix bound and positive diagonal attainment. -/
def p20SymmetricMaximum (size : AesKeySize) : Prop :=
  let q := aesStructuralSelectedInverse34PolynomialQubo size
  (∀ i j, (paperTwiceSymmetricEntry q i j).natAbs ≤ 469616) ∧
    ∃ i, 2 * q.linear i = 469616

/-- The complete bound, including the separate ascending-pair coefficient bound. -/
def p20DirectMetrics (size : AesKeySize) : Prop :=
  paperInverse34MergedCipherMetrics (aesStructuralSelectedInverse34PolynomialQubo size)

/-- Each named claim is fixed by the concrete generated QUBO for every key size. -/
theorem p20_exact_principal_statements (size : AesKeySize) :
    let q := aesStructuralSelectedInverse34PolynomialQubo size
    (p20DiagonalBound size = (∀ i, (q.linear i).natAbs ≤ 234808)) ∧
    (p20DiagonalMaximum size =
      ((∀ i, (q.linear i).natAbs ≤ 234808) ∧ ∃ i, q.linear i = 234808)) ∧
    (p20SymmetricMaximum size =
      ((∀ i j, (paperTwiceSymmetricEntry q i j).natAbs ≤ 469616) ∧
        ∃ i, 2 * q.linear i = 469616)) ∧
    (p20DirectMetrics size =
      ((∀ i, (q.linear i).natAbs ≤ 234808) ∧
        (∀ i j, i.val < j.val → (q.pair i j).natAbs ≤ 442614) ∧
        (∀ i j, (paperTwiceSymmetricEntry q i j).natAbs ≤ 469616) ∧
        ∃ i, 2 * q.linear i = 469616)) :=
  ⟨rfl, rfl, rfl, rfl⟩

example (size : AesKeySize) : p20DiagonalBound size :=
  aes_structural_selected_inverse34_polynomial_diagonal_bound_composed_generic_layer size

example (size : AesKeySize) : p20DiagonalMaximum size :=
  aes_structural_selected_inverse34_polynomial_diagonal_maximum_composed_generic_layer size

example (size : AesKeySize) : p20SymmetricMaximum size :=
  aes_structural_selected_inverse34_polynomial_symmetric_maximum_composed_generic_layer size

example (size : AesKeySize) : p20DirectMetrics size :=
  aes_structural_selected_inverse34_polynomial_direct_metrics_composed_generic_layer size

end CryptoQUBO
