module
public import CryptoQUBO.PolynomialFamilyCoefficientBounds
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO
attribute [local irreducible] termsCompile aesStructuralInverse34Polynomial

/-- Private byte values survive the actual final-round polynomial layout. -/
theorem aes_inverse_last_polynomial_byte_private_linear {a : Nat}
    (q : Quadratic (16+a)) (b : Fin 16) (i : Fin a) :
    (aesInverseLastPolynomial q).linear
      (auxIndex 384 (128+(a*16+128))
        (auxIndex 128 (a*16+128) (inputIndex (a*16) 128 (quboBlockAuxIndex b i))))=
      q.linear (auxIndex 16 a i) := by
  have h := (existential_primary_coefficient_transport 384 128 (a*16+128)
    (aesInverseLastLogicalPolynomial q)).2.1
      (auxIndex 512 (a*16+128) (inputIndex (a*16) 128 (quboBlockAuxIndex b i)))
  rw [reassociate_primary_aux_index] at h
  change (aesInverseLastPolynomial q).linear _=_ at h
  rw [h,aesInverseLastLogicalPolynomial,shared_pair_auxiliary_linear_left,
    qubo_lift_eq_primary_pullback,pullback_primary_auxiliary_linear]
  exact aes_sbox_layer_auxiliary_linear q b i

/-- For any key/byte polynomial data, every signed byte-private value survives
one final-round member of the complete family. Logical aliases cannot alter it. -/
theorem aes_inverse_cipher_polynomial_byte_private_value {keyAux a : Nat}
    (key : Quadratic (16+keyAux)) (byte : Quadratic (16+a))
    (size : AesKeySize) (b : Fin 16) (i : Fin a) :
    ∃ j : Fin (polynomialFamilyAuxiliaryCount (aesInverseCipherPolynomialData key byte size)),
      (polynomialFamilyQubo (aesInverseCipherPolynomialData key byte size)).linear
        (auxIndex (aesCipherLogicalCount size) _ j)=byte.linear (auxIndex 16 a i) := by
  let r : Fin (aesRoundCount size+1) := ⟨aesRoundCount size,by omega⟩
  have hr : r.val≠0 := by
    change aesRoundCount size≠0
    cases size <;> decide
  have he : aesInverseRoundLocalPolynomialData byte size r=
      (⟨128+(a*16+128),aesInverseLastPolynomial byte⟩ : PolynomialConstraint 384) := by
    simp [aesInverseRoundLocalPolynomialData,hr,r]
    rfl
  let P : PolynomialConstraint 384 → Prop := fun c =>
    ∃ j : Fin c.auxiliaryCount,
      c.qubo.linear (auxIndex 384 _ j)=byte.linear (auxIndex 16 a i)
  have hl : P ⟨128+(a*16+128),aesInverseLastPolynomial byte⟩ :=
    ⟨auxIndex 128 (a*16+128) (inputIndex (a*16) 128 (quboBlockAuxIndex b i)),
      aes_inverse_last_polynomial_byte_private_linear byte b i⟩
  have hc : P (aesInverseRoundLocalPolynomialData byte size r) := by
    rw [he]; exact hl
  obtain ⟨u,hu⟩ := hc
  have hm : aesInverseRoundPolynomialData byte size r∈aesInverseCipherPolynomialData key byte size := by
    apply List.mem_append_right
    exact List.mem_ofFn.mpr ⟨r,rfl⟩
  obtain ⟨j,hj⟩ := polynomial_family_auxiliary_value_of_mem
    (aesInverseCipherPolynomialData key byte size)
    (aesInverseRoundPolynomialData byte size r) hm u
  refine ⟨j,hj.trans ?_⟩
  exact (pullback_primary_auxiliary_linear _ 384 _ (aesCipherRoundWires size r)
    (aesInverseRoundLocalPolynomialData byte size r).qubo u).trans hu

/-- Reindexing logical wires and packing existential intermediates preserve
all signed private diagonals of the polynomial family. -/
theorem aes_inverse_cipher_polynomial_flat_private_linear {keyAux byteAux : Nat}
    (key : Quadratic (16+keyAux)) (byte : Quadratic (16+byteAux))
    (size : AesKeySize)
    (i : Fin (polynomialFamilyAuxiliaryCount (aesInverseCipherPolynomialData key byte size))) :
    (aesInverseCipherPolynomialFlatQubo key byte size).linear
      (auxIndex (aesCipherExternalCount size) _ (auxIndex (aesCipherIntermediateCount size) _ i))=
      (polynomialFamilyQubo (aesInverseCipherPolynomialData key byte size)).linear
        (auxIndex (aesCipherLogicalCount size) _ i) := by
  have h := (existential_primary_coefficient_transport (aesCipherExternalCount size)
    (aesCipherIntermediateCount size)
    (polynomialFamilyAuxiliaryCount (aesInverseCipherPolynomialData key byte size))
    (pullbackPrimaryQubo (aesCipherExternalCount size+aesCipherIntermediateCount size)
      (aesCipherLogicalCount size)
      (polynomialFamilyAuxiliaryCount (aesInverseCipherPolynomialData key byte size))
      (aesCipherFlatLogicalWires size)
      (polynomialFamilyQubo (aesInverseCipherPolynomialData key byte size)))).2.1
      (auxIndex (aesCipherExternalCount size+aesCipherIntermediateCount size) _ i)
  rw [reassociate_primary_aux_index] at h
  change (aesInverseCipherPolynomialFlatQubo key byte size).linear _=_ at h
  rw [h]
  exact pullback_primary_auxiliary_linear _ _ _ (aesCipherFlatLogicalWires size)
    (polynomialFamilyQubo (aesInverseCipherPolynomialData key byte size)) i

/-- Actual positive attaining diagonal of the full selected structural cipher,
for AES128/192/256. This does not assume or assert the separate global upper bound. -/
theorem aes_structural_selected_inverse34_polynomial_diagonal_attained (size : AesKeySize) :
    ∃ i, (aesStructuralSelectedInverse34PolynomialQubo size).linear i=234808 := by
  obtain ⟨j,hj⟩ := aes_inverse_cipher_polynomial_byte_private_value
    (aesStructuralSelectedKeyPolynomial size) aesStructuralInverse34Polynomial size 0 75
  have hv : aesStructuralInverse34Polynomial.linear (auxIndex 16 125 75)=234808 :=
    aes_structural_inverse34_coefficient_bounds.2.2
  refine ⟨auxIndex _ _ (auxIndex _ _ j),?_⟩
  exact (aes_inverse_cipher_polynomial_flat_private_linear
    (aesStructuralSelectedKeyPolynomial size) aesStructuralInverse34Polynomial size j).trans (hj.trans hv)

end CryptoQUBO
