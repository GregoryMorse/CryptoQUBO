module
public import CryptoQUBO.AesCompilerCoreExistential
public import CryptoQUBO.AesCompilerCoreProjectedRows
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- Actual A2X input and untwisted tower output of the63-auxiliary core. -/
def aesCompilerCorePolynomialByte (a core : AesByte) : Prop :=
  ∃ z : Assignment 79,
    aesCorePhysicalInput z = gf256FromByte (aesBasisApply aesInputColumns0 a) ∧
    aesCorePhysicalOutput z = gf256FromByte core ∧ aesCorePolynomial.eval z = 0

def aesCompilerCorePolynomialTruth (inputs core : Fin 8 → String)
    (value : String → Bool) : Prop :=
  aesCompilerCorePolynomialByte (aesCompilerCoreNamedByte inputs value)
    (aesCompilerCoreNamedByte core value)

/-- Actual S2X input after removing0x63,and X2A output,expressed by its inverse A2X boundary. -/
def aesCompilerCoreInversePolynomialByte (a y : AesByte) : Prop :=
  ∃ z : Assignment 79,
    aesCorePhysicalInput z = gf256FromByte
      (aesBasisApply aesOutputInverseColumns0 (aesByteXor a 99)) ∧
    aesCorePhysicalOutput z = gf256FromByte (aesBasisApply aesInputColumns0 y) ∧
    aesCorePolynomial.eval z = 0

theorem aes_compiler_core_polynomial_byte_iff (a core : AesByte) :
    aesCompilerCorePolynomialByte a core ↔ core = aesCompilerCoreInverseByte a := by
  rw [aesCompilerCorePolynomialByte,aes_core_polynomial_encodes]
  constructor
  · intro h
    have hb := congrArg gf256ToByte h
    simpa only [gf256_coordinate_inverse_other,aesCompilerCoreInverseByte] using hb
  · intro h
    rw [h,aesCompilerCoreInverseByte,gf256_coordinate_inverse]

theorem aes_compiler_core_polynomial_retained (inputs core : Fin 8 → String)
    (value : String → Bool) :
    aesCompilerCorePolynomialTruth inputs core value ↔
      currentAffineRetainedTruth [aesCompilerCoreRetained inputs core] value := by
  rw [aesCompilerCorePolynomialTruth,aes_compiler_core_polynomial_byte_iff,
    aes_compiler_core_retained_truth]

/-- One actual polynomial witness plus the literal X2S/0x63 endpoint. -/
theorem aes_compiler_core_forward_endpoint (a y : AesByte) :
    (∃ core : AesByte, aesCompilerCorePolynomialByte a core ∧
      y = aesCompilerCoreAffineByte core) ↔ y = aesReferenceSbox a := by
  simp only [aes_compiler_core_polynomial_byte_iff]
  constructor
  · rintro ⟨core,hc,hy⟩
    rw [hc,aes_compiler_core_inverse_affine] at hy
    exact hy
  · intro hy
    exact ⟨aesCompilerCoreInverseByte a,rfl,
      hy.trans (aes_compiler_core_inverse_affine a).symm⟩

/-- The same actual core polynomial yields the inverse-S-box endpoint. -/
theorem aes_compiler_core_inverse_endpoint (a y : AesByte) :
    aesCompilerCoreInversePolynomialByte a y ↔ y = aesReferenceInverseSbox a := by
  rw [aesCompilerCoreInversePolynomialByte,aes_core_polynomial_encodes]
  constructor
  · intro h
    have hb := congrArg (fun w => aesBasisApply aesInputInverseColumns0 (gf256ToByte w)) h
    simp only [gf256_coordinate_inverse_other,aes_basis0_input_inverse] at hb
    exact hb.trans (aes_tower_inverse_sbox0_correct a)
  · intro hy
    rw [hy,← aes_tower_inverse_sbox0_correct a]
    change gf256FromByte (aesBasisApply aesInputColumns0
      (aesBasisApply aesInputInverseColumns0 (gf256ToByte (gf256Inv
        (gf256FromByte (aesBasisApply aesOutputInverseColumns0 (aesByteXor a 99))))))) = _
    rw [aes_basis0_input_inverse_other,gf256_coordinate_inverse]

/-- Selected affine rows and the actual nonlinear polynomial share ONE boundary valuation. -/
theorem aes_compiler_core_polynomial_joint_rows (inputs core outputs : Fin 8 → String)
    (value : String → Bool) :
    (aesCompilerCorePolynomialTruth inputs core value ∧
      currentAffineSystemTruth (aesCompilerCoreProjectedRows outputs core) value) ↔
    (aesCompilerCoreNamedByte core value =
      aesCompilerCoreInverseByte (aesCompilerCoreNamedByte inputs value) ∧
      aesCompilerCoreNamedByte outputs value =
        aesReferenceSbox (aesCompilerCoreNamedByte inputs value)) := by
  rw [aes_compiler_core_polynomial_retained,aes_compiler_core_joint_rows]

/-- The total protected projector retains the actual polynomial witness relation.
Aliases and inconsistent boundaries are quantified without independence assumptions. -/
theorem aes_compiler_core_polynomial_protected_projection {α β : Type}
    [LinearOrder α] [LinearOrder β]
    (variableScore : List (Nat × (Finset String × Bool)) → String → α)
    (pivotScore : List (Nat × (Finset String × Bool)) → String →
      (Nat × (Finset String × Bool)) → β)
    (order : LinearOrder String) (preferences : Nat → Option String)
    (inputs core outputs : Fin 8 → String) (referenced protectedNames : List String)
    (value : String → Bool) :
    let groups := [List.ofFn outputs]
    let relations := [aesCompilerCoreRetained inputs core]
    let hidden := currentAffineRetainedHidden groups referenced protectedNames relations
    let result := currentAffineSparseRun variableScore pivotScore hidden.toFinset
      (currentAffineSparseInit (aesCompilerCoreProjectedRows outputs core))
    (aesCompilerCorePolynomialTruth inputs core value ∧
      currentAffineProjectedTruth (currentAffineProjectedReturn order preferences result.2) value) ↔
    ∃ original, (∀ name, name ∉ hidden → original name = value name) ∧
      (∀ name, name ∈ protectedNames → original name = value name) ∧
      aesCompilerCorePolynomialTruth inputs core original ∧
      aesCompilerCoreNamedByte outputs original =
        aesReferenceSbox (aesCompilerCoreNamedByte inputs original) := by
  dsimp only
  simp only [aesCompilerCorePolynomialTruth,aes_compiler_core_polynomial_byte_iff]
  have h := aes_compiler_core_protected_projection variableScore pivotScore order preferences
    inputs core outputs referenced protectedNames value
  dsimp only at h
  rw [aes_compiler_core_retained_truth] at h
  exact h

end CryptoQUBO
