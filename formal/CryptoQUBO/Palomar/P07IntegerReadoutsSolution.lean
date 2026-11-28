module
public import CryptoQUBO.PaperInverse34MetricCorrespondence

@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def inverse34IntegerReadoutAuxCount (size : AesKeySize) : Nat :=
  aesCipherIntermediateCount size + polynomialFamilyAuxiliaryCount
    (aesInverseCipherPolynomialData (aesStructuralSelectedKeyPolynomial size)
      aesStructuralInverse34Polynomial size)

def inverse34IntegerReadoutClaims (size : AesKeySize) : Prop :=
  let energy := fun (x : Assignment (aesCipherExternalCount size))
      (s : Assignment (inverse34IntegerReadoutAuxCount size)) =>
    (aesStructuralSelectedInverse34PolynomialQubo size).eval (joinAssignment x s)
  Encodes energy (AesCipherExternalEncryptGraph size) ∧
    Encodes energy (AesCipherExternalDecryptGraph size)

theorem inverse34_integer_readout_transport (size : AesKeySize) {a : Nat}
    (q : Quadratic (aesCipherExternalCount size + a))
    (width : a = inverse34IntegerReadoutAuxCount size)
    (layout : HEq q (aesStructuralSelectedInverse34PolynomialQubo size)) :
    (let energy := fun (x : Assignment (aesCipherExternalCount size)) (s : Assignment a) =>
       q.eval (joinAssignment x s)
     Encodes energy (AesCipherExternalEncryptGraph size) ∧
       Encodes energy (AesCipherExternalDecryptGraph size)) ↔
      inverse34IntegerReadoutClaims size := by
  cases width
  cases eq_of_heq layout
  rfl

theorem inverse34_integer_readout_principal_verified (size : AesKeySize) :
    inverse34IntegerReadoutClaims size :=
  (inverse34_integer_readout_transport size (paperInverse34CipherQubo size)
    (congrArg (aesCipherIntermediateCount size + ·)
      (paper_inverse34_cipher_polynomial_auxiliary_count size)).symm
    (paper_inverse34_cipher_structural_polynomial size).symm).mp
    ⟨paper_inverse34_cipher_qubo_encodes_encrypt size, paper_inverse34_cipher_qubo_encodes_decrypt size⟩

end CryptoQUBO
