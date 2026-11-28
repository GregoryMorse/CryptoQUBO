module
public import CryptoQUBO.PaperSymmetricRealEncoding

@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def inverse34RealTraceAuxCount (size : AesKeySize) : Nat :=
  aesCipherIntermediateCount size + polynomialFamilyAuxiliaryCount
    (aesInverseCipherPolynomialData (aesStructuralSelectedKeyPolynomial size)
      aesStructuralInverse34Polynomial size)

def inverse34RealTraceClaim (size : AesKeySize) : Prop :=
  RealEncodes (fun (x : Assignment (aesCipherExternalCount size))
      (s : Assignment (inverse34RealTraceAuxCount size)) =>
    paperSymmetricRealJoinedEnergy (aesStructuralSelectedInverse34PolynomialQubo size) x s)
    (fun x => ∃ r : Assignment (aesCipherIntermediateCount size),
      AesCipherTraceGraph size (aesCipherUnflattenLogical size (joinAssignment x r)))

theorem inverse34_real_trace_transport (size : AesKeySize) {a : Nat}
    (q : Quadratic (aesCipherExternalCount size + a))
    (width : a = inverse34RealTraceAuxCount size)
    (layout : HEq q (aesStructuralSelectedInverse34PolynomialQubo size)) :
    RealEncodes (fun (x : Assignment (aesCipherExternalCount size)) (s : Assignment a) =>
      paperSymmetricRealJoinedEnergy q x s)
      (fun x => ∃ r : Assignment (aesCipherIntermediateCount size),
        AesCipherTraceGraph size (aesCipherUnflattenLogical size (joinAssignment x r))) ↔
      inverse34RealTraceClaim size := by
  cases width
  cases eq_of_heq layout
  rfl

theorem inverse34_real_trace_principal_verified (size : AesKeySize) :
    inverse34RealTraceClaim size :=
  (inverse34_real_trace_transport size (paperInverse34CipherQubo size)
    (congrArg (aesCipherIntermediateCount size + ·)
      (paper_inverse34_cipher_polynomial_auxiliary_count size)).symm
    (paper_inverse34_cipher_structural_polynomial size).symm).mp
    (paper_inverse34_cipher_real_encodes_trace size)

end CryptoQUBO
