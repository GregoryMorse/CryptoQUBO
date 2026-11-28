module
public import CryptoQUBO.PaperInverse34MetricCorrespondence

@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- The exact auxiliary arity of the selected generator, including the trace wires. -/
def inverse34IntegerTraceAuxCount (size : AesKeySize) : Nat :=
  aesCipherIntermediateCount size + polynomialFamilyAuxiliaryCount
    (aesInverseCipherPolynomialData (aesStructuralSelectedKeyPolynomial size)
      aesStructuralInverse34Polynomial size)

/-- The complete integer trace encoding, with the internal wires existentially projected. -/
def inverse34IntegerTraceClaim (size : AesKeySize) : Prop :=
  Encodes (fun (x : Assignment (aesCipherExternalCount size))
      (s : Assignment (inverse34IntegerTraceAuxCount size)) =>
    (aesStructuralSelectedInverse34PolynomialQubo size).eval (joinAssignment x s))
    (fun x => ∃ r : Assignment (aesCipherIntermediateCount size),
      AesCipherTraceGraph size (aesCipherUnflattenLogical size (joinAssignment x r)))

/-- A representation with the same width and entire polynomial has the same trace claim. -/
theorem inverse34_integer_trace_transport (size : AesKeySize) {a : Nat}
    (q : Quadratic (aesCipherExternalCount size + a))
    (width : a = inverse34IntegerTraceAuxCount size)
    (layout : HEq q (aesStructuralSelectedInverse34PolynomialQubo size)) :
    Encodes (fun (x : Assignment (aesCipherExternalCount size)) (s : Assignment a) =>
      q.eval (joinAssignment x s))
      (fun x => ∃ r : Assignment (aesCipherIntermediateCount size),
        AesCipherTraceGraph size (aesCipherUnflattenLogical size (joinAssignment x r))) ↔
      inverse34IntegerTraceClaim size := by
  cases width
  cases eq_of_heq layout
  rfl

/-- Specialize the transport using the accepted canonical cipher and its exact width. -/
theorem inverse34_integer_trace_principal_verified (size : AesKeySize) :
    inverse34IntegerTraceClaim size :=
  (inverse34_integer_trace_transport size (paperInverse34CipherQubo size)
    (congrArg (aesCipherIntermediateCount size + ·)
      (paper_inverse34_cipher_polynomial_auxiliary_count size)).symm
    (paper_inverse34_cipher_structural_polynomial size).symm).mp
    (paper_inverse34_cipher_qubo_encodes_trace size)

end CryptoQUBO
