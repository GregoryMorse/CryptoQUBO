module
public import CryptoQUBO.PaperSymmetricRealEncoding

@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def inverse34RealReadoutAuxCount (size : AesKeySize) : Nat :=
  aesCipherIntermediateCount size + polynomialFamilyAuxiliaryCount
    (aesInverseCipherPolynomialData (aesStructuralSelectedKeyPolynomial size)
      aesStructuralInverse34Polynomial size)

def inverse34RealReadoutClaims (size : AesKeySize) : Prop :=
  let energy := fun (x : Assignment (aesCipherExternalCount size))
      (s : Assignment (inverse34RealReadoutAuxCount size)) =>
    paperSymmetricRealJoinedEnergy (aesStructuralSelectedInverse34PolynomialQubo size) x s
  RealEncodes energy (AesCipherExternalEncryptGraph size) ∧
    RealEncodes energy (AesCipherExternalDecryptGraph size)

theorem inverse34_real_readout_transport (size : AesKeySize) {a : Nat}
    (q : Quadratic (aesCipherExternalCount size + a))
    (width : a = inverse34RealReadoutAuxCount size)
    (layout : HEq q (aesStructuralSelectedInverse34PolynomialQubo size)) :
    (let energy := fun (x : Assignment (aesCipherExternalCount size)) (s : Assignment a) =>
       paperSymmetricRealJoinedEnergy q x s
     RealEncodes energy (AesCipherExternalEncryptGraph size) ∧
       RealEncodes energy (AesCipherExternalDecryptGraph size)) ↔
      inverse34RealReadoutClaims size := by
  cases width
  cases eq_of_heq layout
  rfl

theorem inverse34_real_readout_principal_verified (size : AesKeySize) :
    inverse34RealReadoutClaims size :=
  (inverse34_real_readout_transport size (paperInverse34CipherQubo size)
    (congrArg (aesCipherIntermediateCount size + ·)
      (paper_inverse34_cipher_polynomial_auxiliary_count size)).symm
    (paper_inverse34_cipher_structural_polynomial size).symm).mp
    ⟨paper_inverse34_cipher_real_encodes_encrypt size, paper_inverse34_cipher_real_encodes_decrypt size⟩

end CryptoQUBO
