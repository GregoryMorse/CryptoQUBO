module
public import CryptoQUBO.PaperSymmetricRealMetrics
@[expose] public section
set_option autoImplicit false
noncomputable section
namespace CryptoQUBO

/-- Keep the constant and the visible/auxiliary wire split in the real energy. -/
def paperSymmetricRealJoinedEnergy {n a : Nat} (q : Quadratic (n+a))
    (x : Assignment n) (s : Assignment a) : ℝ :=
  (q.constant : ℝ)+realBoolMatrixEnergy (paperSymmetricRealMatrix q) (joinAssignment x s)

theorem paper_symmetric_real_joined_energy {n a : Nat} (q : Quadratic (n+a))
    (x : Assignment n) (s : Assignment a) :
    paperSymmetricRealJoinedEnergy q x s=(q.eval (joinAssignment x s) : ℝ) := by
  unfold paperSymmetricRealJoinedEnergy
  rw [← paper_symmetric_real_matrix_energy,real_integer_quadratic_energy]

/-- Both global nonnegativity and the common zero-witness equivalence transfer. -/
theorem paper_symmetric_real_encodes_iff {n a : Nat} (q : Quadratic (n+a))
    (relation : Assignment n → Prop) :
    RealEncodes (paperSymmetricRealJoinedEnergy q) relation ↔
      Encodes (fun x s => q.eval (joinAssignment x s)) relation := by
  have he : paperSymmetricRealJoinedEnergy q=
      realEnergyOfInt (fun x s => q.eval (joinAssignment x s)) := by
    funext x s
    exact paper_symmetric_real_joined_energy q x s
  rw [he]
  exact real_encodes_int_iff _ _

/-- The same proved real energy for all intended AES key sizes and port orders. -/
def paperInverse34CipherRealEnergy (size : AesKeySize)
    (x : Assignment (aesCipherExternalCount size))
    (s : Assignment (aesCipherIntermediateCount size+constraintFamilyAuxiliaryCount
      (aesSourceInverseCipherConstraints (aesTowerDefaultInverseKeyByteCertificate size)
        paperInverse34ByteCertificate size))) : ℝ :=
  paperSymmetricRealJoinedEnergy (paperInverse34CipherQubo size) x s

theorem paper_inverse34_cipher_real_encodes_encrypt (size : AesKeySize) :
    RealEncodes (paperInverse34CipherRealEnergy size) (AesCipherExternalEncryptGraph size) :=
  (paper_symmetric_real_encodes_iff _ _).mpr (paper_inverse34_cipher_qubo_encodes_encrypt size)

theorem paper_inverse34_cipher_real_encodes_decrypt (size : AesKeySize) :
    RealEncodes (paperInverse34CipherRealEnergy size) (AesCipherExternalDecryptGraph size) :=
  (paper_symmetric_real_encodes_iff _ _).mpr (paper_inverse34_cipher_qubo_encodes_decrypt size)

theorem paper_inverse34_cipher_real_encodes_trace (size : AesKeySize) :
    RealEncodes (paperInverse34CipherRealEnergy size)
      (fun x => ∃ r : Assignment (aesCipherIntermediateCount size),
        AesCipherTraceGraph size (aesCipherUnflattenLogical size (joinAssignment x r))) :=
  (paper_symmetric_real_encodes_iff _ _).mpr (paper_inverse34_cipher_qubo_encodes_trace size)

end CryptoQUBO
