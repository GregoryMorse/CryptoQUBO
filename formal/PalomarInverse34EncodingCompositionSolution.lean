module
public import CryptoQUBO.PaperSymmetricRealEncoding
public import CryptoQUBO.AesInverseCipherPolynomialData

@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 16384
set_option maxHeartbeats 600000
set_option Elab.async false
namespace CryptoQUBO

/-- The selected forward byte polynomial for the inverse-cipher key schedule. -/
def inverse34SelectedForwardQuboWith (forward0 forward4 : Quadratic (16+94))
    (size : AesKeySize) : Quadratic (16+94) :=
  AesKeySize.casesOn size forward4 forward4 forward0

/-- The full flattened inverse-cipher polynomial, with its three selected byte polynomials
supplied as parameters. The key schedule, round maps, dimensions and clauses are fixed. -/
def inverse34SelectedLayoutQuboWith (forward0 forward4 : Quadratic (16+94))
    (inverse34 : Quadratic (16+125)) (size : AesKeySize) :=
  aesInverseCipherPolynomialFlatQubo (inverse34SelectedForwardQuboWith forward0 forward4 size)
    inverse34 size

/-- Project only the intermediate wires, using the exact paper permutation. -/
def inverse34ProjectedTraceWith (size : AesKeySize)
    (trace : Assignment (aesCipherLogicalCount size) → Prop)
    (x : Assignment (aesCipherExternalCount size)) : Prop :=
  ∃ r : Assignment (aesCipherIntermediateCount size),
    trace (aesCipherUnflattenLogical size (joinAssignment x r))

/-- The selected full integer energy at its exact visible and auxiliary arities. -/
def inverse34PackedEnergyWith (forward0 forward4 : Quadratic (16+94))
    (inverse34 : Quadratic (16+125)) (size : AesKeySize)
    (x : Assignment (aesCipherExternalCount size))
    (s : Assignment (aesCipherIntermediateCount size +
      polynomialFamilyAuxiliaryCount (aesInverseCipherPolynomialData
        (inverse34SelectedForwardQuboWith forward0 forward4 size) inverse34 size))) : Int :=
  (inverse34SelectedLayoutQuboWith forward0 forward4 inverse34 size).eval (joinAssignment x s)

theorem inverse34_flattened_trace_from_exact_constraints
    (forward0 forward4 : Quadratic (16+94)) (inverse34 : Quadratic (16+125)) (size : AesKeySize)
    (cs : List (CompiledConstraint (aesCipherLogicalCount size)))
    (layout : cs.map CompiledConstraint.polynomialData =
      aesInverseCipherPolynomialData (inverse34SelectedForwardQuboWith forward0 forward4 size) inverse34 size)
    (trace : Assignment (aesCipherLogicalCount size) → Prop)
    (semantics : ∀ z, (∀ c ∈ cs, c.relation z) ↔ trace z) :
    Encodes (inverse34PackedEnergyWith forward0 forward4 inverse34 size)
      (inverse34ProjectedTraceWith size trace) := by
  let data := aesInverseCipherPolynomialData
    (inverse34SelectedForwardQuboWith forward0 forward4 size) inverse34 size
  have each := constraint_family_encodes cs
  let familyEncodes (p : (a : Nat) × List (QTerm (aesCipherLogicalCount size+a))) :=
    Encodes (fun x s => (termsCompile p.2).eval (joinAssignment x s)) trace
  have semantic : familyEncodes ⟨constraintFamilyAuxiliaryCount cs, constraintFamilyTerms cs⟩ :=
    ⟨each.nonnegative, fun z => (each.zero_iff z).trans (semantics z)⟩
  have hp := polynomial_family_data_packet cs
  rw [layout] at hp
  have logical :
      Encodes (fun x s => (polynomialFamilyQubo data).eval (joinAssignment x s)) trace :=
    (congrArg familyEncodes hp).mpr semantic
  exact existential_primary_encodes _ _ _ _ _
    (pullback_primary_encodes _ _ _ (aesCipherFlatLogicalWires size) _ trace logical)

theorem inverse34_encoded_trace_readouts {X A : Type} (energy : X → A → Int)
    (trace encrypt decrypt : X → Prop)
    (traceToEncrypt : ∀ x, trace x ↔ encrypt x)
    (encryptToDecrypt : ∀ x, encrypt x ↔ decrypt x)
    (h : Encodes energy trace) :
    Encodes energy encrypt ∧ Encodes energy decrypt :=
  ⟨⟨h.nonnegative, fun x => (h.zero_iff x).trans (traceToEncrypt x)⟩,
   ⟨h.nonnegative, fun x => ((h.zero_iff x).trans (traceToEncrypt x)).trans (encryptToDecrypt x)⟩⟩

theorem inverse34_transport_encoding {n a b : Nat} {q : Quadratic (n+a)} {p : Quadratic (n+b)}
    (width : a = b) (polynomial : HEq q p) (relation : Assignment n → Prop)
    (h : Encodes (fun x s => q.eval (joinAssignment x s)) relation) :
    Encodes (fun x s => p.eval (joinAssignment x s)) relation := by
  cases width
  cases eq_of_heq polynomial
  exact h

private theorem inverse34_selected_forward_qubo (size : AesKeySize) :
    inverse34SelectedForwardQuboWith towerForward0MsbQubo towerForward4MsbQubo size =
      (aesTowerDefaultInverseKeyByteCertificate size).qubo := by
  cases size <;> rfl

theorem inverse34_selected_layout_exact_count (size : AesKeySize) :
    polynomialFamilyAuxiliaryCount (aesInverseCipherPolynomialData (a:=94) (b:=125)
      (inverse34SelectedForwardQuboWith towerForward0MsbQubo towerForward4MsbQubo size)
      paperInverse34ProgramQubo size) =
    constraintFamilyAuxiliaryCount (aesSourceInverseCipherConstraints
      (aesTowerDefaultInverseKeyByteCertificate size) paperInverse34ByteCertificate size) := by
  rw [inverse34_selected_forward_qubo, ← paper_inverse34_cipher_byte_formula]
  exact aes_inverse_cipher_polynomial_auxiliary_count _ _ size

theorem inverse34_selected_layout_exact_qubo (size : AesKeySize) :
    HEq (inverse34SelectedLayoutQuboWith towerForward0MsbQubo towerForward4MsbQubo
      paperInverse34ProgramQubo size) (paperInverse34CipherQubo size) := by
  unfold inverse34SelectedLayoutQuboWith
  rw [inverse34_selected_forward_qubo, ← paper_inverse34_cipher_byte_formula]
  exact aes_inverse_cipher_polynomial_flat_source _ _ size


private theorem selected_compiled_constraints_exact (size : AesKeySize) :
    (aesSourceInverseCipherConstraints (aesTowerDefaultInverseKeyByteCertificate size)
      paperInverse34ByteCertificate size).map CompiledConstraint.polynomialData =
      aesInverseCipherPolynomialData (a:=94) (b:=125)
        (inverse34SelectedForwardQuboWith towerForward0MsbQubo towerForward4MsbQubo size)
        paperInverse34ProgramQubo size := by
  rw [inverse34_selected_forward_qubo, ← paper_inverse34_cipher_byte_formula]
  exact aes_inverse_cipher_polynomial_data _ _ size

theorem inverse34_qubo_encodes_trace_reassembled (size : AesKeySize) :
    Encodes
      (fun (x : Assignment (aesCipherExternalCount size))
        (s : Assignment (aesCipherIntermediateCount size + constraintFamilyAuxiliaryCount
          (aesSourceInverseCipherConstraints (aesTowerDefaultInverseKeyByteCertificate size)
            paperInverse34ByteCertificate size))) =>
        (paperInverse34CipherQubo size).eval (joinAssignment x s))
      (fun x => ∃ r : Assignment (aesCipherIntermediateCount size),
        AesCipherTraceGraph size (aesCipherUnflattenLogical size (joinAssignment x r))) :=
  inverse34_transport_encoding
    (congrArg (aesCipherIntermediateCount size + ·) (inverse34_selected_layout_exact_count size))
    (inverse34_selected_layout_exact_qubo size) _
    (inverse34_flattened_trace_from_exact_constraints towerForward0MsbQubo towerForward4MsbQubo
      paperInverse34ProgramQubo size _ (selected_compiled_constraints_exact size)
      (AesCipherTraceGraph size) (aes_source_inverse_cipher_constraints_relation _ _ size))

private theorem selected_integer_readouts (size : AesKeySize) :
    Encodes (fun x s => (paperInverse34CipherQubo size).eval (joinAssignment x s))
      (AesCipherExternalEncryptGraph size) ∧
    Encodes (fun x s => (paperInverse34CipherQubo size).eval (joinAssignment x s))
      (AesCipherExternalDecryptGraph size) :=
  inverse34_encoded_trace_readouts _ _ _ _
    (aes_cipher_flat_trace_projection_iff_encrypt size)
    (aes_cipher_external_encrypt_iff_decrypt size)
    (inverse34_qubo_encodes_trace_reassembled size)

theorem inverse34_qubo_encodes_encrypt_reassembled (size : AesKeySize) :
    Encodes
      (fun (x : Assignment (aesCipherExternalCount size))
        (s : Assignment (aesCipherIntermediateCount size + constraintFamilyAuxiliaryCount
          (aesSourceInverseCipherConstraints (aesTowerDefaultInverseKeyByteCertificate size)
            paperInverse34ByteCertificate size))) =>
        (paperInverse34CipherQubo size).eval (joinAssignment x s))
      (AesCipherExternalEncryptGraph size) :=
  (selected_integer_readouts size).1

theorem inverse34_qubo_encodes_decrypt_reassembled (size : AesKeySize) :
    Encodes
      (fun (x : Assignment (aesCipherExternalCount size))
        (s : Assignment (aesCipherIntermediateCount size + constraintFamilyAuxiliaryCount
          (aesSourceInverseCipherConstraints (aesTowerDefaultInverseKeyByteCertificate size)
            paperInverse34ByteCertificate size))) =>
        (paperInverse34CipherQubo size).eval (joinAssignment x s))
      (AesCipherExternalDecryptGraph size) :=
  (selected_integer_readouts size).2

theorem inverse34_real_encodes_trace_reassembled (size : AesKeySize) :
    RealEncodes (paperInverse34CipherRealEnergy size)
      (fun x => ∃ r : Assignment (aesCipherIntermediateCount size),
        AesCipherTraceGraph size (aesCipherUnflattenLogical size (joinAssignment x r))) :=
  (paper_symmetric_real_encodes_iff _ _).mpr (inverse34_qubo_encodes_trace_reassembled size)

theorem inverse34_real_encodes_encrypt_reassembled (size : AesKeySize) :
    RealEncodes (paperInverse34CipherRealEnergy size) (AesCipherExternalEncryptGraph size) :=
  (paper_symmetric_real_encodes_iff _ _).mpr (inverse34_qubo_encodes_encrypt_reassembled size)

theorem inverse34_real_encodes_decrypt_reassembled (size : AesKeySize) :
    RealEncodes (paperInverse34CipherRealEnergy size) (AesCipherExternalDecryptGraph size) :=
  (paper_symmetric_real_encodes_iff _ _).mpr (inverse34_qubo_encodes_decrypt_reassembled size)

example : @inverse34_qubo_encodes_trace_reassembled = @paper_inverse34_cipher_qubo_encodes_trace := rfl
example : @inverse34_qubo_encodes_encrypt_reassembled = @paper_inverse34_cipher_qubo_encodes_encrypt := rfl
example : @inverse34_qubo_encodes_decrypt_reassembled = @paper_inverse34_cipher_qubo_encodes_decrypt := rfl
example : @inverse34_real_encodes_trace_reassembled = @paper_inverse34_cipher_real_encodes_trace := rfl
example : @inverse34_real_encodes_encrypt_reassembled = @paper_inverse34_cipher_real_encodes_encrypt := rfl
example : @inverse34_real_encodes_decrypt_reassembled = @paper_inverse34_cipher_real_encodes_decrypt := rfl

end CryptoQUBO
