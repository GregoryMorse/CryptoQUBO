module
public import CryptoQUBO.AesGenericCipherFlatQubo
public import CryptoQUBO.AesTowerCipherQuboFamily
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO
variable (byte : AesTowerForwardByteCertificate)

def aesTowerCipherReindexedQubo (size : AesKeySize) :
    Quadratic ((aesCipherExternalCount size+aesCipherIntermediateCount size)+
      constraintFamilyAuxiliaryCount ((aesTowerCipherConstraints byte) size)) :=
  pullbackPrimaryQubo
    (aesCipherExternalCount size+aesCipherIntermediateCount size) (aesCipherLogicalCount size)
    (constraintFamilyAuxiliaryCount ((aesTowerCipherConstraints byte) size))
    (aesCipherFlatLogicalWires size) ((aesTowerCipherQubo byte) size)

theorem aes_tower_cipher_reindexed_qubo_encodes (size : AesKeySize) :
    Encodes
      (fun (v : Assignment (aesCipherExternalCount size+aesCipherIntermediateCount size))
        (s : Assignment (constraintFamilyAuxiliaryCount ((aesTowerCipherConstraints byte) size))) =>
        ((aesTowerCipherReindexedQubo byte) size).eval (joinAssignment v s))
      (fun v => AesCipherTraceGraph size (aesCipherUnflattenLogical size v)) :=
  pullback_primary_encodes
    (aesCipherExternalCount size+aesCipherIntermediateCount size) (aesCipherLogicalCount size)
    (constraintFamilyAuxiliaryCount ((aesTowerCipherConstraints byte) size))
    (aesCipherFlatLogicalWires size) ((aesTowerCipherQubo byte) size) (AesCipherTraceGraph size)
    ((aes_tower_cipher_qubo_encodes_trace byte) size)

def aesTowerCipherFlatQubo (size : AesKeySize) :
    Quadratic (aesCipherExternalCount size+
      (aesCipherIntermediateCount size+
        constraintFamilyAuxiliaryCount ((aesTowerCipherConstraints byte) size))) :=
  existentialPrimaryQubo (aesCipherExternalCount size) (aesCipherIntermediateCount size)
    (constraintFamilyAuxiliaryCount ((aesTowerCipherConstraints byte) size))
    ((aesTowerCipherReindexedQubo byte) size)

theorem aes_tower_cipher_flat_qubo_eval (size : AesKeySize)
    (x : Assignment (aesCipherExternalCount size))
    (r : Assignment (aesCipherIntermediateCount size))
    (s : Assignment (constraintFamilyAuxiliaryCount ((aesTowerCipherConstraints byte) size))) :
    ((aesTowerCipherFlatQubo byte) size).eval (joinAssignment x (joinAssignment r s))=
      ((aesTowerCipherQubo byte) size).eval
        (joinAssignment (aesCipherUnflattenLogical size (joinAssignment x r)) s) := by
  rw [aesTowerCipherFlatQubo,existential_primary_qubo_eval,
    aesTowerCipherReindexedQubo,pullback_primary_qubo_eval]
  rfl

theorem aes_tower_cipher_flat_qubo_encodes_trace_projection (size : AesKeySize) :
    Encodes
      (fun (x : Assignment (aesCipherExternalCount size))
        (s : Assignment (aesCipherIntermediateCount size+
          constraintFamilyAuxiliaryCount ((aesTowerCipherConstraints byte) size))) =>
        ((aesTowerCipherFlatQubo byte) size).eval (joinAssignment x s))
      (fun x => ∃ r : Assignment (aesCipherIntermediateCount size),
        AesCipherTraceGraph size (aesCipherUnflattenLogical size (joinAssignment x r))) :=
  existential_primary_encodes (aesCipherExternalCount size) (aesCipherIntermediateCount size)
    (constraintFamilyAuxiliaryCount ((aesTowerCipherConstraints byte) size))
    ((aesTowerCipherReindexedQubo byte) size)
    (fun v => AesCipherTraceGraph size (aesCipherUnflattenLogical size v))
    ((aes_tower_cipher_reindexed_qubo_encodes byte) size)

theorem aes_tower_cipher_flat_qubo_global_nonnegative (size : AesKeySize)
    (z : Assignment (aesCipherExternalCount size+
      (aesCipherIntermediateCount size+
        constraintFamilyAuxiliaryCount ((aesTowerCipherConstraints byte) size)))) :
    0≤((aesTowerCipherFlatQubo byte) size).eval z := by
  let n := aesCipherExternalCount size
  let a := aesCipherIntermediateCount size+
    constraintFamilyAuxiliaryCount ((aesTowerCipherConstraints byte) size)
  let x : Assignment n := fun i => z (inputIndex n a i)
  let s : Assignment a := fun i => z (auxIndex n a i)
  have hz : joinAssignment x s=z := join_assignment_split n a z
  rw [←hz]
  exact ((aes_tower_cipher_flat_qubo_encodes_trace_projection byte) size).nonnegative x s

theorem aes_tower_cipher_flat_qubo_physical_counts (size : AesKeySize) :
    aesCipherExternalCount size+
      (aesCipherIntermediateCount size+
        constraintFamilyAuxiliaryCount ((aesTowerCipherConstraints byte) size)) =
      match size with | .aes128 => 29488 | .aes192 => 33664 | .aes256 => 40696 := by
  rw [←Nat.add_assoc,aes_cipher_external_intermediate_dimension,
    aes_tower_cipher_qubo_physical_counts]
  rfl

end CryptoQUBO
