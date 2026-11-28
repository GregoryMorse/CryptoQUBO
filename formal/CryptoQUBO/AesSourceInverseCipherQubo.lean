module
public import CryptoQUBO.AesSourceInverseNormalRoundFlatQubo
public import CryptoQUBO.AesSourceInverseLastRoundFlatQubo
public import CryptoQUBO.AesVariableAuxByteCertificate
public import CryptoQUBO.AesGenericRoundCompiledConstraints
public import CryptoQUBO.AesGenericCipherFlatSemantics
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO
variable {keyAux byteAux : Nat} (keyByte : AesVariableAuxByteCertificate keyAux)
  (byte : AesVariableAuxInverseByteCertificate byteAux)

def aesSourceInverseNormalRoundConstraint : CompiledConstraint 384 where
  auxiliaryCount := 256+((byteAux*16+512)+128)
  qubo := aesSourceInverseNormalRoundQubo byte
  relation := aesTripleStateGraph aesNormalRoundLsbReference
  certificate := aes_triple_state_qubo_encodes_logical (aesSourceInverseNormalRoundQubo byte)
    aesNormalRoundLsbReference (aes_source_inverse_normal_round_flat_encodes_bits byte)

def aesSourceInverseLastRoundConstraint : CompiledConstraint 384 where
  auxiliaryCount := 128+(byteAux*16+128)
  qubo := aesSourceInverseLastRoundQubo byte
  relation := aesTripleStateGraph aesLastRoundLsbReference
  certificate := aes_triple_state_qubo_encodes_logical (aesSourceInverseLastRoundQubo byte)
    aesLastRoundLsbReference (aes_source_inverse_last_round_flat_encodes_bits byte)

theorem aes_source_inverse_normal_round_constraint_relation (input key output : Assignment 128) :
    (aesSourceInverseNormalRoundConstraint byte).relation (aesRoundExternalBits input key output) ↔
      output=aesNormalRoundLsbReference input key :=
  aes_triple_state_graph_join _ input key output

theorem aes_source_inverse_last_round_constraint_relation (input key output : Assignment 128) :
    (aesSourceInverseLastRoundConstraint byte).relation (aesRoundExternalBits input key output) ↔
      output=aesLastRoundLsbReference input key :=
  aes_triple_state_graph_join _ input key output


def aesSourceInverseCipherRoundLocalConstraint (size : AesKeySize) (round : Fin (aesRoundCount size+1)) :
    CompiledConstraint 384 :=
  if round.val=0 then aesInitialAddRoundKeyConstraint
  else if round.val=aesRoundCount size then (aesSourceInverseLastRoundConstraint byte)
  else (aesSourceInverseNormalRoundConstraint byte)

def aesSourceInverseCipherRoundConstraint (size : AesKeySize) (round : Fin (aesRoundCount size+1)) :
    CompiledConstraint (aesCipherLogicalCount size) :=
  pullbackCompiledConstraint (aesCipherRoundWires size round)
    ((aesSourceInverseCipherRoundLocalConstraint byte) size round)

theorem aes_source_inverse_cipher_round_constraint_relation (size : AesKeySize)
    (v : Assignment (aesCipherLogicalCount size)) (round : Fin (aesRoundCount size+1)) :
    ((aesSourceInverseCipherRoundConstraint byte) size round).relation v ↔
      AesCipherRoundBitRelation size round
        (aesCipherStateSlice size v (aesCipherRoundInputSlot size round))
        (aesKeyScheduleRoundBits size (aesCipherKeyBits size v) round)
        (aesCipherStateSlice size v (aesCipherRoundOutputSlot size round)) := by
  change ((aesSourceInverseCipherRoundLocalConstraint byte) size round).relation
    (fun bit => v (aesCipherRoundWires size round bit)) ↔ _
  rw [aes_cipher_round_wires_assignment]
  by_cases h0 : round.val=0
  · simp only [aesSourceInverseCipherRoundLocalConstraint,AesCipherRoundBitRelation,ite_eq_left h0,
      aes_initial_add_round_key_constraint_relation]
  · by_cases hl : round.val=aesRoundCount size
    · simp only [aesSourceInverseCipherRoundLocalConstraint,AesCipherRoundBitRelation,ite_eq_right h0,
        ite_eq_left hl,aes_source_inverse_last_round_constraint_relation]
    · simp only [aesSourceInverseCipherRoundLocalConstraint,AesCipherRoundBitRelation,ite_eq_right h0,
        ite_eq_right hl,aes_source_inverse_normal_round_constraint_relation]



def aesSourceInverseCipherRoundConstraints (size : AesKeySize) :
    List (CompiledConstraint (aesCipherLogicalCount size)) :=
  List.ofFn ((aesSourceInverseCipherRoundConstraint byte) size)

theorem aes_source_inverse_cipher_round_constraints_relation (size : AesKeySize)
    (v : Assignment (aesCipherLogicalCount size)) :
    (∀ c ∈ (aesSourceInverseCipherRoundConstraints byte) size, c.relation v) ↔ AesCipherRoundTraceGraph size v := by
  rw [aesSourceInverseCipherRoundConstraints,constraint_family_of_fn_relation]
  exact forall_congr' (fun round => (aes_source_inverse_cipher_round_constraint_relation byte) size v round)

def aesSourceInverseCipherConstraints (size : AesKeySize) :
    List (CompiledConstraint (aesCipherLogicalCount size)) :=
  aesCipherKeyConstraints (a:=keyAux) keyByte.qubo
    keyByte.encodes size ++ (aesSourceInverseCipherRoundConstraints byte) size

theorem aes_source_inverse_cipher_constraints_relation (size : AesKeySize)
    (v : Assignment (aesCipherLogicalCount size)) :
    (∀ c ∈ (aesSourceInverseCipherConstraints keyByte byte) size, c.relation v) ↔ AesCipherTraceGraph size v := by
  rw [aesSourceInverseCipherConstraints,List.forall_mem_append,
    aes_cipher_key_constraints_relation,aes_source_inverse_cipher_round_constraints_relation]
  rfl

def aesSourceInverseCipherQubo (size : AesKeySize) :
    Quadratic (aesCipherLogicalCount size+
      constraintFamilyAuxiliaryCount ((aesSourceInverseCipherConstraints keyByte byte) size)) :=
  constraintFamilyQubo ((aesSourceInverseCipherConstraints keyByte byte) size)

theorem aes_source_inverse_cipher_qubo_encodes_trace (size : AesKeySize) :
    Encodes
      (fun (v : Assignment (aesCipherLogicalCount size))
        (s : Assignment (constraintFamilyAuxiliaryCount ((aesSourceInverseCipherConstraints keyByte byte) size))) =>
        ((aesSourceInverseCipherQubo keyByte byte) size).eval (joinAssignment v s))
      (AesCipherTraceGraph size) := by
  have hc := constraint_family_encodes ((aesSourceInverseCipherConstraints keyByte byte) size)
  exact ⟨hc.nonnegative,fun v => (hc.zero_iff v).trans
    ((aes_source_inverse_cipher_constraints_relation keyByte byte) size v)⟩



def aesSourceInverseCipherReindexedQubo (size : AesKeySize) :
    Quadratic ((aesCipherExternalCount size+aesCipherIntermediateCount size)+
      constraintFamilyAuxiliaryCount ((aesSourceInverseCipherConstraints keyByte byte) size)) :=
  pullbackPrimaryQubo
    (aesCipherExternalCount size+aesCipherIntermediateCount size) (aesCipherLogicalCount size)
    (constraintFamilyAuxiliaryCount ((aesSourceInverseCipherConstraints keyByte byte) size))
    (aesCipherFlatLogicalWires size) ((aesSourceInverseCipherQubo keyByte byte) size)

theorem aes_source_inverse_cipher_reindexed_qubo_encodes (size : AesKeySize) :
    Encodes
      (fun (v : Assignment (aesCipherExternalCount size+aesCipherIntermediateCount size))
        (s : Assignment (constraintFamilyAuxiliaryCount ((aesSourceInverseCipherConstraints keyByte byte) size))) =>
        ((aesSourceInverseCipherReindexedQubo keyByte byte) size).eval (joinAssignment v s))
      (fun v => AesCipherTraceGraph size (aesCipherUnflattenLogical size v)) :=
  pullback_primary_encodes
    (aesCipherExternalCount size+aesCipherIntermediateCount size) (aesCipherLogicalCount size)
    (constraintFamilyAuxiliaryCount ((aesSourceInverseCipherConstraints keyByte byte) size))
    (aesCipherFlatLogicalWires size) ((aesSourceInverseCipherQubo keyByte byte) size) (AesCipherTraceGraph size)
    ((aes_source_inverse_cipher_qubo_encodes_trace keyByte byte) size)

def aesSourceInverseCipherFlatQubo (size : AesKeySize) :
    Quadratic (aesCipherExternalCount size+
      (aesCipherIntermediateCount size+
        constraintFamilyAuxiliaryCount ((aesSourceInverseCipherConstraints keyByte byte) size))) :=
  existentialPrimaryQubo (aesCipherExternalCount size) (aesCipherIntermediateCount size)
    (constraintFamilyAuxiliaryCount ((aesSourceInverseCipherConstraints keyByte byte) size))
    ((aesSourceInverseCipherReindexedQubo keyByte byte) size)

theorem aes_source_inverse_cipher_flat_qubo_eval (size : AesKeySize)
    (x : Assignment (aesCipherExternalCount size))
    (r : Assignment (aesCipherIntermediateCount size))
    (s : Assignment (constraintFamilyAuxiliaryCount ((aesSourceInverseCipherConstraints keyByte byte) size))) :
    ((aesSourceInverseCipherFlatQubo keyByte byte) size).eval (joinAssignment x (joinAssignment r s))=
      ((aesSourceInverseCipherQubo keyByte byte) size).eval
        (joinAssignment (aesCipherUnflattenLogical size (joinAssignment x r)) s) := by
  rw [aesSourceInverseCipherFlatQubo,existential_primary_qubo_eval,
    aesSourceInverseCipherReindexedQubo,pullback_primary_qubo_eval]
  rfl

theorem aes_source_inverse_cipher_flat_qubo_encodes_trace_projection (size : AesKeySize) :
    Encodes
      (fun (x : Assignment (aesCipherExternalCount size))
        (s : Assignment (aesCipherIntermediateCount size+
          constraintFamilyAuxiliaryCount ((aesSourceInverseCipherConstraints keyByte byte) size))) =>
        ((aesSourceInverseCipherFlatQubo keyByte byte) size).eval (joinAssignment x s))
      (fun x => ∃ r : Assignment (aesCipherIntermediateCount size),
        AesCipherTraceGraph size (aesCipherUnflattenLogical size (joinAssignment x r))) :=
  existential_primary_encodes (aesCipherExternalCount size) (aesCipherIntermediateCount size)
    (constraintFamilyAuxiliaryCount ((aesSourceInverseCipherConstraints keyByte byte) size))
    ((aesSourceInverseCipherReindexedQubo keyByte byte) size)
    (fun v => AesCipherTraceGraph size (aesCipherUnflattenLogical size v))
    ((aes_source_inverse_cipher_reindexed_qubo_encodes keyByte byte) size)

theorem aes_source_inverse_cipher_flat_qubo_global_nonnegative (size : AesKeySize)
    (z : Assignment (aesCipherExternalCount size+
      (aesCipherIntermediateCount size+
        constraintFamilyAuxiliaryCount ((aesSourceInverseCipherConstraints keyByte byte) size)))) :
    0≤((aesSourceInverseCipherFlatQubo keyByte byte) size).eval z := by
  let n := aesCipherExternalCount size
  let a := aesCipherIntermediateCount size+
    constraintFamilyAuxiliaryCount ((aesSourceInverseCipherConstraints keyByte byte) size)
  let x : Assignment n := fun i => z (inputIndex n a i)
  let s : Assignment a := fun i => z (auxIndex n a i)
  have hz : joinAssignment x s=z := join_assignment_split n a z
  rw [←hz]
  exact ((aes_source_inverse_cipher_flat_qubo_encodes_trace_projection keyByte byte) size).nonnegative x s



theorem aes_source_inverse_cipher_flat_qubo_encodes_encrypt (size : AesKeySize) :
    Encodes
      (fun (x : Assignment (aesCipherExternalCount size))
        (s : Assignment (aesCipherIntermediateCount size+
          constraintFamilyAuxiliaryCount ((aesSourceInverseCipherConstraints keyByte byte) size))) =>
        ((aesSourceInverseCipherFlatQubo keyByte byte) size).eval (joinAssignment x s))
      (AesCipherExternalEncryptGraph size) := by
  have he := (aes_source_inverse_cipher_flat_qubo_encodes_trace_projection keyByte byte) size
  exact ⟨he.nonnegative,fun x => (he.zero_iff x).trans
    (aes_cipher_flat_trace_projection_iff_encrypt size x)⟩

theorem aes_source_inverse_cipher_flat_qubo_encodes_decrypt (size : AesKeySize) :
    Encodes
      (fun (x : Assignment (aesCipherExternalCount size))
        (s : Assignment (aesCipherIntermediateCount size+
          constraintFamilyAuxiliaryCount ((aesSourceInverseCipherConstraints keyByte byte) size))) =>
        ((aesSourceInverseCipherFlatQubo keyByte byte) size).eval (joinAssignment x s))
      (AesCipherExternalDecryptGraph size) := by
  have he := (aes_source_inverse_cipher_flat_qubo_encodes_encrypt keyByte byte) size
  exact ⟨he.nonnegative,fun x => (he.zero_iff x).trans
    (aes_cipher_external_encrypt_iff_decrypt size x)⟩

end CryptoQUBO
