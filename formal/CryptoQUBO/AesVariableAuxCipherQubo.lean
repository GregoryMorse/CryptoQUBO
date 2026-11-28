module
public import CryptoQUBO.AesVariableAuxNormalRoundFlatQubo
public import CryptoQUBO.AesVariableAuxLastRoundFlatQubo
public import CryptoQUBO.AesGenericRoundCompiledConstraints
public import CryptoQUBO.AesGenericCipherFlatSemantics
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO
variable {byteAux : Nat} (byte : AesVariableAuxByteCertificate byteAux)

def aesVariableAuxNormalRoundConstraint : CompiledConstraint 384 where
  auxiliaryCount := 256+((byteAux*16+256)+128)
  qubo := aesVariableAuxNormalRoundQubo byte
  relation := aesTripleStateGraph aesNormalRoundLsbReference
  certificate := aes_triple_state_qubo_encodes_logical (aesVariableAuxNormalRoundQubo byte)
    aesNormalRoundLsbReference (aes_variable_aux_normal_round_flat_encodes_bits byte)

def aesVariableAuxLastRoundConstraint : CompiledConstraint 384 where
  auxiliaryCount := 128+(byteAux*16+128)
  qubo := aesVariableAuxLastRoundQubo byte
  relation := aesTripleStateGraph aesLastRoundLsbReference
  certificate := aes_triple_state_qubo_encodes_logical (aesVariableAuxLastRoundQubo byte)
    aesLastRoundLsbReference (aes_variable_aux_last_round_flat_encodes_bits byte)

theorem aes_variable_aux_normal_round_constraint_relation (input key output : Assignment 128) :
    (aesVariableAuxNormalRoundConstraint byte).relation (aesRoundExternalBits input key output) ↔
      output=aesNormalRoundLsbReference input key :=
  aes_triple_state_graph_join _ input key output

theorem aes_variable_aux_last_round_constraint_relation (input key output : Assignment 128) :
    (aesVariableAuxLastRoundConstraint byte).relation (aesRoundExternalBits input key output) ↔
      output=aesLastRoundLsbReference input key :=
  aes_triple_state_graph_join _ input key output


def aesVariableAuxCipherRoundLocalConstraint (size : AesKeySize) (round : Fin (aesRoundCount size+1)) :
    CompiledConstraint 384 :=
  if round.val=0 then aesInitialAddRoundKeyConstraint
  else if round.val=aesRoundCount size then (aesVariableAuxLastRoundConstraint byte)
  else (aesVariableAuxNormalRoundConstraint byte)

def aesVariableAuxCipherRoundConstraint (size : AesKeySize) (round : Fin (aesRoundCount size+1)) :
    CompiledConstraint (aesCipherLogicalCount size) :=
  pullbackCompiledConstraint (aesCipherRoundWires size round)
    ((aesVariableAuxCipherRoundLocalConstraint byte) size round)

theorem aes_variable_aux_cipher_round_constraint_relation (size : AesKeySize)
    (v : Assignment (aesCipherLogicalCount size)) (round : Fin (aesRoundCount size+1)) :
    ((aesVariableAuxCipherRoundConstraint byte) size round).relation v ↔
      AesCipherRoundBitRelation size round
        (aesCipherStateSlice size v (aesCipherRoundInputSlot size round))
        (aesKeyScheduleRoundBits size (aesCipherKeyBits size v) round)
        (aesCipherStateSlice size v (aesCipherRoundOutputSlot size round)) := by
  change ((aesVariableAuxCipherRoundLocalConstraint byte) size round).relation
    (fun bit => v (aesCipherRoundWires size round bit)) ↔ _
  rw [aes_cipher_round_wires_assignment]
  by_cases h0 : round.val=0
  · simp only [aesVariableAuxCipherRoundLocalConstraint,AesCipherRoundBitRelation,ite_eq_left h0,
      aes_initial_add_round_key_constraint_relation]
  · by_cases hl : round.val=aesRoundCount size
    · simp only [aesVariableAuxCipherRoundLocalConstraint,AesCipherRoundBitRelation,ite_eq_right h0,
        ite_eq_left hl,aes_variable_aux_last_round_constraint_relation]
    · simp only [aesVariableAuxCipherRoundLocalConstraint,AesCipherRoundBitRelation,ite_eq_right h0,
        ite_eq_right hl,aes_variable_aux_normal_round_constraint_relation]



def aesVariableAuxCipherRoundConstraints (size : AesKeySize) :
    List (CompiledConstraint (aesCipherLogicalCount size)) :=
  List.ofFn ((aesVariableAuxCipherRoundConstraint byte) size)

theorem aes_variable_aux_cipher_round_constraints_relation (size : AesKeySize)
    (v : Assignment (aesCipherLogicalCount size)) :
    (∀ c ∈ (aesVariableAuxCipherRoundConstraints byte) size, c.relation v) ↔ AesCipherRoundTraceGraph size v := by
  rw [aesVariableAuxCipherRoundConstraints,constraint_family_of_fn_relation]
  exact forall_congr' (fun round => (aes_variable_aux_cipher_round_constraint_relation byte) size v round)

def aesVariableAuxCipherConstraints (size : AesKeySize) :
    List (CompiledConstraint (aesCipherLogicalCount size)) :=
  aesCipherKeyConstraints (a:=byteAux) byte.qubo
    byte.encodes size ++ (aesVariableAuxCipherRoundConstraints byte) size

theorem aes_variable_aux_cipher_constraints_relation (size : AesKeySize)
    (v : Assignment (aesCipherLogicalCount size)) :
    (∀ c ∈ (aesVariableAuxCipherConstraints byte) size, c.relation v) ↔ AesCipherTraceGraph size v := by
  rw [aesVariableAuxCipherConstraints,List.forall_mem_append,
    aes_cipher_key_constraints_relation,aes_variable_aux_cipher_round_constraints_relation]
  rfl

def aesVariableAuxCipherQubo (size : AesKeySize) :
    Quadratic (aesCipherLogicalCount size+
      constraintFamilyAuxiliaryCount ((aesVariableAuxCipherConstraints byte) size)) :=
  constraintFamilyQubo ((aesVariableAuxCipherConstraints byte) size)

theorem aes_variable_aux_cipher_qubo_encodes_trace (size : AesKeySize) :
    Encodes
      (fun (v : Assignment (aesCipherLogicalCount size))
        (s : Assignment (constraintFamilyAuxiliaryCount ((aesVariableAuxCipherConstraints byte) size))) =>
        ((aesVariableAuxCipherQubo byte) size).eval (joinAssignment v s))
      (AesCipherTraceGraph size) := by
  have hc := constraint_family_encodes ((aesVariableAuxCipherConstraints byte) size)
  exact ⟨hc.nonnegative,fun v => (hc.zero_iff v).trans
    ((aes_variable_aux_cipher_constraints_relation byte) size v)⟩



def aesVariableAuxCipherReindexedQubo (size : AesKeySize) :
    Quadratic ((aesCipherExternalCount size+aesCipherIntermediateCount size)+
      constraintFamilyAuxiliaryCount ((aesVariableAuxCipherConstraints byte) size)) :=
  pullbackPrimaryQubo
    (aesCipherExternalCount size+aesCipherIntermediateCount size) (aesCipherLogicalCount size)
    (constraintFamilyAuxiliaryCount ((aesVariableAuxCipherConstraints byte) size))
    (aesCipherFlatLogicalWires size) ((aesVariableAuxCipherQubo byte) size)

theorem aes_variable_aux_cipher_reindexed_qubo_encodes (size : AesKeySize) :
    Encodes
      (fun (v : Assignment (aesCipherExternalCount size+aesCipherIntermediateCount size))
        (s : Assignment (constraintFamilyAuxiliaryCount ((aesVariableAuxCipherConstraints byte) size))) =>
        ((aesVariableAuxCipherReindexedQubo byte) size).eval (joinAssignment v s))
      (fun v => AesCipherTraceGraph size (aesCipherUnflattenLogical size v)) :=
  pullback_primary_encodes
    (aesCipherExternalCount size+aesCipherIntermediateCount size) (aesCipherLogicalCount size)
    (constraintFamilyAuxiliaryCount ((aesVariableAuxCipherConstraints byte) size))
    (aesCipherFlatLogicalWires size) ((aesVariableAuxCipherQubo byte) size) (AesCipherTraceGraph size)
    ((aes_variable_aux_cipher_qubo_encodes_trace byte) size)

def aesVariableAuxCipherFlatQubo (size : AesKeySize) :
    Quadratic (aesCipherExternalCount size+
      (aesCipherIntermediateCount size+
        constraintFamilyAuxiliaryCount ((aesVariableAuxCipherConstraints byte) size))) :=
  existentialPrimaryQubo (aesCipherExternalCount size) (aesCipherIntermediateCount size)
    (constraintFamilyAuxiliaryCount ((aesVariableAuxCipherConstraints byte) size))
    ((aesVariableAuxCipherReindexedQubo byte) size)

theorem aes_variable_aux_cipher_flat_qubo_eval (size : AesKeySize)
    (x : Assignment (aesCipherExternalCount size))
    (r : Assignment (aesCipherIntermediateCount size))
    (s : Assignment (constraintFamilyAuxiliaryCount ((aesVariableAuxCipherConstraints byte) size))) :
    ((aesVariableAuxCipherFlatQubo byte) size).eval (joinAssignment x (joinAssignment r s))=
      ((aesVariableAuxCipherQubo byte) size).eval
        (joinAssignment (aesCipherUnflattenLogical size (joinAssignment x r)) s) := by
  rw [aesVariableAuxCipherFlatQubo,existential_primary_qubo_eval,
    aesVariableAuxCipherReindexedQubo,pullback_primary_qubo_eval]
  rfl

theorem aes_variable_aux_cipher_flat_qubo_encodes_trace_projection (size : AesKeySize) :
    Encodes
      (fun (x : Assignment (aesCipherExternalCount size))
        (s : Assignment (aesCipherIntermediateCount size+
          constraintFamilyAuxiliaryCount ((aesVariableAuxCipherConstraints byte) size))) =>
        ((aesVariableAuxCipherFlatQubo byte) size).eval (joinAssignment x s))
      (fun x => ∃ r : Assignment (aesCipherIntermediateCount size),
        AesCipherTraceGraph size (aesCipherUnflattenLogical size (joinAssignment x r))) :=
  existential_primary_encodes (aesCipherExternalCount size) (aesCipherIntermediateCount size)
    (constraintFamilyAuxiliaryCount ((aesVariableAuxCipherConstraints byte) size))
    ((aesVariableAuxCipherReindexedQubo byte) size)
    (fun v => AesCipherTraceGraph size (aesCipherUnflattenLogical size v))
    ((aes_variable_aux_cipher_reindexed_qubo_encodes byte) size)

theorem aes_variable_aux_cipher_flat_qubo_global_nonnegative (size : AesKeySize)
    (z : Assignment (aesCipherExternalCount size+
      (aesCipherIntermediateCount size+
        constraintFamilyAuxiliaryCount ((aesVariableAuxCipherConstraints byte) size)))) :
    0≤((aesVariableAuxCipherFlatQubo byte) size).eval z := by
  let n := aesCipherExternalCount size
  let a := aesCipherIntermediateCount size+
    constraintFamilyAuxiliaryCount ((aesVariableAuxCipherConstraints byte) size)
  let x : Assignment n := fun i => z (inputIndex n a i)
  let s : Assignment a := fun i => z (auxIndex n a i)
  have hz : joinAssignment x s=z := join_assignment_split n a z
  rw [←hz]
  exact ((aes_variable_aux_cipher_flat_qubo_encodes_trace_projection byte) size).nonnegative x s



theorem aes_variable_aux_cipher_flat_qubo_encodes_encrypt (size : AesKeySize) :
    Encodes
      (fun (x : Assignment (aesCipherExternalCount size))
        (s : Assignment (aesCipherIntermediateCount size+
          constraintFamilyAuxiliaryCount ((aesVariableAuxCipherConstraints byte) size))) =>
        ((aesVariableAuxCipherFlatQubo byte) size).eval (joinAssignment x s))
      (AesCipherExternalEncryptGraph size) := by
  have he := (aes_variable_aux_cipher_flat_qubo_encodes_trace_projection byte) size
  exact ⟨he.nonnegative,fun x => (he.zero_iff x).trans
    (aes_cipher_flat_trace_projection_iff_encrypt size x)⟩

theorem aes_variable_aux_cipher_flat_qubo_encodes_decrypt (size : AesKeySize) :
    Encodes
      (fun (x : Assignment (aesCipherExternalCount size))
        (s : Assignment (aesCipherIntermediateCount size+
          constraintFamilyAuxiliaryCount ((aesVariableAuxCipherConstraints byte) size))) =>
        ((aesVariableAuxCipherFlatQubo byte) size).eval (joinAssignment x s))
      (AesCipherExternalDecryptGraph size) := by
  have he := (aes_variable_aux_cipher_flat_qubo_encodes_encrypt byte) size
  exact ⟨he.nonnegative,fun x => (he.zero_iff x).trans
    (aes_cipher_external_encrypt_iff_decrypt size x)⟩

end CryptoQUBO
