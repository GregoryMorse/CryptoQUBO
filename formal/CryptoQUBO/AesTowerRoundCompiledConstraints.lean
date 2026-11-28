module
public import CryptoQUBO.AesGenericRoundCompiledConstraints
public import CryptoQUBO.AesTowerNormalRoundQuboSemantics
public import CryptoQUBO.AesTowerLastRoundQubo
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO
variable (byte : AesTowerForwardByteCertificate)

def aesTowerNormalRoundConstraint : CompiledConstraint 384 where
  auxiliaryCount := 2144
  qubo := (aesTowerNormalRoundQubo byte)
  relation := aesTripleStateGraph aesNormalRoundLsbReference
  certificate := aes_triple_state_qubo_encodes_logical (a:=2144) (aesTowerNormalRoundQubo byte)
    aesNormalRoundLsbReference (aes_tower_normal_round_flat_encodes_bits byte)

def aesTowerLastRoundConstraint : CompiledConstraint 384 where
  auxiliaryCount := 1760
  qubo := (aesTowerLastRoundQubo byte)
  relation := aesTripleStateGraph aesLastRoundLsbReference
  certificate := aes_triple_state_qubo_encodes_logical (a:=1760) (aesTowerLastRoundQubo byte)
    aesLastRoundLsbReference (aes_tower_last_round_flat_encodes_bits byte)

theorem aes_tower_normal_round_constraint_relation (input key output : Assignment 128) :
    (aesTowerNormalRoundConstraint byte).relation (aesRoundExternalBits input key output) ↔
      output=aesNormalRoundLsbReference input key :=
  aes_triple_state_graph_join _ input key output

theorem aes_tower_last_round_constraint_relation (input key output : Assignment 128) :
    (aesTowerLastRoundConstraint byte).relation (aesRoundExternalBits input key output) ↔
      output=aesLastRoundLsbReference input key :=
  aes_triple_state_graph_join _ input key output

end CryptoQUBO
