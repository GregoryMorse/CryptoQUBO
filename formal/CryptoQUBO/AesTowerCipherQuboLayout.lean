module
public import CryptoQUBO.AesGenericCipherQuboLayout
public import CryptoQUBO.AesTowerRoundCompiledConstraints
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO
variable (byte : AesTowerForwardByteCertificate)

def aesTowerCipherRoundLocalConstraint (size : AesKeySize) (round : Fin (aesRoundCount size+1)) :
    CompiledConstraint 384 :=
  if round.val=0 then aesInitialAddRoundKeyConstraint
  else if round.val=aesRoundCount size then (aesTowerLastRoundConstraint byte)
  else (aesTowerNormalRoundConstraint byte)

def aesTowerCipherRoundConstraint (size : AesKeySize) (round : Fin (aesRoundCount size+1)) :
    CompiledConstraint (aesCipherLogicalCount size) :=
  pullbackCompiledConstraint (aesCipherRoundWires size round)
    ((aesTowerCipherRoundLocalConstraint byte) size round)

theorem aes_tower_cipher_round_constraint_relation (size : AesKeySize)
    (v : Assignment (aesCipherLogicalCount size)) (round : Fin (aesRoundCount size+1)) :
    ((aesTowerCipherRoundConstraint byte) size round).relation v ↔
      AesCipherRoundBitRelation size round
        (aesCipherStateSlice size v (aesCipherRoundInputSlot size round))
        (aesKeyScheduleRoundBits size (aesCipherKeyBits size v) round)
        (aesCipherStateSlice size v (aesCipherRoundOutputSlot size round)) := by
  change ((aesTowerCipherRoundLocalConstraint byte) size round).relation
    (fun bit => v (aesCipherRoundWires size round bit)) ↔ _
  rw [aes_cipher_round_wires_assignment]
  by_cases h0 : round.val=0
  · simp only [aesTowerCipherRoundLocalConstraint,AesCipherRoundBitRelation,ite_eq_left h0,
      aes_initial_add_round_key_constraint_relation]
  · by_cases hl : round.val=aesRoundCount size
    · simp only [aesTowerCipherRoundLocalConstraint,AesCipherRoundBitRelation,ite_eq_right h0,
        ite_eq_left hl,aes_tower_last_round_constraint_relation]
    · simp only [aesTowerCipherRoundLocalConstraint,AesCipherRoundBitRelation,ite_eq_right h0,
        ite_eq_right hl,aes_tower_normal_round_constraint_relation]

end CryptoQUBO
