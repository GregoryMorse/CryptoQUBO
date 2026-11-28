module
public import CryptoQUBO.AesGenericCipherQuboFamily
public import CryptoQUBO.AesTowerCipherQuboLayout
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO
variable (byte : AesTowerForwardByteCertificate)

def aesTowerCipherRoundConstraints (size : AesKeySize) :
    List (CompiledConstraint (aesCipherLogicalCount size)) :=
  List.ofFn ((aesTowerCipherRoundConstraint byte) size)

theorem aes_tower_cipher_round_constraints_relation (size : AesKeySize)
    (v : Assignment (aesCipherLogicalCount size)) :
    (∀ c ∈ (aesTowerCipherRoundConstraints byte) size, c.relation v) ↔ AesCipherRoundTraceGraph size v := by
  rw [aesTowerCipherRoundConstraints,constraint_family_of_fn_relation]
  exact forall_congr' (fun round => (aes_tower_cipher_round_constraint_relation byte) size v round)

def aesTowerCipherConstraints (size : AesKeySize) :
    List (CompiledConstraint (aesCipherLogicalCount size)) :=
  aesCipherKeyConstraints (a:=94) byte.qubo
    byte.encodes size ++ (aesTowerCipherRoundConstraints byte) size

theorem aes_tower_cipher_constraints_relation (size : AesKeySize)
    (v : Assignment (aesCipherLogicalCount size)) :
    (∀ c ∈ (aesTowerCipherConstraints byte) size, c.relation v) ↔ AesCipherTraceGraph size v := by
  rw [aesTowerCipherConstraints,List.forall_mem_append,
    aes_cipher_key_constraints_relation,aes_tower_cipher_round_constraints_relation]
  rfl

def aesTowerCipherQubo (size : AesKeySize) :
    Quadratic (aesCipherLogicalCount size+
      constraintFamilyAuxiliaryCount ((aesTowerCipherConstraints byte) size)) :=
  constraintFamilyQubo ((aesTowerCipherConstraints byte) size)

theorem aes_tower_cipher_qubo_encodes_trace (size : AesKeySize) :
    Encodes
      (fun (v : Assignment (aesCipherLogicalCount size))
        (s : Assignment (constraintFamilyAuxiliaryCount ((aesTowerCipherConstraints byte) size))) =>
        ((aesTowerCipherQubo byte) size).eval (joinAssignment v s))
      (AesCipherTraceGraph size) := by
  have hc := constraint_family_encodes ((aesTowerCipherConstraints byte) size)
  exact ⟨hc.nonnegative,fun v => (hc.zero_iff v).trans
    ((aes_tower_cipher_constraints_relation byte) size v)⟩

theorem aes_tower_cipher_round_constraint_auxiliary_count (size : AesKeySize)
    (round : Fin (aesRoundCount size+1)) :
    (aesTowerCipherRoundConstraint byte size round).auxiliaryCount =
      if round.val=0 then 128
      else if round.val=aesRoundCount size then 1760 else 2144 := by
  change (aesTowerCipherRoundLocalConstraint byte size round).auxiliaryCount=_
  by_cases h0 : round.val=0
  · simp only [aesTowerCipherRoundLocalConstraint,ite_eq_left h0]
    rfl
  · by_cases hl : round.val=aesRoundCount size
    · simp only [aesTowerCipherRoundLocalConstraint,ite_eq_right h0,ite_eq_left hl]
      rfl
    · simp only [aesTowerCipherRoundLocalConstraint,ite_eq_right h0,ite_eq_right hl]
      rfl

theorem aes_tower_cipher_round_constraints_auxiliary_count (size : AesKeySize) :
    constraintFamilyAuxiliaryCount ((aesTowerCipherRoundConstraints byte) size)=
      128+(aesRoundCount size-1)*2144+1760 := by
  rw [constraint_family_auxiliary_count,aesTowerCipherRoundConstraints,List.map_ofFn]
  simp only [Function.comp_def,aes_tower_cipher_round_constraint_auxiliary_count]
  cases size <;> decide +kernel

theorem aes_tower_cipher_qubo_physical_counts (size : AesKeySize) :
    aesCipherLogicalCount size+
      constraintFamilyAuxiliaryCount ((aesTowerCipherConstraints byte) size) =
      match size with | .aes128 => 29488 | .aes192 => 33664 | .aes256 => 40696 := by
  rw [aesTowerCipherConstraints,aes_cipher_constraint_append_auxiliary_count,
    aes_cipher_key_constraints_auxiliary_count,aes_key_schedule_auxiliary_count_formula,
    aes_tower_cipher_round_constraints_auxiliary_count]
  cases size <;> rfl

end CryptoQUBO
