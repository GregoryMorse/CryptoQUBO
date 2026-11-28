module
public import CryptoQUBO.AesGenericCipherQuboLayout
public import CryptoQUBO.AesGenericKeyScheduleCounts
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def aesCipherKeyConstraints {a : Nat} (q : Quadratic (16+a))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) : List (CompiledConstraint (aesCipherLogicalCount size)) :=
  (aesKeyScheduleConstraints q he size).map (pullbackCompiledConstraint
    (inputIndex (aesExpandedWordCount size*32) (aesCipherStateCount size*128)))

theorem aes_cipher_key_constraints_relation {a : Nat} (q : Quadratic (16+a))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) (v : Assignment (aesCipherLogicalCount size)) :
    (∀ c ∈ aesCipherKeyConstraints q he size, c.relation v) ↔
      AesKeyTraceRecurrence size (aesCipherKeyBits size v) := by
  rw [aesCipherKeyConstraints,List.forall_mem_map]
  exact aes_key_schedule_constraints_relation q he size (aesCipherKeyBits size v)

def AesCipherRoundTraceGraph (size : AesKeySize)
    (v : Assignment (aesCipherLogicalCount size)) : Prop :=
  ∀ round : Fin (aesRoundCount size+1), AesCipherRoundBitRelation size round
    (aesCipherStateSlice size v (aesCipherRoundInputSlot size round))
    (aesKeyScheduleRoundBits size (aesCipherKeyBits size v) round)
    (aesCipherStateSlice size v (aesCipherRoundOutputSlot size round))

def AesCipherTraceGraph (size : AesKeySize)
    (v : Assignment (aesCipherLogicalCount size)) : Prop :=
  AesKeyTraceRecurrence size (aesCipherKeyBits size v) ∧ AesCipherRoundTraceGraph size v

theorem aes_cipher_key_constraints_auxiliary_count {a : Nat} (q : Quadratic (16+a))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1)) (size : AesKeySize) :
    constraintFamilyAuxiliaryCount (aesCipherKeyConstraints q he size)=
      constraintFamilyAuxiliaryCount (aesKeyScheduleConstraints q he size) := by
  rw [constraint_family_auxiliary_count,constraint_family_auxiliary_count,
    aesCipherKeyConstraints,List.map_map]
  rfl

theorem aes_cipher_constraint_append_auxiliary_count {n : Nat}
    (left right : List (CompiledConstraint n)) :
    constraintFamilyAuxiliaryCount (left++right)=
      constraintFamilyAuxiliaryCount left+constraintFamilyAuxiliaryCount right := by
  induction left with
  | nil => simp [constraintFamilyAuxiliaryCount]
  | cons c cs ih =>
    simp only [List.cons_append,constraintFamilyAuxiliaryCount,ih,Nat.add_assoc]

end CryptoQUBO
