module
public import CryptoQUBO.AesGenericNormalRoundQuboCore
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

theorem join_assignment_assoc_at {n a b : Nat} (x : Assignment n)
    (y : Assignment a) (z : Assignment b) (i : Fin ((n+a)+b)) :
    joinAssignment (joinAssignment x y) z i =
      joinAssignment x (joinAssignment y z) (Fin.cast (Nat.add_assoc n a b) i) := by
  by_cases hi : i.val<n
  · have hna : i.val<n+a := by omega
    simp only [joinAssignment,Fin.val_cast,
      dite_eq_left hi,dite_eq_left hna]
  · by_cases hna : i.val<n+a
    · have ha : i.val-n<a := by omega
      simp only [joinAssignment,Fin.val_cast,
        dite_eq_right hi,dite_eq_left hna,dite_eq_left ha]
    · have ha : ¬i.val-n<a := by omega
      simp only [joinAssignment,Fin.val_cast,
        dite_eq_right hi,dite_eq_right hna,dite_eq_right ha]
      congr 1
      apply Fin.ext
      change i.val-(n+a)=i.val-n-a
      omega

def aesRoundBitStates (input key output sub mixed : Assignment 128) :
    Fin 5 → Assignment 128 :=
  fun slot => match slot.val with
    | 0 => input | 1 => key | 2 => output | 3 => sub | _ => mixed

set_option maxRecDepth 4096 in
theorem aes_round_state_pack_bit_states (input key output sub mixed : Assignment 128) :
    aesRoundStatePack (aesRoundBitStates input key output sub mixed) =
      joinAssignment (joinAssignment (joinAssignment input key) output)
        (joinAssignment sub mixed) := by
  funext i
  have hi := i.isLt
  by_cases h0 : i.val<128
  · have hs : i.val/128=0 := by omega
    have hm : i.val%128=i.val := by omega
    have h384 : i.val<384 := by omega
    have h256 : i.val<256 := by omega
    simp only [aesRoundStatePack,aesRoundStateSlot,aesRoundStateBit,
      aesRoundBitStates,Fin.val_mk,hs,hm,joinAssignment,
      dite_eq_left h384,dite_eq_left h256,dite_eq_left h0]
  · by_cases h1 : i.val<256
    · have hs : i.val/128=1 := by omega
      have hm : i.val%128=i.val-128 := by omega
      have h384 : i.val<384 := by omega
      simp only [aesRoundStatePack,aesRoundStateSlot,aesRoundStateBit,
        aesRoundBitStates,Fin.val_mk,hs,hm,joinAssignment,
        dite_eq_left h384,dite_eq_left h1,dite_eq_right h0]
    · by_cases h2 : i.val<384
      · have hs : i.val/128=2 := by omega
        have hm : i.val%128=i.val-256 := by omega
        simp only [aesRoundStatePack,aesRoundStateSlot,aesRoundStateBit,
          aesRoundBitStates,Fin.val_mk,hs,hm,joinAssignment,
          dite_eq_left h2,dite_eq_right h1]
      · by_cases h3 : i.val<512
        · have hs : i.val/128=3 := by omega
          have hm : i.val%128=i.val-384 := by omega
          have ht : i.val-384<128 := by omega
          simp only [aesRoundStatePack,aesRoundStateSlot,aesRoundStateBit,
            aesRoundBitStates,Fin.val_mk,hs,hm,joinAssignment,
            dite_eq_right h2,dite_eq_left ht]
        · have hs : i.val/128=4 := by omega
          have hm : i.val%128=i.val-512 := by omega
          have ht : ¬i.val-384<128 := by omega
          simp only [aesRoundStatePack,aesRoundStateSlot,aesRoundStateBit,
            aesRoundBitStates,Fin.val_mk,hs,hm,joinAssignment,
            dite_eq_right h2,dite_eq_right ht]
          congr 1


def aesRoundExternalAssignment (input key output : AesState) : Assignment 384 :=
  joinAssignment (joinAssignment (aesRectLsbAssignment input)
    (aesRectLsbAssignment key)) (aesRectLsbAssignment output)

theorem aes_normal_round_logical_assignment_flat (input key output sub mixed : AesState) :
    aesNormalRoundLogicalAssignment
      (aesNormalRoundConstraintStates input key output sub mixed) =
        joinAssignment (aesRoundExternalAssignment input key output)
          (joinAssignment (aesRectLsbAssignment sub) (aesRectLsbAssignment mixed)) := by
  have h : (fun slot => aesRectLsbAssignment
      (aesNormalRoundConstraintStates input key output sub mixed slot)) =
        aesRoundBitStates (aesRectLsbAssignment input) (aesRectLsbAssignment key)
          (aesRectLsbAssignment output) (aesRectLsbAssignment sub)
          (aesRectLsbAssignment mixed) := by
    funext slot
    have hs : slot.val=0 ∨ slot.val=1 ∨ slot.val=2 ∨ slot.val=3 ∨ slot.val=4 := by
      have hlt := slot.isLt
      omega
    rcases hs with h|h|h|h|h <;>
      simp only [aesNormalRoundConstraintStates,aesRoundBitStates,h]
  rw [aesNormalRoundLogicalAssignment,h,aes_round_state_pack_bit_states]
  rfl

theorem aes_normal_round_flat_assignment_assoc (external : Assignment 384)
    (intermediate : Assignment 256) (aux : Assignment 2384) :
    joinAssignment (joinAssignment external intermediate) aux =
      joinAssignment external (joinAssignment intermediate aux) := by
  funext i
  exact join_assignment_assoc_at external intermediate aux i

end CryptoQUBO
