module
public import CryptoQUBO.CurrentXorGreedyFixedPoint
public import Mathlib.Data.Nat.BitIndices
public import Mathlib.Data.Nat.Bitwise
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped symmDiff

/-- Exact nonnegative while-loop state: add mask&1, shift right, stop at zero. -/
def currentXorMaskSourceWeight (mask : Nat) : Nat :=
  if zero : mask=0 then 0 else mask%2+currentXorMaskSourceWeight (mask/2)
termination_by mask
decreasing_by exact Nat.div_lt_self (Nat.pos_of_ne_zero zero) (by decide)

theorem current_xor_mask_source_weight_step (mask : Nat) (positive : mask≠0) :
    currentXorMaskSourceWeight mask=
      (mask &&& 1)+currentXorMaskSourceWeight (mask >>> 1) := by
  rw [currentXorMaskSourceWeight,dite_eq_right positive]
  simp only [Nat.and_comm mask 1,Nat.one_and_eq_mod_two,Nat.shiftRight_eq_div_pow,pow_one]

theorem current_xor_mask_source_weight_bitIndices (mask : Nat) :
    currentXorMaskSourceWeight mask=mask.bitIndices.length := by
  induction mask using Nat.strong_induction_on with
  | h mask ih =>
    by_cases zero : mask=0
    · subst mask;simp [currentXorMaskSourceWeight]
    have smaller := Nat.div_lt_self (Nat.pos_of_ne_zero zero) (by decide : 1<2)
    rw [currentXorMaskSourceWeight,dite_eq_right zero,ih (mask/2) smaller]
    have rem := Nat.mod_lt mask (by decide : 0<2)
    by_cases even : mask%2=0
    · have eqn : mask=2*(mask/2) := by omega
      have hb := congrArg (fun n : Nat => n.bitIndices.length) eqn
      simp only [Nat.bitIndices_two_mul,List.length_map] at hb
      rw [hb,even,Nat.zero_add]
    · have odd : mask%2=1 := by omega
      have eqn : mask=2*(mask/2)+1 := by omega
      have hb := congrArg (fun n : Nat => n.bitIndices.length) eqn
      simp only [Nat.bitIndices_two_mul_add_one,List.length_cons,List.length_map] at hb
      rw [hb,odd]
      omega

def currentXorMaskSourceSupport (mask : Nat) : Finset Nat := mask.bitIndices.toFinset

theorem current_xor_mask_source_weight_card (mask : Nat) :
    currentXorMaskSourceWeight mask=(currentXorMaskSourceSupport mask).card := by
  rw [current_xor_mask_source_weight_bitIndices]
  exact (List.toFinset_card_of_nodup Nat.bitIndices_nodup).symm

theorem current_xor_mask_source_support_xor (left right : Nat) :
    currentXorMaskSourceSupport (left ^^^ right)=
      currentXorMaskSourceSupport left ∆ currentXorMaskSourceSupport right := by
  ext bit
  simp only [currentXorMaskSourceSupport,List.mem_toFinset,Nat.mem_bitIndices,
    Nat.testBit_xor,Finset.mem_symmDiff]
  cases left.testBit bit <;> cases right.testBit bit <;> decide

theorem current_xor_mask_source_support_and (left right : Nat) :
    currentXorMaskSourceSupport (left &&& right)=
      currentXorMaskSourceSupport left ∩ currentXorMaskSourceSupport right := by
  ext bit
  simp only [currentXorMaskSourceSupport,List.mem_toFinset,Nat.mem_bitIndices,
    Nat.testBit_and,Finset.mem_inter]
  cases left.testBit bit <;> cases right.testBit bit <;> decide

theorem current_xor_mask_source_output_cancel (mask output : Nat) :
    currentXorMaskSourceSupport (mask ^^^ 2^output)=
      currentXorMaskSourceSupport mask ∆ {output} := by
  rw [current_xor_mask_source_support_xor]
  simp [currentXorMaskSourceSupport]

end CryptoQUBO
