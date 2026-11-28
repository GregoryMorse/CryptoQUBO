module
public import CryptoQUBO.CurrentXorNameMaskCodec
public import Mathlib.Data.Int.Bitwise
public import Mathlib.Data.Nat.Size
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped symmDiff

def currentXorLeastBitIndex (mask : Nat) : Nat :=
  if zero : mask=0 then 0 else
    if mask%2=1 then 0 else 1+currentXorLeastBitIndex (mask/2)
termination_by mask
decreasing_by exact Nat.div_lt_self (Nat.pos_of_ne_zero zero) (by decide)

theorem current_xor_least_bit_index_member (mask : Nat) (nonzero : mask≠0) :
    mask.testBit (currentXorLeastBitIndex mask)=true := by
  induction mask using Nat.strong_induction_on with
  | h mask ih =>
    rw [currentXorLeastBitIndex,dite_eq_right nonzero]
    split
    · next odd => simpa only [Nat.testBit_zero,decide_eq_true_eq] using odd
    · next even =>
      have quotient : mask/2≠0 := by omega
      rw [Nat.add_comm 1,Nat.testBit_succ]
      exact ih (mask/2) (Nat.div_lt_self (Nat.pos_of_ne_zero nonzero) (by decide)) quotient

/-- Literal signed integer AND with negation, before conversion to the nonnegative mask. -/
def currentXorSourceLowBit (mask : Nat) : Nat :=
  (Int.land (mask : Int) (-(mask : Int))).toNat

theorem current_xor_signed_lowbit_exact (mask : Nat) (nonzero : mask≠0) :
    Int.land (mask : Int) (-(mask : Int))=(2^currentXorLeastBitIndex mask : Nat) := by
  induction mask using Nat.strong_induction_on with
  | h mask ih =>
    rw [currentXorLeastBitIndex,dite_eq_right nonzero]
    split
    · next odd =>
      have positive : (mask : Int)=Int.bit true (mask/2 : Nat) := by
        change (mask : Int)=2*(mask/2 : Nat)+1
        omega
      have negative : -(mask : Int)=Int.bit true (Int.negSucc (mask/2)) := by
        change -(mask : Int)=2*Int.negSucc (mask/2)+1
        rw [Int.negSucc_eq]
        omega
      have zero : Nat.ldiff (mask/2) (mask/2)=0 := by
        apply Nat.eq_of_testBit_eq
        intro position
        simp [Nat.testBit_ldiff]
      rw [negative,positive,Int.land_bit]
      change Int.bit true (Nat.ldiff (mask/2) (mask/2) : Int)=_
      simp [zero,Int.bit]
    · next even =>
      have remainder : mask%2=0 := by omega
      have quotient : mask/2≠0 := by omega
      have positive : (mask : Int)=Int.bit false (mask/2 : Nat) := by
        change (mask : Int)=2*(mask/2 : Nat)
        omega
      have negative : -(mask : Int)=Int.bit false (-(mask/2 : Nat) : Int) := by
        change -(mask : Int)=2*(-((mask/2 : Nat) : Int))
        omega
      rw [negative,positive,Int.land_bit,
        ih (mask/2) (Nat.div_lt_self (Nat.pos_of_ne_zero nonzero) (by decide)) quotient]
      simp [Int.bit,pow_add]

theorem current_xor_source_lowbit_power (mask : Nat) (nonzero : mask≠0) :
    currentXorSourceLowBit mask=2^currentXorLeastBitIndex mask := by
  simp only [currentXorSourceLowBit,current_xor_signed_lowbit_exact mask nonzero,Int.toNat_natCast]

theorem current_xor_source_lowbit_index (mask : Nat) (nonzero : mask≠0) :
    (currentXorSourceLowBit mask).size-1=currentXorLeastBitIndex mask := by
  rw [current_xor_source_lowbit_power mask nonzero,Nat.size_pow]
  omega

theorem current_xor_source_lowbit_removal_progress (mask : Nat) (nonzero : mask≠0) :
    mask ^^^ currentXorSourceLowBit mask<mask := by
  rw [current_xor_source_lowbit_power mask nonzero]
  have member := current_xor_least_bit_index_member mask nonzero
  apply Nat.lt_of_testBit (currentXorLeastBitIndex mask)
  · simp [Nat.testBit_xor,member]
  · exact member
  · intro position above
    simp only [Nat.testBit_xor,Nat.testBit_two_pow,
      decide_eq_false (ne_of_lt above),Bool.bne_false]

/-- The actual while-loop: signed low bit, bit_length-1, then pending XOR bit. -/
def currentXorSourceBitLoop (pending : Nat) : List Nat :=
  if _zero : pending=0 then [] else
    let bit := currentXorSourceLowBit pending
    (bit.size-1)::currentXorSourceBitLoop (pending ^^^ bit)
termination_by pending
decreasing_by exact current_xor_source_lowbit_removal_progress pending _zero

theorem current_xor_source_bit_loop_support (mask : Nat) :
    (currentXorSourceBitLoop mask).toFinset=currentXorMaskSourceSupport mask := by
  induction mask using Nat.strong_induction_on with
  | h mask ih =>
    by_cases zero : mask=0
    · subst mask;simp [currentXorSourceBitLoop,currentXorMaskSourceSupport]
    rw [currentXorSourceBitLoop,dite_eq_right zero]
    dsimp only
    rw [List.toFinset_cons,ih _ (current_xor_source_lowbit_removal_progress mask zero),
      current_xor_source_lowbit_index mask zero,current_xor_source_lowbit_power mask zero,
      current_xor_mask_source_support_xor]
    have member : currentXorLeastBitIndex mask∈currentXorMaskSourceSupport mask := by
      simpa [currentXorMaskSourceSupport] using current_xor_least_bit_index_member mask zero
    have unit : currentXorMaskSourceSupport (2^currentXorLeastBitIndex mask)=
        {currentXorLeastBitIndex mask} := by simp [currentXorMaskSourceSupport]
    rw [unit]
    ext position
    simp only [Finset.mem_insert,Finset.mem_symmDiff,Finset.mem_singleton]
    constructor
    · rintro (rfl | h)
      · exact member
      · rcases h with h | h
        · exact h.1
        · rw [h.1];exact member
    · intro h
      by_cases same : position=currentXorLeastBitIndex mask
      · exact Or.inl same
      · exact Or.inr (Or.inl ⟨h,same⟩)

theorem current_xor_source_bit_loop_distinct (mask : Nat) :
    (currentXorSourceBitLoop mask).Nodup := by
  induction mask using Nat.strong_induction_on with
  | h mask ih =>
    by_cases zero : mask=0
    · subst mask;simp [currentXorSourceBitLoop]
    rw [currentXorSourceBitLoop,dite_eq_right zero]
    dsimp only
    rw [List.nodup_cons]
    refine ⟨?_,ih _ (current_xor_source_lowbit_removal_progress mask zero)⟩
    rw [← List.mem_toFinset,current_xor_source_bit_loop_support,
      current_xor_source_lowbit_index mask zero,current_xor_source_lowbit_power mask zero,
      current_xor_mask_source_support_xor]
    have member : currentXorLeastBitIndex mask∈currentXorMaskSourceSupport mask := by
      simpa [currentXorMaskSourceSupport] using current_xor_least_bit_index_member mask zero
    have unit : currentXorMaskSourceSupport (2^currentXorLeastBitIndex mask)=
        {currentXorLeastBitIndex mask} := by simp [currentXorMaskSourceSupport]
    rw [unit]
    simp [Finset.mem_symmDiff,member]

theorem current_xor_source_bit_loop_width (mask width : Nat) (bound : mask<2^width)
    (position : Nat) (member : position∈currentXorSourceBitLoop mask) : position<width := by
  have bit : mask.testBit position=true := by
    have inside := List.mem_toFinset.mpr member
    rw [current_xor_source_bit_loop_support] at inside
    simpa [currentXorMaskSourceSupport] using inside
  by_contra outside
  have high := Nat.testBit_eq_false_of_lt
    (lt_of_lt_of_le bound (Nat.pow_le_pow_right (by decide : 1≤2) (Nat.le_of_not_gt outside)))
  rw [bit] at high
  contradiction

end CryptoQUBO
