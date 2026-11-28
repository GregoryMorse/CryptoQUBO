module
public import CryptoQUBO.BlockAdditionQuboCarryPairs
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

theorem addition_radix_natAbs (B : Nat) : ((2 : Int)^B).natAbs=2^B := by
  rw [Int.natAbs_pow]
  rfl

theorem addition_primary_sign_natAbs (tag : Fin 3) :
    (additionPrimarySign tag).natAbs=1 := by
  unfold additionPrimarySign
  split <;> rfl

theorem addition_radix_at_least_two (B : Nat) (hB : 1≤B) : 2≤2^B := by
  have h:=power_two_monotone 1 B hB
  exact h

theorem addition_primary_linear_coefficient_bound (B blocks : Nat) (hB : 1≤B)
    (tag : Fin 3) (stage : Fin blocks) (digit : Fin B) :
    ((additionFullQubo B blocks).linear
      (additionWireEncode (.primary tag stage digit))).natAbs≤2^B*2^B+1 := by
  rw [addition_full_qubo_primary_linear,Int.natAbs_mul,addition_radix_natAbs]
  exact (corrected_addition_coefficient_families_bound (2^B)
    (addition_radix_at_least_two B hB)).2.2.1 (2^digit.val)
      (corrected_addition_digit_weights_bound B digit.val digit.isLt)

theorem addition_carry_linear_coefficient_bound (B blocks : Nat) (stage : Fin blocks) :
    ((additionFullQubo B blocks).linear
      (additionWireEncode (B:=B) (.carry stage))).natAbs≤2^B*2^B+1 := by
  rw [addition_full_qubo_carry_linear]
  by_cases hn : stage.val+1<blocks
  · simp only [hn,↓reduceIte]
    change ((2^B*2^B+1 : Nat) : Int).natAbs≤2^B*2^B+1
    rw [Int.natAbs_natCast]
    exact Nat.le_refl _
  · simp only [hn,↓reduceIte,Int.add_zero]
    change ((2^B*2^B : Nat) : Int).natAbs≤2^B*2^B+1
    rw [Int.natAbs_natCast]
    omega

theorem addition_primary_primary_coefficient_bound (B blocks : Nat)
    (tag queryTag : Fin 3) (stage queryStage : Fin blocks) (digit queryDigit : Fin B)
    (horder : (additionWireEncode (.primary tag stage digit)).val<
      (additionWireEncode (.primary queryTag queryStage queryDigit)).val) :
    ((additionFullQubo B blocks).pair
      (additionWireEncode (.primary tag stage digit))
      (additionWireEncode (.primary queryTag queryStage queryDigit))).natAbs≤2^B*2^B+1 := by
  rw [addition_full_qubo_primary_primary_pair _ _ _ _ _ _ _ _ horder]
  by_cases hs : stage=queryStage
  · simp only [hs,↓reduceIte,Int.natAbs_mul,addition_primary_sign_natAbs,
      addition_radix_natAbs,Nat.one_mul]
    change 2*(2^digit.val*2^queryDigit.val)≤2^B*2^B+1
    have hu:=corrected_addition_digit_weights_bound B digit.val digit.isLt
    have hv:=corrected_addition_digit_weights_bound B queryDigit.val queryDigit.isLt
    have hv' : 2^queryDigit.val≤2^B := by omega
    simpa only [Nat.mul_assoc] using corrected_addition_coefficient_product_bound
      (2^B) (2^digit.val) (2^queryDigit.val) hu hv'
  · simp [hs]

theorem addition_primary_carry_coefficient_bound (B blocks : Nat) (hB : 1≤B)
    (tag : Fin 3) (stage queryStage : Fin blocks) (digit : Fin B)
    (horder : (additionWireEncode (.primary tag stage digit)).val<
      (additionWireEncode (B:=B) (.carry queryStage)).val) :
    ((additionFullQubo B blocks).pair
      (additionWireEncode (.primary tag stage digit))
      (additionWireEncode (.carry queryStage))).natAbs≤2^B*2^B+1 := by
  rw [addition_full_qubo_primary_carry_pair _ _ _ _ _ _ horder]
  have hu:=corrected_addition_digit_weights_bound B digit.val digit.isLt
  by_cases hs : stage=queryStage
  · subst stage
    have hn : queryStage.val+1≠queryStage.val := by omega
    simp only [hn,↓reduceIte,Int.add_zero,Int.natAbs_mul,Int.natAbs_neg,
      addition_primary_sign_natAbs,addition_radix_natAbs,Nat.one_mul]
    change 2*(2^digit.val*2^B)≤2^B*2^B+1
    simpa only [Nat.mul_assoc] using corrected_addition_coefficient_product_bound
      (2^B) (2^digit.val) (2^B) hu (Nat.le_refl _)
  · by_cases hn : queryStage.val+1=stage.val
    · simp only [hs,hn,↓reduceIte,Int.zero_add,Int.mul_one,Int.natAbs_mul,
        addition_primary_sign_natAbs,addition_radix_natAbs,Nat.one_mul]
      change 2*2^digit.val≤2^B*2^B+1
      have hq : 1≤2^B := by have h:=addition_radix_at_least_two B hB;omega
      simpa only [Nat.mul_one] using corrected_addition_coefficient_product_bound
        (2^B) (2^digit.val) 1 hu hq
    · simp [hs,hn]

theorem addition_carry_carry_coefficient_bound (B blocks : Nat) (hB : 1≤B)
    (stage queryStage : Fin blocks)
    (horder : (additionWireEncode (B:=B) (.carry stage)).val<
      (additionWireEncode (B:=B) (.carry queryStage)).val) :
    ((additionFullQubo B blocks).pair
      (additionWireEncode (.carry stage))
      (additionWireEncode (.carry queryStage))).natAbs≤2^B*2^B+1 := by
  rw [addition_full_qubo_carry_pair _ _ _ _ horder]
  by_cases hn : stage.val+1=queryStage.val
  · simp only [hn,↓reduceIte,Int.natAbs_mul,addition_radix_natAbs]
    change 2*2^B≤2^B*2^B+1
    exact (corrected_addition_coefficient_families_bound (2^B)
      (addition_radix_at_least_two B hB)).2.1
  · simp [hn]

theorem addition_full_linear_coefficient_bound (B blocks : Nat) (hB : 1≤B)
    (i : Fin (3*blocks*B+blocks)) :
    ((additionFullQubo B blocks).linear i).natAbs≤2^(2*B)+1 := by
  obtain ⟨wire,hwire⟩ := addition_wire_encode_surjective B blocks i
  subst i
  rw [Nat.two_mul,Nat.pow_add]
  cases wire with
  | primary tag stage digit =>
    exact addition_primary_linear_coefficient_bound B blocks hB tag stage digit
  | carry stage => exact addition_carry_linear_coefficient_bound B blocks stage

theorem addition_full_pair_coefficient_bound (B blocks : Nat) (hB : 1≤B)
    (i j : Fin (3*blocks*B+blocks)) :
    ((additionFullQubo B blocks).pair i j).natAbs≤2^(2*B)+1 := by
  rw [Nat.two_mul,Nat.pow_add]
  by_cases horder : i.val<j.val
  · obtain ⟨wire,hwire⟩ := addition_wire_encode_surjective B blocks i
    obtain ⟨other,hother⟩ := addition_wire_encode_surjective B blocks j
    subst i;subst j
    cases wire with
    | primary tag stage digit =>
      cases other with
      | primary queryTag queryStage queryDigit =>
        exact addition_primary_primary_coefficient_bound B blocks
          tag queryTag stage queryStage digit queryDigit horder
      | carry queryStage =>
        exact addition_primary_carry_coefficient_bound B blocks hB tag stage queryStage digit horder
    | carry stage =>
      cases other with
      | primary tag queryStage digit =>
        exact False.elim (addition_carry_primary_wire_not_ordered B blocks stage queryStage tag digit horder)
      | carry queryStage =>
        exact addition_carry_carry_coefficient_bound B blocks hB stage queryStage horder
  · have hreverse : j.val≤i.val := by omega
    rw [addition_full_qubo_lower_pair B blocks i j hreverse]
    simp

theorem addition_full_matrix_coefficient_bound (B blocks : Nat) (hB : 1≤B) :
    (additionFullQubo B blocks).constant=0 ∧
    (∀ i,((additionFullQubo B blocks).linear i).natAbs≤2^(2*B)+1) ∧
    (∀ i j,((additionFullQubo B blocks).pair i j).natAbs≤2^(2*B)+1) :=
  ⟨addition_full_qubo_constant B blocks,
    addition_full_linear_coefficient_bound B blocks hB,
    addition_full_pair_coefficient_bound B blocks hB⟩

theorem addition_full_matrix_bound_attained (B blocks : Nat) (hblocks : 2≤blocks) :
    ∃ i : Fin (3*blocks*B+blocks),
      ((additionFullQubo B blocks).linear i).natAbs=2^(2*B)+1 := by
  let stage : Fin blocks := ⟨0,by omega⟩
  refine ⟨additionWireEncode (.carry stage),?_⟩
  rw [addition_full_qubo_carry_linear]
  have hn : stage.val+1<blocks := by change 0+1<blocks;omega
  simp only [hn,↓reduceIte]
  rw [Nat.two_mul,Nat.pow_add]
  change ((2^B*2^B+1 : Nat) : Int).natAbs=2^B*2^B+1
  exact Int.natAbs_natCast _

end CryptoQUBO
