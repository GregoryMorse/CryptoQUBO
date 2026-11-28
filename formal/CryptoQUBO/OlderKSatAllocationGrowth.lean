module
public import CryptoQUBO.OlderKSatAllocationComparison
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- A numerical inequality for actual bit widths, including the boundary4. -/
theorem older_bit_width_linear_below_power (s : Nat) (hs : 4≤s) :
    2*s≤2^(s-1) := by
  induction s with
  | zero => omega
  | succ s ih =>
    by_cases h : 4≤s
    · have hi := ih h
      have he : s=(s-1)+1 := by omega
      have hp : 2^s=2*2^(s-1) := by
        conv_lhs => rw [he]
        rw [Nat.pow_succ]
        omega
      simp only [Nat.add_sub_cancel] at *
      rw [hp]
      omega
    · have he : s=3 := by omega
      subst s
      decide

/-- The cited recursively allocated auxiliary count never exceeds the arity.
This is an induction over its actual decreasing bit-width recurrence. -/
theorem older_nusslein_allocation_at_most_arity (k : Nat) :
    olderNussleinAuxiliaryCount k≤k := by
  rcases older_nusslein_source_base_cases with ⟨h0,h1,h2,h3,_⟩
  have hf (j : Nat) (hj : 4≤j) (hj' : j≤7) : olderNussleinAuxiliaryCount j=4 := by
    have hu : j.size≤3 := Nat.size_le.mpr (by norm_num; omega)
    have hl : 2<j.size := Nat.lt_size.mpr (by norm_num; omega)
    have hs : j.size=3 := by omega
    rw [older_nusslein_recurrence_all_boundaries j,
      ite_eq_right (by omega : ¬j≤3),hs,h3]
  induction k using Nat.strong_induction_on with
  | h k ih =>
    by_cases hsmall : k≤7
    · by_cases hthree : k≤3
      · have h : k=0 ∨ k=1 ∨ k=2 ∨ k=3 := by omega
        rcases h with h|h|h|h <;> subst k <;>
          simp only [h0,h1,h2,h3] <;> decide
      · rw [hf k (by omega) hsmall]
        omega
    · have hk : 8≤k := by omega
      have hd := older_nusslein_width_decreases k (by omega)
      have hi := ih k.size hd.2
      have hs : 4≤k.size := by
        have h : 3<k.size := Nat.lt_size.mpr hk
        omega
      have hp : 2^(k.size-1)≤k := Nat.lt_size.mp (by omega)
      have hb := older_bit_width_linear_below_power k.size hs
      rw [older_nusslein_recurrence_all_boundaries k,
        ite_eq_right (by omega : ¬k≤3)]
      omega

theorem older_nusslein_allocation_at_most_twice_width (k : Nat) :
    olderNussleinAuxiliaryCount k≤2*k.size := by
  by_cases hk : k≤3
  · rcases older_nusslein_source_base_cases with ⟨h0,h1,h2,h3,_⟩
    have h : k=0 ∨ k=1 ∨ k=2 ∨ k=3 := by omega
    rcases h with h|h|h|h
    · subst k; rw [h0]; omega
    · subst k; rw [h1]; omega
    · subst k; rw [h2]; omega
    · subst k; rw [h3]
      have hs : 0<(3 : Nat).size := Nat.size_pos.mpr (by decide)
      omega
  · have hi := older_nusslein_allocation_at_most_arity k.size
    rw [older_nusslein_recurrence_all_boundaries k,ite_eq_right hk]
    omega

theorem older_bit_width_le_floor_log_plus_two (k : Nat) (hk : 2≤k) :
    k.size≤(k-1).log2+2 := by
  have hu := (log2_power_bracket (k-1) (by omega)).2
  have hp := power_two_positive ((k-1).log2+1)
  apply Nat.size_le.mpr
  have he : (k-1).log2+2=((k-1).log2+1)+1 := by omega
  rw [he,Nat.pow_succ]
  omega

/-- Explicit constant-factor comparison for all k>=4. Together with the
accepted unbounded additive saving this separates the two meanings of
'asymptotic improvement': strict growing savings do not imply smaller order. -/
theorem older_nusslein_same_order_count_bounds (k : Nat) (hk : 4≤k) :
    (k-1).log2≤olderNussleinAuxiliaryCount k ∧
    olderNussleinAuxiliaryCount k≤6*(k-1).log2 := by
  have hu := older_nusslein_allocation_at_most_twice_width k
  have hw := older_bit_width_le_floor_log_plus_two k (by omega)
  have hbr := (log2_power_bracket (k-1) (by omega)).2
  have hl : 1≤(k-1).log2 := by
    by_cases hz : (k-1).log2=0
    · rw [hz] at hbr
      norm_num at hbr
      omega
    · omega
  exact ⟨older_nusslein_count_floor_log_lower k,by omega⟩

/-- Retain the same-order upper bound with an arbitrary prescribed additive
saving on its explicit eventual domain. -/
theorem older_nusslein_growing_saving_same_order (r k : Nat)
    (hk : 2^(2^r+2)≤k) :
    (k-1).log2+r<olderNussleinAuxiliaryCount k ∧
    olderNussleinAuxiliaryCount k≤6*(k-1).log2 := by
  have hp := power_two_positive r
  have h : 4≤2^(2^r+2) := power_two_monotone 2 (2^r+2) (by omega)
  exact ⟨older_nusslein_additive_saving_threshold r k hk,
    (older_nusslein_same_order_count_bounds k (by omega)).2⟩

end CryptoQUBO
