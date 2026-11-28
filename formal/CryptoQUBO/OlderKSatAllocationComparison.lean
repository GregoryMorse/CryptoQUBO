module
public import CryptoQUBO.Registers
public import CryptoQUBO.OlderNussleinAllocation
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- The new clause count lies below the first allocation block of the cited
recurrence, including powers-of-two boundaries. -/
theorem older_nusslein_floor_log_below_width (k : Nat) (hk : 2≤k) :
    (k-1).log2<k.size := by
  have h := (log2_power_bracket (k-1) (by omega)).1
  apply Nat.lt_size.mpr
  omega

theorem older_nusslein_count_floor_log_lower (k : Nat) :
    (k-1).log2≤olderNussleinAuxiliaryCount k := by
  by_cases hk : k≤3
  · have h : k=0 ∨ k=1 ∨ k=2 ∨ k=3 := by omega
    rcases h with h|h|h|h <;> subst k <;>
      rw [older_nusslein_recurrence_all_boundaries] <;> decide
  · have h := older_nusslein_floor_log_below_width k (by omega)
    rw [older_nusslein_recurrence_all_boundaries k,ite_eq_right hk]
    omega

/-- Every recursive tail is saved, as well as at least one bit in the first
block; this uses the accepted actual allocation recurrence, not a heuristic. -/
theorem older_nusslein_recursive_allocation_saving (k : Nat) (hk : 4≤k) :
    (k-1).log2+olderNussleinAuxiliaryCount k.size<olderNussleinAuxiliaryCount k := by
  have h := older_nusslein_floor_log_below_width k (by omega)
  rw [older_nusslein_recurrence_all_boundaries k,ite_eq_right (by omega : ¬k≤3)]
  omega

theorem older_nusslein_clause_strict_reduction (k : Nat) (hk : 4≤k) :
    (k-1).log2<olderNussleinAuxiliaryCount k := by
  have h := older_nusslein_recursive_allocation_saving k hk
  omega

/-- An explicit eventual additive saving. No claim that the two allocations
have different big-Theta orders is needed or made. -/
theorem older_nusslein_additive_saving_threshold (r k : Nat)
    (hk : 2^(2^r+2)≤k) :
    (k-1).log2+r<olderNussleinAuxiliaryCount k := by
  have hpos := power_two_positive r
  have hw : 2^r+2<k.size := Nat.lt_size.mpr hk
  have hp : 4≤2^(2^r+2) := by
    have h := power_two_monotone 2 (2^r+2) (by omega)
    exact h
  have hk4 : 4≤k := by omega
  have hl := older_nusslein_count_floor_log_lower k.size
  have hbr := (log2_power_bracket (k.size-1) (by omega)).2
  have hr : r≤(k.size-1).log2 := by
    by_contra h
    have he : (k.size-1).log2+1≤r := by omega
    have hpow := power_two_monotone ((k.size-1).log2+1) r he
    omega
  have hs := older_nusslein_recursive_allocation_saving k hk4
  omega

theorem older_nusslein_additive_saving_unbounded :
    ∀ r : Nat, ∃ K : Nat, ∀ k : Nat, K≤k →
      (k-1).log2+r<olderNussleinAuxiliaryCount k := by
  intro r
  exact ⟨2^(2^r+2),fun k hk => older_nusslein_additive_saving_threshold r k hk⟩

/-- The common n primary variables cancel in the comparison. Positive clause
count is essential for a strict total-variable saving. -/
theorem older_nusslein_family_strict_reduction (n m k : Nat)
    (hm : 0<m) (hk : 4≤k) :
    n+m*(k-1).log2<n+m*olderNussleinAuxiliaryCount k := by
  have h := Nat.mul_lt_mul_of_pos_left (older_nusslein_clause_strict_reduction k hk) hm
  omega

end CryptoQUBO
