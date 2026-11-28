module
public import CryptoQUBO.OlderNussleinAllocation
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Exact prior-construction counts printed in the full original O-M309 context.
-- The function is the already source-checked cited recurrence/allocation.
-- This is no unrestricted optimality or experimental-runtime assertion.
theorem older_nusslein_historical_counts_four_through_ten :
    ([4, 5, 6, 7, 8, 9, 10] : List Nat).map olderNussleinAuxiliaryCount =
      [4, 4, 4, 4, 8, 8, 8] := by
  have hs (k h : Nat) (lower : 2 ^ h ≤ k) (upper : k < 2 ^ (h + 1)) :
      k.size = h + 1 := by
    have hu := Nat.size_le.mpr upper
    have hl := Nat.lt_size.mpr lower
    omega
  have h3 : olderNussleinAuxiliaryCount 3 = 1 :=
    older_nusslein_source_base_cases.2.2.2.1
  have h4 : olderNussleinAuxiliaryCount 4 = 4 := by
    rw [older_nusslein_recurrence_all_boundaries]
    norm_num [hs 4 2 (by decide) (by decide), h3]
  have h5 : olderNussleinAuxiliaryCount 5 = 4 := by
    rw [older_nusslein_recurrence_all_boundaries]
    norm_num [hs 5 2 (by decide) (by decide), h3]
  have h6 : olderNussleinAuxiliaryCount 6 = 4 := by
    rw [older_nusslein_recurrence_all_boundaries]
    norm_num [hs 6 2 (by decide) (by decide), h3]
  have h7 : olderNussleinAuxiliaryCount 7 = 4 := by
    rw [older_nusslein_recurrence_all_boundaries]
    norm_num [hs 7 2 (by decide) (by decide), h3]
  have h8 : olderNussleinAuxiliaryCount 8 = 8 := by
    rw [older_nusslein_recurrence_all_boundaries]
    norm_num [hs 8 3 (by decide) (by decide), h4]
  have h9 : olderNussleinAuxiliaryCount 9 = 8 := by
    rw [older_nusslein_recurrence_all_boundaries]
    norm_num [hs 9 3 (by decide) (by decide), h4]
  have h10 : olderNussleinAuxiliaryCount 10 = 8 := by
    rw [older_nusslein_recurrence_all_boundaries]
    norm_num [hs 10 3 (by decide) (by decide), h4]
  simp only [List.map_cons, List.map_nil, h4, h5, h6, h7, h8, h9, h10]

end CryptoQUBO
