module
public import CryptoQUBO.CurrentCnfNussleinTerminalSetPhase
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_normalize_distinct_sets_cost (raw : List (List Int))
    (hs : (raw.map List.toFinset).Nodup) (keys : List (Finset Int))
    (hp : keys.Perm (cnfNormalizationKeys raw)) (enumerate : Finset Int → List Int)
    (hr : ∀ key∈keys,(enumerate key).toFinset=key) (x : Nat → Bool) :
    cnfSignedViolationCost (cnfNormalizeWithKeys keys enumerate) x=cnfSignedViolationCost raw x := by
  let cost : Finset Int → Int := fun key => if cnfSignedTruth key.toList x then 0 else 1
  have hk : keys.Perm (raw.map List.toFinset) := by
    simpa only [cnfNormalizationKeys,hs.dedup] using hp
  have hnorm : cnfSignedViolationCost (cnfNormalizeWithKeys keys enumerate) x=(keys.map cost).sum := by
    simp only [cnfSignedViolationCost,cnfNormalizeWithKeys,List.map_map]
    apply congrArg List.sum
    apply List.map_congr_left
    intro key hkey
    dsimp only [Function.comp_apply,cost]
    rw [current_cnf_signed_truth_set_eq (enumerate key) key.toList (by simpa using hr key hkey) x]
  have hraw : ((raw.map List.toFinset).map cost).sum=cnfSignedViolationCost raw x := by
    simp only [cnfSignedViolationCost,List.map_map]
    apply congrArg List.sum
    apply List.map_congr_left
    intro row _
    dsimp only [Function.comp_apply,cost]
    rw [current_cnf_signed_truth_set_eq row.toFinset.toList row (by simp) x]
  exact hnorm.trans ((hk.map cost).sum_eq.trans hraw)

theorem current_cnf_nusslein_decoded_set_keys (rows : List (List Int))
    (hs : (rows.map List.toFinset).Nodup) :
    ((rows.map (List.map cnfNussleinNumericLiteral)).map List.toFinset).Nodup := by
  have h := hs.map (Finset.image_injective current_cnf_nusslein_long_numeric_literal_injective)
  simpa only [List.map_map,current_cnf_list_map_toFinset,Function.comp_def] using h

theorem current_cnf_nusslein_signed_phase_set_keys (base : Nat) (rows : List (List Int))
    (initial : CnfNussleinLongState) (hw : cnfNussleinLongWellFormed base initial)
    (hv : cnfNussleinLongRowsValid base initial (rows.map (List.map cnfNussleinNumericLiteral)))
    (hs : (rows.map List.toFinset).Nodup) (hn : ∀ row∈rows,∀ lit∈row,lit≠0) :
    (((cnfNussleinLongPhase base (rows.map (List.map cnfNussleinNumericLiteral)) initial).2.map
      (List.map cnfNussleinSignedLiteral)).map List.toFinset).Nodup := by
  have hp := current_cnf_nusslein_long_phase_positive base _ initial
    (current_cnf_nusslein_long_decoded_positive rows hn)
  exact current_cnf_nusslein_encoded_set_keys _ hp
    (current_cnf_nusslein_long_phase_set_keys base _ initial hw hv (current_cnf_nusslein_decoded_set_keys rows hs))

end CryptoQUBO
