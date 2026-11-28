module
public import CryptoQUBO.CurrentCnfNormalizationTruth
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- keys retains actual outer order; enumerate retains actual inner iteration.
def cnfNormalizeWithKeys (keys : List (Finset Int)) (enumerate : Finset Int → List Int) : List (List Int) :=
  keys.map enumerate

theorem current_cnf_normalize_with_keys_sets (keys : List (Finset Int)) (enumerate : Finset Int → List Int)
    (hr : ∀ key∈keys,(enumerate key).toFinset=key) :
    (cnfNormalizeWithKeys keys enumerate).map List.toFinset=keys := by
  calc
    _ = keys.map (fun key => key) := by
      simp only [cnfNormalizeWithKeys,List.map_map]
      apply List.map_congr_left
      exact hr
    _ = keys := by simp

theorem current_cnf_normalize_with_keys_outer_nodup (raw : List (List Int)) (keys : List (Finset Int))
    (hp : keys.Perm (cnfNormalizationKeys raw)) (enumerate : Finset Int → List Int)
    (hr : ∀ key∈keys,(enumerate key).toFinset=key) :
    (cnfNormalizeWithKeys keys enumerate).Nodup ∧
      ((cnfNormalizeWithKeys keys enumerate).map List.toFinset).Nodup := by
  have h : ((cnfNormalizeWithKeys keys enumerate).map List.toFinset).Nodup := by
    rw [current_cnf_normalize_with_keys_sets keys enumerate hr]
    exact hp.nodup_iff.mpr (current_cnf_normalization_keys_nodup raw)
  exact ⟨h.of_map,h⟩

theorem current_cnf_normalize_with_keys_inner_nodup (keys : List (Finset Int))
    (enumerate : Finset Int → List Int) (hd : ∀ key∈keys,(enumerate key).Nodup) :
    ∀ row∈cnfNormalizeWithKeys keys enumerate,row.Nodup := by
  intro row hm
  obtain ⟨key,hk,rfl⟩ := List.mem_map.mp hm
  exact hd key hk

theorem current_cnf_normalize_with_keys_truth (raw : List (List Int)) (keys : List (Finset Int))
    (hp : keys.Perm (cnfNormalizationKeys raw)) (enumerate : Finset Int → List Int)
    (hr : ∀ key∈keys,(enumerate key).toFinset=key) (x : Nat → Bool) :
    (∀ row∈cnfNormalizeWithKeys keys enumerate,cnfSignedTruth row x=true) ↔
      ∀ row∈raw,cnfSignedTruth row x=true := by
  rw [←current_cnf_normalization_outer_order_truth raw keys hp x]
  constructor
  · intro h key hk
    have hs := (current_cnf_signed_truth_set (enumerate key) x).mp
      (h _ (List.mem_map.mpr ⟨key,hk,rfl⟩))
    simpa only [hr key hk] using hs
  · intro h row hm
    obtain ⟨key,hk,rfl⟩ := List.mem_map.mp hm
    apply (current_cnf_signed_truth_set (enumerate key) x).mpr
    rw [hr key hk]
    exact h key hk

theorem current_cnf_normalize_with_keys_source_row (raw : List (List Int)) (keys : List (Finset Int))
    (hp : keys.Perm (cnfNormalizationKeys raw)) (enumerate : Finset Int → List Int)
    (hr : ∀ key∈keys,(enumerate key).toFinset=key) :
    ∀ row∈cnfNormalizeWithKeys keys enumerate,∃ original∈raw,row.toFinset=original.toFinset := by
  intro row hm
  obtain ⟨key,hk,rfl⟩ := List.mem_map.mp hm
  obtain ⟨original,ho,he⟩ := (current_cnf_normalization_key_member raw key).mp (hp.mem_iff.mp hk)
  exact ⟨original,ho,(hr key hk).trans he.symm⟩

theorem current_cnf_normalize_with_keys_literal (raw : List (List Int)) (keys : List (Finset Int))
    (hp : keys.Perm (cnfNormalizationKeys raw)) (enumerate : Finset Int → List Int)
    (hr : ∀ key∈keys,(enumerate key).toFinset=key) :
    ∀ row∈cnfNormalizeWithKeys keys enumerate,∀ lit∈row,∃ original∈raw,lit∈original := by
  intro row hm lit hl
  obtain ⟨original,ho,he⟩ := current_cnf_normalize_with_keys_source_row raw keys hp enumerate hr row hm
  refine ⟨original,ho,?_⟩
  apply List.mem_toFinset.mp
  rw [←he]
  exact List.mem_toFinset.mpr hl

theorem current_cnf_normalize_with_keys_width (raw : List (List Int)) (keys : List (Finset Int))
    (hp : keys.Perm (cnfNormalizationKeys raw)) (enumerate : Finset Int → List Int)
    (hr : ∀ key∈keys,(enumerate key).toFinset=key)
    (hd : ∀ key∈keys,(enumerate key).Nodup) (bound : Nat)
    (hb : ∀ row∈raw,row.toFinset.card≤bound) :
    ∀ row∈cnfNormalizeWithKeys keys enumerate,row.length≤bound := by
  intro row hm
  obtain ⟨original,ho,he⟩ := current_cnf_normalize_with_keys_source_row raw keys hp enumerate hr row hm
  have hn := current_cnf_normalize_with_keys_inner_nodup keys enumerate hd row hm
  rw [←List.toFinset_card_of_nodup hn,he]
  exact hb original ho

theorem current_cnf_normalize_with_keys_group_perm (raw : List (List Int)) (keys : List (Finset Int))
    (hp : keys.Perm (cnfNormalizationKeys raw)) (hd : (raw.map List.toFinset).Nodup)
    (enumerate : Finset Int → List Int) (hf : ∀ row∈raw,enumerate row.toFinset=row) :
    (cnfNormalizeWithKeys keys enumerate).Perm raw := by
  have he : (cnfNormalizationKeys raw).map enumerate=raw := by
    rw [cnfNormalizationKeys,hd.dedup,List.map_map]
    calc
      raw.map (enumerate ∘ List.toFinset) = raw.map (fun row => row) := by
        apply List.map_congr_left
        exact hf
      _ = raw := by simp
  exact (hp.map enumerate).trans (by rw [he])

end CryptoQUBO
