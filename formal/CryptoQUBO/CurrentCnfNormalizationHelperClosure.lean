module
public import CryptoQUBO.CurrentCnfNussleinRawEntry
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_normalize_same_enumerator (keys : List (Finset Int))
    (enumerate : Finset Int → List Int) (hr : ∀ key∈keys,(enumerate key).toFinset=key) :
    ∀ row∈cnfNormalizeWithKeys keys enumerate,enumerate row.toFinset=row := by
  intro row hm
  obtain ⟨key,hk,rfl⟩ := List.mem_map.mp hm
  rw [hr key hk]

theorem current_cnf_normalize_helper_perm (raw : List (List Int)) (keys : List (Finset Int))
    (hkeys : keys.Perm (cnfNormalizationKeys raw)) (enumerate : Finset Int → List Int)
    (hr : ∀ key∈keys,(enumerate key).toFinset=key)
    (hd : ∀ key∈keys,(enumerate key).Nodup)
    (groupKeys : List (List Int) → List (Finset Int))
    (hk : ∀ g∈cnfCommonFilteredFind (cnfNormalizeWithKeys keys enumerate) (fun _ => false),
      (groupKeys g.2).Perm (cnfNormalizationKeys g.2)) :
    ∀ g∈cnfCommonFilteredFind (cnfNormalizeWithKeys keys enumerate) (fun _ => false),
      (cnfNormalizeWithKeys (groupKeys g.2) enumerate).Perm g.2 := by
  intro g hg
  obtain ⟨_,hgn,hrows⟩ := current_cnf_common_filtered_find_group_shape
    (cnfNormalizeWithKeys keys enumerate) (fun _ => false)
    (current_cnf_normalize_with_keys_outer_nodup raw keys hkeys enumerate hr).1
    (current_cnf_normalize_with_keys_inner_nodup keys enumerate hd) g hg
  have hf : ∀ row∈g.2,enumerate row.toFinset=row := by
    intro row hm
    exact current_cnf_normalize_same_enumerator keys enumerate hr row (hrows row hm).1
  have hs : (g.2.map List.toFinset).Nodup := by
    apply List.Nodup.map_on _ hgn
    intro a ha b hb he
    rw [←hf a ha,←hf b hb,he]
  exact current_cnf_normalize_with_keys_group_perm g.2 (groupKeys g.2) (hk g hg) hs enumerate hf

theorem current_cnf_nusslein_same_enumerator_raw_zero_set (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (hv : ∀ key name,vm key=some name → name∈used)
    (raw : List (List Int)) (keys : List (Finset Int))
    (hkeys : keys.Perm (cnfNormalizationKeys raw)) (enumerate : Finset Int → List Int)
    (hr : ∀ key∈keys,(enumerate key).toFinset=key)
    (hd : ∀ key∈keys,(enumerate key).Nodup)
    (hn : ∀ row∈raw,∀ lit∈row,lit≠0)
    (hlen : ∀ row∈raw,row.toFinset.card≤3)
    (groupKeys : List (List Int) → List (Finset Int))
    (hk : ∀ g∈cnfCommonFilteredFind (cnfNormalizeWithKeys keys enumerate) (fun _ => false),
      (groupKeys g.2).Perm (cnfNormalizationKeys g.2))
    (hinputs : ∀ row∈raw,∀ lit∈row,∃ name,vm lit.natAbs=some name)
    (original : String → Bool) :
    let rows := cnfNormalizeWithKeys keys enumerate
    let normalizeGroup := fun group => cnfNormalizeWithKeys (groupKeys group) enumerate
    let groups := cnfNussleinFinderGroups rows normalizeGroup
    let names := cnfCommonTraceNames used 0 (groups.map List.length).sum
    (∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      pesNamedFiniteEnergy names
        (cnfNussleinFilteredCaller variableKeys used vm (fun _ => none)
          rows normalizeGroup cnfNussleinEmptyStore).2.2.2.2 x=0) ↔
      ∀ row∈raw,cnfSignedTruth row (fun v => original ((vm v).getD ""))=true := by
  exact current_cnf_nusslein_raw_source_empty_zero_set variableKeys used vm hv raw keys hkeys
    enumerate hr hd hn hlen _
    (current_cnf_normalize_helper_perm raw keys hkeys enumerate hr hd groupKeys hk) hinputs original

end CryptoQUBO
