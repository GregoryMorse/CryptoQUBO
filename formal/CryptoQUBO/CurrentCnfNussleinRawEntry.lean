module
public import CryptoQUBO.CurrentCnfNussleinFilteredCaller
public import CryptoQUBO.CurrentCnfNormalizationRepresentation
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_raw_source_empty_zero_set (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (hv : ∀ key name,vm key=some name → name∈used)
    (raw : List (List Int)) (keys : List (Finset Int))
    (hkeys : keys.Perm (cnfNormalizationKeys raw)) (enumerate : Finset Int → List Int)
    (hr : ∀ key∈keys,(enumerate key).toFinset=key)
    (hd : ∀ key∈keys,(enumerate key).Nodup)
    (hn : ∀ row∈raw,∀ lit∈row,lit≠0)
    (hlen : ∀ row∈raw,row.toFinset.card≤3)
    (normalizeGroup : List (List Int) → List (List Int))
    (hp : ∀ g∈cnfCommonFilteredFind (cnfNormalizeWithKeys keys enumerate) (fun _ => false),
      (normalizeGroup g.2).Perm g.2)
    (hinputs : ∀ row∈raw,∀ lit∈row,∃ name,vm lit.natAbs=some name)
    (original : String → Bool) :
    let rows := cnfNormalizeWithKeys keys enumerate
    let groups := cnfNussleinFinderGroups rows normalizeGroup
    let names := cnfCommonTraceNames used 0 (groups.map List.length).sum
    (∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      pesNamedFiniteEnergy names
        (cnfNussleinFilteredCaller variableKeys used vm (fun _ => none)
          rows normalizeGroup cnfNussleinEmptyStore).2.2.2.2 x=0) ↔
      ∀ row∈raw,cnfSignedTruth row (fun v => original ((vm v).getD ""))=true := by
  intro rows groups names
  have hn' : ∀ row∈rows,∀ lit∈row,lit≠0 := by
    intro row hm lit hlit
    obtain ⟨source,hs,hsl⟩ := current_cnf_normalize_with_keys_literal raw keys hkeys enumerate hr row hm lit hlit
    exact hn source hs lit hsl
  have hi' : ∀ row∈rows,∀ lit∈row,∃ name,vm lit.natAbs=some name := by
    intro row hm lit hlit
    obtain ⟨source,hs,hsl⟩ := current_cnf_normalize_with_keys_literal raw keys hkeys enumerate hr row hm lit hlit
    exact hinputs source hs lit hsl
  exact (current_cnf_nusslein_source_empty_caller_zero_set variableKeys used vm hv rows
    (current_cnf_normalize_with_keys_outer_nodup raw keys hkeys enumerate hr).1
    (current_cnf_normalize_with_keys_inner_nodup keys enumerate hd) hn'
    (current_cnf_normalize_with_keys_width raw keys hkeys enumerate hr hd 3 hlen)
    normalizeGroup hp hi' original).trans
      (current_cnf_normalize_with_keys_truth raw keys hkeys enumerate hr (fun v => original ((vm v).getD "")))

end CryptoQUBO
