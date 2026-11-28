module
public import CryptoQUBO.CurrentCnfNussleinAllMetadataWhole
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_filtered_caller_all_metadata_minimum (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (hv : ∀ key name,vm key=some name → name∈used)
    (metadata : String → Option (List String × Nat × Nat))
    (originalRows : List (List Int)) (hd : originalRows.Nodup)
    (hl : ∀ row∈originalRows,row.Nodup) (hn : ∀ row∈originalRows,∀ lit∈row,lit≠0)
    (hlen : ∀ row∈originalRows,row.length≤3)
    (normalizeGroup : List (List Int) → List (List Int))
    (hp : ∀ g∈cnfCommonFilteredFind originalRows (fun _ => false),(normalizeGroup g.2).Perm g.2)
    (initial : PesNamedSparseState String)
    (hi : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈used ∧ v∈used)
    (hinputs : ∀ row∈originalRows,∀ lit∈row,∃ name,vm lit.natAbs=some name)
    (original : String → Bool)
    (hm : cnfNussleinLongMetadataConsistent metadata original)
    (hr : ∀ name value,metadata name=some value → name∈used ∧ ∀ input∈value.1,input∈used) :
    let groups := cnfNussleinFinderGroups originalRows normalizeGroup
    let names := cnfCommonTraceNames used 0 (groups.map List.length).sum
    let energy := fun x => pesNamedFiniteEnergy names
      (cnfNussleinFilteredCaller variableKeys used vm metadata originalRows normalizeGroup initial).2.2.2.2 x
    let minimum := pesNamedFiniteEnergy names initial original+
      cnfSignedViolationCost originalRows (fun v => original ((vm v).getD ""))
    (∀ x : String → Bool,(∀ name∈used,x name=original name) → minimum≤energy x) ∧
      ∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
        cnfNussleinLongMetadataConsistent
          (cnfNussleinFilteredCaller variableKeys used vm metadata originalRows normalizeGroup initial).2.2.2.1 x ∧
        energy x=minimum := by
  intro groups names energy minimum
  obtain ⟨hlower,x,hx,hnew,he⟩ := current_cnf_nusslein_filtered_caller_metadata_minimum variableKeys used vm hv
    metadata originalRows hd hl hn hlen normalizeGroup hp initial hi hinputs original
  refine ⟨hlower,x,hx,?_,he⟩
  let rows := cnfRemoveTautologies originalRows
  let base := cnfCallerSourceBase rows variableKeys
  have hg := current_cnf_nusslein_finder_row originalRows hd hl normalizeGroup hp
  have hrow : ∀ group∈groups,∀ row∈group,row∈originalRows ∧ row∈rows ∧ row.length=3 := by
    intro group hm row hr
    have h := hg group hm row hr
    exact ⟨h.1,(current_cnf_remove_tautologies_member originalRows row).mpr ⟨h.1,h.2.1⟩,h.2.2⟩
  exact current_cnf_nusslein_whole_all_metadata base groups rows (0,used,vm,metadata,initial)
    (fun g hg r hr => (hrow g hg r hr).2.2)
    (fun g hg r hr lit hm => current_cnf_caller_source_base_literal rows variableKeys r (hrow g hg r hr).2.1 lit hm)
    hr original x hx hm hnew

end CryptoQUBO
