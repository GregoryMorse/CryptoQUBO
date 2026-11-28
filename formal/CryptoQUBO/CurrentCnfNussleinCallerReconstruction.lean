module
public import CryptoQUBO.CurrentCnfNussleinWholeReconstruction
public import CryptoQUBO.CurrentCnfNussleinCallerMinimum
public import CryptoQUBO.CurrentCnfNussleinFilteredCaller
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_filtered_caller_metadata_minimum (variableKeys : List Nat) (used : List String)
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
    (original : String → Bool) :
    let groups := cnfNussleinFinderGroups originalRows normalizeGroup
    let names := cnfCommonTraceNames used 0 (groups.map List.length).sum
    let energy := fun x => pesNamedFiniteEnergy names
      (cnfNussleinFilteredCaller variableKeys used vm metadata originalRows normalizeGroup initial).2.2.2.2 x
    let minimum := pesNamedFiniteEnergy names initial original+
      cnfSignedViolationCost originalRows (fun v => original ((vm v).getD ""))
    (∀ x : String → Bool,(∀ name∈used,x name=original name) → minimum≤energy x) ∧
      ∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
        (∀ j : Fin (groups.map List.length).sum,
          let final := cnfNussleinFilteredCaller variableKeys used vm metadata originalRows normalizeGroup initial
          let label := (final.2.2.1 (cnfCallerSourceBase (cnfRemoveTautologies originalRows) variableKeys+1+j.val)).getD ""
          ∃ value,final.2.2.2.1 label=some value ∧ x label=cnfNaryMetadataEval value x) ∧
        energy x=minimum := by
  intro groups names energy minimum
  let rows := cnfRemoveTautologies originalRows
  let base := cnfCallerSourceBase rows variableKeys
  let state : CnfNussleinGroupState := (0,used,vm,metadata,initial)
  have hg := current_cnf_nusslein_finder_row originalRows hd hl normalizeGroup hp
  have hrow : ∀ group∈groups,∀ row∈group,row∈originalRows ∧ row∈rows ∧ row.length=3 := by
    intro group hm row hr
    have h := hg group hm row hr
    exact ⟨h.1,(current_cnf_remove_tautologies_member originalRows row).mpr ⟨h.1,h.2.1⟩,h.2.2⟩
  have he := current_cnf_nusslein_whole_metadata_minimizing_witness base groups rows state hv
    (fun g hg r hr => (hrow g hg r hr).2.2)
    (fun g hg r hr => hn r (hrow g hg r hr).1)
    (fun g hg r hr lit hm => current_cnf_caller_source_base_literal rows variableKeys r (hrow g hg r hr).2.1 lit hm)
    (fun g hg r hr => hinputs r (hrow g hg r hr).1)
    (fun r hr lit hm => current_cnf_caller_source_base_literal rows variableKeys r hr lit hm)
    (fun r hr => hinputs r ((current_cnf_remove_tautologies_member originalRows r).mp hr).1) hi original
  have hgc : cnfSignedViolationCost groups.flatten (fun v => original ((vm v).getD ""))=
      cnfSignedViolationCost (cnfCommonKeptTernaries rows (fun _ => false))
        (fun v => original ((vm v).getD "")) :=
    current_cnf_nusslein_finder_cost originalRows hd hl normalizeGroup hp
      (fun row => if cnfSignedTruth row (fun v => original ((vm v).getD "")) then 0 else 1)
  have hlen' : ∀ row∈rows,row.length≤3 := by
    intro row hm
    exact hlen row ((current_cnf_remove_tautologies_member originalRows row).mp hm).1
  have htotal : cnfSignedViolationCost groups.flatten (fun v => original ((vm v).getD ""))+
      cnfShortFamilyPenalty (cnfSignedPhysicalRows (fun v => (vm v).getD "") rows (fun _ => false)) original=
        cnfSignedViolationCost originalRows (fun v => original ((vm v).getD "")) := by
    rw [hgc,current_cnf_signed_residual_cost,
      ←current_cnf_signed_cost_width_three_split rows hlen',current_cnf_signed_tautology_cost]
  dsimp only [state] at he
  rw [htotal] at he
  exact ⟨(current_cnf_nusslein_filtered_caller_unit_minimum variableKeys used vm hv metadata originalRows
    hd hl hn hlen normalizeGroup hp initial hi hinputs original).1,he⟩

theorem current_cnf_nusslein_source_empty_caller_metadata_minimum (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (hv : ∀ key name,vm key=some name → name∈used)
    (originalRows : List (List Int)) (hd : originalRows.Nodup)
    (hl : ∀ row∈originalRows,row.Nodup) (hn : ∀ row∈originalRows,∀ lit∈row,lit≠0)
    (hlen : ∀ row∈originalRows,row.length≤3)
    (normalizeGroup : List (List Int) → List (List Int))
    (hp : ∀ g∈cnfCommonFilteredFind originalRows (fun _ => false),(normalizeGroup g.2).Perm g.2)
    (hinputs : ∀ row∈originalRows,∀ lit∈row,∃ name,vm lit.natAbs=some name)
    (original : String → Bool) :
    let groups := cnfNussleinFinderGroups originalRows normalizeGroup
    let names := cnfCommonTraceNames used 0 (groups.map List.length).sum
    let energy := fun x => pesNamedFiniteEnergy names
      (cnfNussleinFilteredCaller variableKeys used vm (fun _ => none)
        originalRows normalizeGroup cnfNussleinEmptyStore).2.2.2.2 x
    let minimum := cnfSignedViolationCost originalRows (fun v => original ((vm v).getD ""))
    (∀ x : String → Bool,(∀ name∈used,x name=original name) → minimum≤energy x) ∧
      ∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
        (∀ j : Fin (groups.map List.length).sum,
          let final := cnfNussleinFilteredCaller variableKeys used vm (fun _ => none) originalRows normalizeGroup cnfNussleinEmptyStore
          let label := (final.2.2.1 (cnfCallerSourceBase (cnfRemoveTautologies originalRows) variableKeys+1+j.val)).getD ""
          ∃ value,final.2.2.2.1 label=some value ∧ x label=cnfNaryMetadataEval value x) ∧
        energy x=minimum := by
  simpa only [current_cnf_nusslein_empty_store_energy,zero_add] using
    current_cnf_nusslein_filtered_caller_metadata_minimum variableKeys used vm hv (fun _ => none)
      originalRows hd hl hn hlen normalizeGroup hp cnfNussleinEmptyStore
      (by simp [cnfNussleinEmptyStore]) hinputs original

end CryptoQUBO
