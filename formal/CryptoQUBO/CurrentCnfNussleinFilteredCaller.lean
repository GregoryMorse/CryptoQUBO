module
public import CryptoQUBO.CurrentCnfNussleinFinderCoverage
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNussleinFilteredCaller (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option (List String × Nat × Nat))
    (originalRows : List (List Int)) (normalizeGroup : List (List Int) → List (List Int))
    (initial : PesNamedSparseState String) : CnfNussleinGroupState :=
  let rows := cnfRemoveTautologies originalRows
  cnfNussleinWholeRun (cnfCallerSourceBase rows variableKeys)
    (cnfNussleinFinderGroups originalRows normalizeGroup) rows (0,used,vm,metadata,initial)

theorem current_cnf_nusslein_filtered_caller_fresh_zero_set (variableKeys : List Nat) (used : List String)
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
    (∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      pesNamedFiniteEnergy names
        (cnfNussleinFilteredCaller variableKeys used vm metadata originalRows normalizeGroup initial).2.2.2.2 x=
          pesNamedFiniteEnergy names initial original) ↔
      ∀ row∈originalRows,cnfSignedTruth row (fun v => original ((vm v).getD ""))=true := by
  intro groups names
  let rows := cnfRemoveTautologies originalRows
  let base := cnfCallerSourceBase rows variableKeys
  let state : CnfNussleinGroupState := (0,used,vm,metadata,initial)
  have hg := current_cnf_nusslein_finder_row originalRows hd hl normalizeGroup hp
  have hrow : ∀ group∈groups,∀ row∈group,row∈originalRows ∧ row∈rows ∧ row.length=3 := by
    intro group hm row hr
    have h := hg group hm row hr
    exact ⟨h.1,(current_cnf_remove_tautologies_member originalRows row).mpr ⟨h.1,h.2.1⟩,h.2.2⟩
  have he := current_cnf_nusslein_whole_fresh_zero_set base groups rows state hv
    (fun g hg r hr => (hrow g hg r hr).2.2)
    (fun g hg r hr => hn r (hrow g hg r hr).1)
    (fun g hg r hr lit hm => current_cnf_caller_source_base_literal rows variableKeys r (hrow g hg r hr).2.1 lit hm)
    (fun g hg r hr => hinputs r (hrow g hg r hr).1)
    (fun r hr lit hm => current_cnf_caller_source_base_literal rows variableKeys r hr lit hm)
    (fun r hr => hinputs r ((current_cnf_remove_tautologies_member originalRows r).mp hr).1) hi original
  exact he.trans (current_cnf_nusslein_finder_short_truth originalRows hd hl hlen normalizeGroup hp _)

def cnfNussleinEmptyStore : PesNamedSparseState String := ⟨0,fun _ => none⟩

theorem current_cnf_nusslein_empty_store_energy {N : Nat} (names : Fin N → String) (x : String → Bool) :
    pesNamedFiniteEnergy names cnfNussleinEmptyStore x=0 := by
  simp [pesNamedFiniteEnergy,cnfNussleinEmptyStore]

theorem current_cnf_nusslein_source_empty_caller_zero_set (variableKeys : List Nat) (used : List String)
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
    (∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      pesNamedFiniteEnergy names
        (cnfNussleinFilteredCaller variableKeys used vm (fun _ => none)
          originalRows normalizeGroup cnfNussleinEmptyStore).2.2.2.2 x=0) ↔
      ∀ row∈originalRows,cnfSignedTruth row (fun v => original ((vm v).getD ""))=true := by
  intro groups names
  simpa only [current_cnf_nusslein_empty_store_energy] using
    current_cnf_nusslein_filtered_caller_fresh_zero_set variableKeys used vm hv (fun _ => none)
      originalRows hd hl hn hlen normalizeGroup hp cnfNussleinEmptyStore
      (by simp [cnfNussleinEmptyStore]) hinputs original

end CryptoQUBO
