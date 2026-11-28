module
public import CryptoQUBO.CurrentCnfCommonReadBounds
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfWholeDynamicRun {p : Nat} (base start : Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option ((String × String) × Nat))
    (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int) (order : List (Fin p))
    (groups : List ((Nat × Nat) × List (List Int)))
    (rows : List (List Int)) (excluded : List Int → Bool) (initial : PesNamedSparseState String) :
    CnfCommonCoupledState :=
  let common := cnfCommonDynamicRun base groups (List.finRange groups.length)
    (start,used,vm,metadata,cnfFirstDictionaryRun vm ids coeff order initial)
  (common.1,common.2.1,common.2.2.1,common.2.2.2.1,
    cnfShortFamilyRun (cnfSignedPhysicalRows (fun v => (common.2.2.1 v).getD "") rows excluded) common.2.2.2.2)

theorem current_cnf_whole_dynamic_dictionary_eq {p : Nat} (base start : Nat) (used : List String)
    (vm : Nat → Option String) (hb : ∀ key,vm key≠none → key≤base)
    (metadata : String → Option ((String × String) × Nat))
    (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int) (order : List (Fin p))
    (groups : List ((Nat × Nat) × List (List Int)))
    (hread : ∀ j : Fin groups.length,(groups.get j).1.1≤base ∧ (groups.get j).1.2≤base ∧
      ∀ code∈cnfCommonIndexedCodes groups j,code.2≤base)
    (rows : List (List Int)) (excluded : List Int → Bool) (initial : PesNamedSparseState String)
    (hinputs : ∀ row∈rows,∀ lit∈row,∃ name,vm lit.natAbs=some name) :
    cnfWholeDynamicRun base start used vm metadata ids coeff order groups rows excluded initial=
      cnfWholeDictionaryRun base start used vm metadata ids coeff order groups rows excluded initial := by
  have he := current_cnf_common_dynamic_dictionary_run base start used vm metadata
    (cnfFirstDictionaryRun vm ids coeff order initial) groups hread
  have hr := current_cnf_whole_dictionary_residual_original_reads base start used vm hb metadata
    ids coeff order groups rows excluded initial hinputs
  unfold cnfWholeDynamicRun
  rw [he]
  dsimp only
  change cnfSignedPhysicalRows
    (fun v => ((cnfCommonDictionaryRun base start used vm metadata
      (cnfFirstDictionaryRun vm ids coeff order initial) groups).2.2.1 v).getD "") rows excluded=
        cnfSignedPhysicalRows (fun v => (vm v).getD "") rows excluded at hr
  rw [hr]
  rfl

def cnfFilteredDynamicCaller (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option ((String × String) × Nat))
    (originalRows : List (List Int)) (initial : PesNamedSparseState String) : CnfCommonCoupledState :=
  let rows := cnfRemoveTautologies originalRows
  let firstGroups := cnfBinaryThreeFinder rows
  let order := List.finRange firstGroups.length
  let groups := cnfCommonFilteredFind rows (cnfCommonTaggedExcluded firstGroups)
  cnfWholeDynamicRun (cnfCallerSourceBase rows variableKeys) (cnfFirstFinderSourceCounter rows order)
    used vm metadata (cnfFirstFinderIds rows) (cnfFirstFinderCoeff rows) order groups rows
    (cnfFirstFinderExcluded rows) initial

theorem current_cnf_filtered_dynamic_caller_static (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (hkeys : ∀ key,vm key≠none ↔ key∈variableKeys)
    (metadata : String → Option ((String × String) × Nat))
    (originalRows : List (List Int)) (hd : originalRows.Nodup)
    (hl : ∀ row∈originalRows,row.Nodup) (hn : ∀ row∈originalRows,∀ lit∈row,lit≠0)
    (initial : PesNamedSparseState String)
    (hinputs : ∀ row∈originalRows,∀ lit∈row,∃ name,vm lit.natAbs=some name) :
    let rows := cnfRemoveTautologies originalRows
    let firstGroups := cnfBinaryThreeFinder rows
    let order := List.finRange firstGroups.length
    let groups := cnfCommonFilteredFind rows (cnfCommonTaggedExcluded firstGroups)
    cnfFilteredDynamicCaller variableKeys used vm metadata originalRows initial=
      cnfWholeDictionaryRun (cnfCallerSourceBase rows variableKeys) (cnfFirstFinderSourceCounter rows order)
        used vm metadata (cnfFirstFinderIds rows) (cnfFirstFinderCoeff rows) order groups rows
        (cnfFirstFinderExcluded rows) initial := by
  intro rows firstGroups order groups
  apply current_cnf_whole_dynamic_dictionary_eq
  · exact current_cnf_caller_source_base_variable rows variableKeys vm (fun key hk => (hkeys key).mp hk)
  · exact current_cnf_common_finder_read_bounds _ rows (cnfCommonTaggedExcluded firstGroups) (hd.filter _)
      (fun row hm => hl row ((current_cnf_remove_tautologies_member originalRows row).mp hm).1)
      (fun row hm => hn row ((current_cnf_remove_tautologies_member originalRows row).mp hm).1)
      (current_cnf_caller_source_base_literal rows variableKeys)
  · intro row hm lit hlit
    exact hinputs row ((current_cnf_remove_tautologies_member originalRows row).mp hm).1 lit hlit

theorem current_cnf_filtered_dynamic_caller_fresh_zero_set (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (hkeys : ∀ key,vm key≠none ↔ key∈variableKeys)
    (hv : ∀ key name,vm key=some name → name∈used)
    (metadata : String → Option ((String × String) × Nat))
    (originalRows : List (List Int)) (hd : originalRows.Nodup)
    (hl : ∀ row∈originalRows,row.Nodup) (hn : ∀ row∈originalRows,∀ lit∈row,lit≠0)
    (hlen : ∀ row∈originalRows,row.length≤3)
    (initial : PesNamedSparseState String) (hi : cnfCommonStoreReserved used initial)
    (hinputs : ∀ row∈originalRows,∀ lit∈row,∃ name,vm lit.natAbs=some name)
    (original : String → Bool) :
    let rows := cnfRemoveTautologies originalRows
    let order := List.finRange (cnfBinaryThreeFinder rows).length
    let groups := cnfCommonFilteredFind rows (cnfCommonTaggedExcluded (cnfBinaryThreeFinder rows))
    let names := cnfCommonTraceNames used (cnfFirstFinderSourceCounter rows order) groups.length
    (∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      pesNamedFiniteEnergy names (cnfFilteredDynamicCaller variableKeys used vm metadata originalRows initial).2.2.2.2 x=
        pesNamedFiniteEnergy names initial original) ↔
      ∀ row∈originalRows,cnfSignedTruth row (fun v => original ((vm v).getD ""))=true := by
  intro rows order groups names
  rw [current_cnf_filtered_dynamic_caller_static variableKeys used vm hkeys metadata originalRows hd hl hn initial hinputs]
  exact current_cnf_filtered_dictionary_fresh_zero_set (cnfCallerSourceBase rows variableKeys)
    (cnfFirstFinderSourceCounter rows order) used vm hv metadata originalRows hd hl hn hlen initial hi hinputs original

end CryptoQUBO
