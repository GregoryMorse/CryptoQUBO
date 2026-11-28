module
public import CryptoQUBO.CurrentCnfCommonFull30Trace
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] cnfCommonFull30Row cnfCommonFull30Packet
set_option maxHeartbeats 40000

def cnfWholeFull30Run {p : Nat} (base start : Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option ((String × String) × Nat))
    (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int) (order : List (Fin p))
    (groups : List ((Nat × Nat) × List (List Int)))
    (rows : List (List Int)) (excluded : List Int → Bool) (initial : PesNamedSparseState String) :
    CnfCommonCoupledState :=
  let common := cnfCommonFull30DynamicRun base groups (List.finRange groups.length)
    (start,used,vm,metadata,cnfFirstDictionaryRun vm ids coeff order initial)
  (common.1,common.2.1,common.2.2.1,common.2.2.2.1,
    cnfShortFamilyRun (cnfSignedPhysicalRows (fun v => (common.2.2.1 v).getD "") rows excluded) common.2.2.2.2)

theorem current_cnf_whole_full30_run {p : Nat} (base start : Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option ((String × String) × Nat))
    (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int) (order : List (Fin p))
    (groups : List ((Nat × Nat) × List (List Int)))
    (rows : List (List Int)) (excluded : List Int → Bool) (initial : PesNamedSparseState String) :
    cnfWholeFull30Run base start used vm metadata ids coeff order groups rows excluded initial=
      cnfWholeDynamicRun base start used vm metadata ids coeff order groups rows excluded initial := by
  exact congrArg (fun common : CnfCommonCoupledState =>
    (common.1,common.2.1,common.2.2.1,common.2.2.2.1,
      cnfShortFamilyRun (cnfSignedPhysicalRows (fun v => (common.2.2.1 v).getD "") rows excluded) common.2.2.2.2))
    (current_cnf_common_full30_dynamic_run base groups (List.finRange groups.length)
      (start,used,vm,metadata,cnfFirstDictionaryRun vm ids coeff order initial))

def cnfFilteredFull30Caller (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option ((String × String) × Nat))
    (originalRows : List (List Int)) (initial : PesNamedSparseState String) : CnfCommonCoupledState :=
  let rows := cnfRemoveTautologies originalRows
  let firstGroups := cnfBinaryThreeFinder rows
  let order := List.finRange firstGroups.length
  let groups := cnfCommonFilteredFind rows (cnfCommonTaggedExcluded firstGroups)
  cnfWholeFull30Run (cnfCallerSourceBase rows variableKeys) (cnfFirstFinderSourceCounter rows order)
    used vm metadata (cnfFirstFinderIds rows) (cnfFirstFinderCoeff rows) order groups rows
    (cnfFirstFinderExcluded rows) initial

theorem current_cnf_filtered_full30_caller_eq (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option ((String × String) × Nat))
    (originalRows : List (List Int)) (initial : PesNamedSparseState String) :
    cnfFilteredFull30Caller variableKeys used vm metadata originalRows initial=
      cnfFilteredDynamicCaller variableKeys used vm metadata originalRows initial := by
  exact current_cnf_whole_full30_run _ _ _ _ _ _ _ _ _ _ _ _

theorem current_cnf_filtered_full30_caller_fresh_zero_set (variableKeys : List Nat) (used : List String)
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
      pesNamedFiniteEnergy names (cnfFilteredFull30Caller variableKeys used vm metadata originalRows initial).2.2.2.2 x=
        pesNamedFiniteEnergy names initial original) ↔
      ∀ row∈originalRows,cnfSignedTruth row (fun v => original ((vm v).getD ""))=true := by
  intro rows order groups names
  rw [current_cnf_filtered_full30_caller_eq]
  exact current_cnf_filtered_dynamic_caller_fresh_zero_set variableKeys used vm hkeys hv metadata
    originalRows hd hl hn hlen initial hi hinputs original

end CryptoQUBO
