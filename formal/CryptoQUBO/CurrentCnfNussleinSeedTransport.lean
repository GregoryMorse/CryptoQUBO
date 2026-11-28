module
public import CryptoQUBO.CurrentCnfMetadataMerge
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNussleinSeed (metadata : String → Option (List String × Nat × Nat))
    (store : PesNamedSparseState String) (state : CnfNussleinGroupState) : CnfNussleinGroupState :=
  (state.1,state.2.1,state.2.2.1,cnfMetadataMerge metadata state.2.2.2.1,cnfSparseMerge store state.2.2.2.2)

theorem current_cnf_nusslein_named_merge_run {p : Nat} (kind : Fin p → Fin 8)
    (a b c labels : Fin p → String) (order : List (Fin p)) (old fresh : PesNamedSparseState String) :
    cnfNussleinNamedRun kind a b c labels order (cnfSparseMerge old fresh)=
      cnfSparseMerge old (cnfNussleinNamedRun kind a b c labels order fresh) := by
  induction order generalizing fresh with
  | nil => rfl
  | cons j rest ih =>
    change cnfNussleinNamedRun kind a b c labels rest
      (pesNamedEmissionEventRun (cnfSparseMerge old fresh) (cnfNussleinEvents (kind j) (a j) (b j) (c j) (labels j)))=_
    rw [current_cnf_sparse_merge_events,ih]
    rfl

theorem current_cnf_nusslein_group_step_seed (base : Nat) (rows : List (List Int))
    (metadata : String → Option (List String × Nat × Nat)) (store : PesNamedSparseState String)
    (initial : CnfNussleinGroupState) :
    cnfNussleinGroupStep base (cnfNussleinSeed metadata store initial) rows=
      cnfNussleinSeed metadata store (cnfNussleinGroupStep base initial rows) := by
  simp only [cnfNussleinGroupStep,cnfNussleinSeed,cnfNussleinDynamicHelper,
    current_cnf_nusslein_metadata_merge_run,current_cnf_nusslein_named_merge_run]
  rfl

theorem current_cnf_nusslein_group_run_seed (base : Nat) (groups : List (List (List Int)))
    (metadata : String → Option (List String × Nat × Nat)) (store : PesNamedSparseState String)
    (initial : CnfNussleinGroupState) :
    cnfNussleinGroupRun base groups (cnfNussleinSeed metadata store initial)=
      cnfNussleinSeed metadata store (cnfNussleinGroupRun base groups initial) := by
  induction groups generalizing initial with
  | nil => rfl
  | cons rows rest ih =>
    change cnfNussleinGroupRun base rest (cnfNussleinGroupStep base (cnfNussleinSeed metadata store initial) rows)=_
    rw [current_cnf_nusslein_group_step_seed,ih]
    rfl

theorem current_cnf_nusslein_short_merge_run (rows : List (Bool × List (Bool × String)))
    (old fresh : PesNamedSparseState String) :
    cnfShortFamilyRun rows (cnfSparseMerge old fresh)=cnfSparseMerge old (cnfShortFamilyRun rows fresh) := by
  induction rows generalizing fresh with
  | nil => rfl
  | cons row rest ih =>
    change cnfShortFamilyRun rest (pesNamedEmissionEventRun (cnfSparseMerge old fresh) (cnfShortEvents row.1 row.2))=_
    rw [current_cnf_sparse_merge_events,ih]
    rfl

theorem current_cnf_nusslein_whole_run_seed (base : Nat) (groups : List (List (List Int)))
    (rows : List (List Int)) (metadata : String → Option (List String × Nat × Nat))
    (store : PesNamedSparseState String) (initial : CnfNussleinGroupState) :
    cnfNussleinWholeRun base groups rows (cnfNussleinSeed metadata store initial)=
      cnfNussleinSeed metadata store (cnfNussleinWholeRun base groups rows initial) := by
  unfold cnfNussleinWholeRun
  rw [current_cnf_nusslein_group_run_seed]
  simp only [cnfNussleinSeed,current_cnf_nusslein_short_merge_run]
  rfl

theorem current_cnf_nusslein_caller_seed (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (old fresh : String → Option (List String × Nat × Nat))
    (a b : PesNamedSparseState String) (rows : List (List Int))
    (normalizeGroup : List (List Int) → List (List Int)) :
    cnfNussleinFilteredCaller variableKeys used vm (cnfMetadataMerge old fresh) rows normalizeGroup (cnfSparseMerge a b)=
      cnfNussleinSeed old a (cnfNussleinFilteredCaller variableKeys used vm fresh rows normalizeGroup b) := by
  exact current_cnf_nusslein_whole_run_seed _ _ _ old a (0,used,vm,fresh,b)

theorem current_cnf_nusslein_caller_separate (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option (List String × Nat × Nat))
    (store : PesNamedSparseState String) (hc : cnfSparseCanonical store.entries) (rows : List (List Int))
    (normalizeGroup : List (List Int) → List (List Int)) :
    cnfNussleinFilteredCaller variableKeys used vm metadata rows normalizeGroup store=
      cnfNussleinSeed metadata store (cnfNussleinFilteredCaller variableKeys used vm (fun _ => none)
        rows normalizeGroup cnfNussleinEmptyStore) := by
  simpa only [current_cnf_metadata_merge_empty,current_cnf_sparse_merge_empty store hc] using
    current_cnf_nusslein_caller_seed variableKeys used vm metadata (fun _ => none) store cnfNussleinEmptyStore rows normalizeGroup

end CryptoQUBO
