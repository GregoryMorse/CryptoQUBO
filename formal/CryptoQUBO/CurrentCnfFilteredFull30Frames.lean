module
public import CryptoQUBO.CurrentCnfFull30DynamicFrames
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_whole_full30_numeric_frame {p : Nat} (base start : Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option ((String × String) × Nat))
    (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int) (order : List (Fin p))
    (groups : List ((Nat × Nat) × List (List Int))) (rows : List (List Int))
    (excluded : List Int → Bool) (initial : PesNamedSparseState String) (key : Nat) (hk : key≤base) :
    (cnfWholeFull30Run base start used vm metadata ids coeff order groups rows excluded initial).2.2.1 key=vm key :=
  current_cnf_full30_dynamic_numeric_frame base groups (List.finRange groups.length) _ key hk

theorem current_cnf_whole_full30_used_mono {p : Nat} (base start : Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option ((String × String) × Nat))
    (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int) (order : List (Fin p))
    (groups : List ((Nat × Nat) × List (List Int))) (rows : List (List Int))
    (excluded : List Int → Bool) (initial : PesNamedSparseState String) :
    ∀ name∈used,name∈(cnfWholeFull30Run base start used vm metadata ids coeff order groups rows excluded initial).2.1 :=
  current_cnf_full30_dynamic_used_mono base groups (List.finRange groups.length)
    (start,used,vm,metadata,cnfFirstDictionaryRun vm ids coeff order initial)

theorem current_cnf_whole_full30_binary_frame {p : Nat} (base start : Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option ((String × String) × Nat))
    (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int) (order : List (Fin p))
    (groups : List ((Nat × Nat) × List (List Int))) (rows : List (List Int))
    (excluded : List Int → Bool) (initial : PesNamedSparseState String) (name : String) (hn : name∈used) :
    (cnfWholeFull30Run base start used vm metadata ids coeff order groups rows excluded initial).2.2.2.1 name=metadata name :=
  current_cnf_full30_dynamic_binary_old_frame base groups (List.finRange groups.length) _ name hn

theorem current_cnf_filtered_full30_numeric_frame (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option ((String × String) × Nat))
    (rows : List (List Int)) (initial : PesNamedSparseState String)
    (hkeys : ∀ key,vm key≠none → key∈variableKeys) :
    ∀ key,vm key≠none → (cnfFilteredFull30Caller variableKeys used vm metadata rows initial).2.2.1 key=vm key := by
  intro key hk
  exact current_cnf_whole_full30_numeric_frame _ _ _ _ _ _ _ _ _ _ _ _ key
    (current_cnf_caller_source_base_variable (cnfRemoveTautologies rows) variableKeys vm hkeys key hk)

theorem current_cnf_filtered_full30_used_mono (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option ((String × String) × Nat))
    (rows : List (List Int)) (initial : PesNamedSparseState String) :
    ∀ name∈used,name∈(cnfFilteredFull30Caller variableKeys used vm metadata rows initial).2.1 :=
  current_cnf_whole_full30_used_mono _ _ _ _ _ _ _ _ _ _ _ _

theorem current_cnf_filtered_full30_tagged_frame (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (old : String → Option PesTaggedMetadata)
    (rows : List (List Int)) (initial : PesNamedSparseState String) (name : String) (hn : name∈used) :
    cnfShortTaggedMetadata old
      (cnfFilteredFull30Caller variableKeys used vm (fun _ => none) rows initial).2.2.2.1 name=old name := by
  let rs := cnfRemoveTautologies rows
  let order := List.finRange (cnfBinaryThreeFinder rs).length
  have hf := current_cnf_whole_full30_binary_frame (cnfCallerSourceBase rs variableKeys)
    (cnfFirstFinderSourceCounter rs order) used vm (fun _ => none)
    (cnfFirstFinderIds rs) (cnfFirstFinderCoeff rs) order
    (cnfCommonFilteredFind rs (cnfCommonTaggedExcluded (cnfBinaryThreeFinder rs))) rs
    (cnfFirstFinderExcluded rs) initial name hn
  change (cnfFilteredFull30Caller variableKeys used vm (fun _ => none) rows initial).2.2.2.1 name=none at hf
  simp [cnfShortTaggedMetadata,hf]

end CryptoQUBO
