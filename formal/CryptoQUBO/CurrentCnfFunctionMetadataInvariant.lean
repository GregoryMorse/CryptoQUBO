module
public import CryptoQUBO.CurrentCnfMixedMetadata
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_only_function_empty : cnfOnlyFunctionMetadata (fun _ => none) := by
  intro name value he
  cases he

theorem current_cnf_only_function_update (metadata : String → Option (List String × Nat × Nat))
    (h : cnfOnlyFunctionMetadata metadata) (name : String) (value : List String × Nat × Nat) (hv : value.2.1=0) :
    cnfOnlyFunctionMetadata (Function.update metadata name (some value)) := by
  intro key v he
  by_cases hk : key=name
  · subst key
    simp only [Function.update_self,Option.some.injEq] at he
    subst v
    exact hv
  · apply h key v
    simpa [Function.update_apply,hk] using he

theorem current_cnf_only_function_writes (metadata : String → Option (List String × Nat × Nat))
    (writes : List (String × (List String × Nat × Nat))) (h : cnfOnlyFunctionMetadata metadata)
    (hw : ∀ p∈writes,p.2.2.1=0) : cnfOnlyFunctionMetadata (cnfNussleinLongMetadataRun writes metadata) := by
  induction writes generalizing metadata with
  | nil => exact h
  | cons p rest ih =>
    exact ih _ (current_cnf_only_function_update metadata h p.1 p.2 (hw p (by simp)))
      (fun q hq => hw q (List.mem_cons_of_mem p hq))

theorem current_cnf_only_function_long_step {n : Nat} (base : Nat) (flags : Assignment n)
    (keys : Fin n → Nat) (initial : CnfNussleinLongState) (h : cnfOnlyFunctionMetadata initial.2.2.2.1) :
    cnfOnlyFunctionMetadata (cnfNussleinLongStateStep base flags keys initial).2.2.2.1 := by
  apply current_cnf_only_function_writes _ _ h
  intro p hp
  obtain ⟨j,rfl⟩ := List.mem_ofFn.mp hp
  rfl

theorem current_cnf_only_function_long_recursive (base fuel n : Nat) (flags : Assignment n)
    (keys : Fin n → Nat) (initial : CnfNussleinLongState) (h : cnfOnlyFunctionMetadata initial.2.2.2.1) :
    cnfOnlyFunctionMetadata (cnfNussleinLongRecursiveState base fuel n flags keys initial).1.2.2.2.1 := by
  induction fuel generalizing n initial with
  | zero => exact h
  | succ fuel ih =>
    by_cases hn : n≤3
    · simpa only [cnfNussleinLongRecursiveState,hn,↓reduceIte] using h
    · simp only [cnfNussleinLongRecursiveState,hn,↓reduceIte]
      exact ih _ _ _ _ (current_cnf_only_function_long_step base flags keys initial h)

theorem current_cnf_only_function_long_family (base : Nat) (rows : List (List (Bool × Nat)))
    (initial : CnfNussleinLongState) (h : cnfOnlyFunctionMetadata initial.2.2.2.1) :
    cnfOnlyFunctionMetadata (cnfNussleinLongFamily base rows initial).1.2.2.2.1 := by
  induction rows generalizing initial with
  | nil => exact h
  | cons row rest ih =>
    apply ih
    exact current_cnf_only_function_long_recursive base row.length row.length _ _ initial h

theorem current_cnf_only_function_long_phase (base : Nat) (rows : List (List (Bool × Nat)))
    (initial : CnfNussleinLongState) (h : cnfOnlyFunctionMetadata initial.2.2.2.1) :
    cnfOnlyFunctionMetadata (cnfNussleinLongPhase base rows initial).1.2.2.2.1 :=
  current_cnf_only_function_long_family base (cnfNussleinLongPopRows rows) initial h

theorem current_cnf_only_function_named {p : Nat} (kind : Fin p → Fin 8)
    (a b c labels : Fin p → String) (order : List (Fin p))
    (metadata : String → Option (List String × Nat × Nat)) (h : cnfOnlyFunctionMetadata metadata) :
    cnfOnlyFunctionMetadata (cnfNussleinMetadataRun kind a b c labels order metadata) := by
  induction order generalizing metadata with
  | nil => exact h
  | cons j rest ih =>
    apply ih
    apply current_cnf_only_function_update _ h
    unfold cnfNussleinMetadataValue
    split <;> rfl

theorem current_cnf_only_function_group (base : Nat) (groups : List (List (List Int)))
    (initial : CnfNussleinGroupState) (h : cnfOnlyFunctionMetadata initial.2.2.2.1) :
    cnfOnlyFunctionMetadata (cnfNussleinGroupRun base groups initial).2.2.2.1 := by
  induction groups generalizing initial with
  | nil => exact h
  | cons rows rest ih =>
    apply ih
    exact current_cnf_only_function_named _ _ _ _ _ _ _ h

theorem current_cnf_only_function_caller (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option (List String × Nat × Nat))
    (rows : List (List Int)) (normalizeGroup : List (List Int) → List (List Int)) (store : PesNamedSparseState String)
    (h : cnfOnlyFunctionMetadata metadata) : cnfOnlyFunctionMetadata
      (cnfNussleinFilteredCaller variableKeys used vm metadata rows normalizeGroup store).2.2.2.1 :=
  current_cnf_only_function_group _ _ _ h

theorem current_cnf_only_function_merge (old fresh : String → Option (List String × Nat × Nat))
    (ho : cnfOnlyFunctionMetadata old) (hf : cnfOnlyFunctionMetadata fresh) :
    cnfOnlyFunctionMetadata (cnfMetadataMerge old fresh) := by
  intro name value he
  cases h : fresh name with
  | none => exact ho name value (by simpa [cnfMetadataMerge,h] using he)
  | some v =>
    have hv : v=value := by simpa [cnfMetadataMerge,h] using he
    subst value
    exact hf name v h

theorem current_cnf_only_function_source_final (variableKeys : List Nat) (initial : CnfNussleinGroupState)
    (rows : List (List Int)) (normalizeGroup : List (List Int) → List (List Int)) (dictionaryKeys : List (String × String))
    (h : cnfOnlyFunctionMetadata initial.2.2.2.1) : cnfOnlyFunctionMetadata
      (cnfNussleinSourceFinal variableKeys initial rows normalizeGroup dictionaryKeys).2.2.2.1 := by
  unfold cnfNussleinSourceFinal
  split
  · exact h
  · exact current_cnf_only_function_merge _ _ h
      (current_cnf_only_function_caller variableKeys initial.2.1 initial.2.2.1 (fun _ => none)
        rows normalizeGroup cnfNussleinEmptyStore current_cnf_only_function_empty)

theorem current_cnf_function_caller_reserved_frame (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option (List String × Nat × Nat))
    (rows : List (List Int)) (normalizeGroup : List (List Int) → List (List Int)) (store : PesNamedSparseState String)
    (name : String) (hn : name∈used) :
    (cnfNussleinFilteredCaller variableKeys used vm metadata rows normalizeGroup store).2.2.2.1 name=metadata name :=
  current_cnf_nusslein_group_metadata_frame _ _ _ name hn

theorem current_cnf_function_source_final_reserved_frame (variableKeys : List Nat) (initial : CnfNussleinGroupState)
    (rows : List (List Int)) (normalizeGroup : List (List Int) → List (List Int)) (dictionaryKeys : List (String × String))
    (name : String) (hn : name∈initial.2.1) :
    (cnfNussleinSourceFinal variableKeys initial rows normalizeGroup dictionaryKeys).2.2.2.1 name=initial.2.2.2.1 name := by
  unfold cnfNussleinSourceFinal
  split
  · rfl
  · change cnfMetadataMerge initial.2.2.2.1
      (cnfNussleinFilteredCaller variableKeys initial.2.1 initial.2.2.1 (fun _ => none)
        rows normalizeGroup cnfNussleinEmptyStore).2.2.2.1 name=_
    rw [cnfMetadataMerge,current_cnf_function_caller_reserved_frame variableKeys initial.2.1 initial.2.2.1
      (fun _ => none) rows normalizeGroup cnfNussleinEmptyStore name hn]

end CryptoQUBO
