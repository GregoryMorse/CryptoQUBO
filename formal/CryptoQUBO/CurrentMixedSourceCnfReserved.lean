module
public import CryptoQUBO.CurrentCnfFamilyStoreReserved
public import CryptoQUBO.CurrentCnfFamilyTaggedReserved
public import CryptoQUBO.CurrentMixedSourceCnfSparseInvariants
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_numeric_physical_rows_reserved (used : List String) (vm : Nat → Option String)
    (rows : List (List Int))
    (hi : ∀ C∈rows,∀ lit∈C,∃ name,vm lit.natAbs=some name ∧ name∈used) :
    ∀ C∈rows.map (cnfNumericPhysicalRow vm),∀ p∈C,p.2∈used := by
  intro C hC p hp
  obtain ⟨raw,hm,rfl⟩ := List.mem_map.mp hC
  obtain ⟨lit,hlit,rfl⟩ := List.mem_map.mp hp
  obtain ⟨name,hvm,hused⟩ := hi raw hm lit hlit
  simpa [cnfNumericPhysicalLiteral,hvm] using hused

theorem current_mixed_source_cnf_numeric_store_reserved (base : Nat) (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound) (used : List String) (vm : Nat → Option String)
    (maps : List MixedSourceMap) (operations : List MixedPreludeOperation)
    (he : mixedSourceOperations limit (cnfPreludeEmptyState used) maps=some operations)
    (hinputs : ∀ map∈maps,∀ name∈mixedSourceWires map,name∈used)
    (hproviders : ∀ map∈maps,MixedSourceProvider map)
    (rows : List (List Int)) (hb : ∀ C∈rows,∀ lit∈C,lit.natAbs≤base)
    (hi : ∀ C∈rows,∀ lit∈C,∃ name,vm lit.natAbs=some name ∧ name∈used) :
    cnfCommonStoreReserved (mixedSourceCnfNumericRun base limit hl used vm operations rows).1.1.used
      (mixedSourceCnfNumericRun base limit hl used vm operations rows).1.2 := by
  let state := cnfPreludeEmptyState used
  let cursor := (mixedPreludeCallerRun state operations,mixedPreludeSparseRun state operations cnfNussleinEmptyStore)
  have h := current_cnf_prelude_empty_ready used
  have ha := current_mixed_source_ready limit state used maps operations he h hinputs hproviders
  have hp := current_mixed_prelude_run_support state used operations cnfNussleinEmptyStore h ha.1
    (by simp [cnfNussleinEmptyStore])
  have hc : cnfSparseCanonical cursor.2.entries := current_mixed_prelude_run_canonical state operations
    cnfNussleinEmptyStore (by intro key he;cases he)
  have hs : cnfCommonStoreReserved cursor.1.used cursor.2 := by
    intro a b value hv
    have hn : value≠0 := by
      intro hz
      subst value
      exact hc (a,b) hv
    have hh : (cursor.2.entries (a,b)).getD 0≠0 := by
      rw [hv]
      exact hn
    exact hp a b hh
  have hrows := current_cnf_numeric_physical_rows_reserved used vm rows hi
  rw [current_mixed_source_cnf_numeric_refines base limit hl used vm operations rows hb]
  exact current_cnf_family_optional_store_reserved limit hl cursor _
    (fun C hC p hp => current_mixed_prelude_run_used_mono state operations p.2 (hrows C hC p hp)) hs

theorem current_mixed_source_cnf_numeric_tagged_reserved (base : Nat) (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound) (used : List String) (vm : Nat → Option String)
    (maps : List MixedSourceMap) (operations : List MixedPreludeOperation)
    (he : mixedSourceOperations limit (cnfPreludeEmptyState used) maps=some operations)
    (hinputs : ∀ map∈maps,∀ name∈mixedSourceWires map,name∈used)
    (hproviders : ∀ map∈maps,MixedSourceProvider map)
    (rows : List (List Int)) (hb : ∀ C∈rows,∀ lit∈C,lit.natAbs≤base)
    (hi : ∀ C∈rows,∀ lit∈C,∃ name,vm lit.natAbs=some name ∧ name∈used) :
    cnfPreludeTaggedReserved (mixedSourceCnfNumericRun base limit hl used vm operations rows).1.1.used
      (mixedSourceCnfNumericRun base limit hl used vm operations rows).1.1.dictionary.values := by
  let state := cnfPreludeEmptyState used
  let cursor := (mixedPreludeCallerRun state operations,mixedPreludeSparseRun state operations cnfNussleinEmptyStore)
  have h := current_cnf_prelude_empty_ready used
  have ha := current_mixed_source_ready limit state used maps operations he h hinputs hproviders
  have hr := current_mixed_prelude_run_ready state used operations h ha.1
  have hv := current_mixed_prelude_run_valid state operations current_cnf_prelude_dictionary_empty
  have hrows := current_cnf_numeric_physical_rows_reserved used vm rows hi
  rw [current_mixed_source_cnf_numeric_refines base limit hl used vm operations rows hb]
  exact current_cnf_family_optional_tagged_reserved limit hl cursor _ used hr hv
    (fun C hC p hp => current_pes_tagged_available_names_mono _ _ used p.2 (hrows C hC p hp))

end CryptoQUBO
