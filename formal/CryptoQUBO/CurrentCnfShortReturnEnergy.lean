module
public import CryptoQUBO.CurrentCnfShortReturnFrames
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfSourceReturnedStore (result : ((String × String) → Option Int) × Int ×
    (Nat → Option String) × (String → Option PesTaggedMetadata)) : PesNamedSparseState String :=
  ⟨result.2.1,result.1⟩

def cnfShortSourceFinalUsed (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (rows : List (List Int)) : List String :=
  if rows=[] then used else
    (cnfFilteredFull30Caller variableKeys used vm (fun _ => none) rows cnfNussleinEmptyStore).2.1

def mixedSourceCnfFullUsed (base : Nat) (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound) (used : List String) (vm : Nat → Option String)
    (operations : List MixedPreludeOperation) (longRows shortRows : List (List Int))
    (variableKeys : List Nat) : List String :=
  let long := mixedSourceCnfNumericRun base limit hl used vm operations longRows
  cnfShortSourceFinalUsed variableKeys long.1.1.used long.2 shortRows

theorem current_cnf_short_source_used_mono (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (rows : List (List Int)) :
    ∀ name∈used,name∈cnfShortSourceFinalUsed variableKeys used vm rows := by
  unfold cnfShortSourceFinalUsed
  split_ifs
  · exact fun _ hn => hn
  · exact current_cnf_filtered_full30_used_mono variableKeys used vm (fun _ => none) rows cnfNussleinEmptyStore

theorem current_mixed_source_cnf_full_used_original_mono (base : Nat) (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound) (used : List String) (vm : Nat → Option String)
    (operations : List MixedPreludeOperation) (longRows shortRows : List (List Int))
    (variableKeys : List Nat) (hb : ∀ C∈longRows,∀ lit∈C,lit.natAbs≤base) :
    ∀ name∈used,name∈mixedSourceCnfFullUsed base limit hl used vm operations longRows shortRows variableKeys := by
  intro name hn
  apply current_cnf_short_source_used_mono
  rw [current_mixed_source_cnf_numeric_refines base limit hl used vm operations longRows hb]
  exact current_cnf_family_used_mono _ _ _ _ _ _ name
    (current_mixed_prelude_run_used_mono (cnfPreludeEmptyState used) operations name hn)

theorem current_cnf_short_source_returned_store (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (old : String → Option PesTaggedMetadata)
    (incoming : PesNamedSparseState String) (rows : List (List Int)) :
    cnfSourceReturnedStore (cnfShortSourceReturn variableKeys used vm old incoming rows)=
      if rows=[] then incoming else cnfSparseMerge incoming
        (cnfFilteredFull30Caller variableKeys used vm (fun _ => none) rows cnfNussleinEmptyStore).2.2.2.2 := by
  unfold cnfShortSourceReturn
  split_ifs <;> rfl

theorem current_cnf_short_source_return_energy {N : Nat} (names : Fin N → String)
    (variableKeys : List Nat) (used : List String) (vm : Nat → Option String)
    (old : String → Option PesTaggedMetadata) (incoming : PesNamedSparseState String)
    (rows : List (List Int)) (x : String → Bool) :
    pesNamedFiniteEnergy names (cnfSourceReturnedStore (cnfShortSourceReturn variableKeys used vm old incoming rows)) x=
      pesNamedFiniteEnergy names incoming x+
      if rows=[] then 0 else pesNamedFiniteEnergy names
        (cnfFilteredFull30Caller variableKeys used vm (fun _ => none) rows cnfNussleinEmptyStore).2.2.2.2 x := by
  rw [current_cnf_short_source_returned_store]
  split_ifs
  · omega
  · exact current_cnf_sparse_merge_energy names incoming _ x

theorem current_mixed_source_cnf_full_return_energy {N : Nat} (names : Fin N → String)
    (base : Nat) (limit : Option Nat) (hl : ∀ bound,limit=some bound → 3≤bound)
    (used : List String) (vm : Nat → Option String) (operations : List MixedPreludeOperation)
    (longRows shortRows : List (List Int)) (variableKeys : List Nat) (x : String → Bool) :
    let long := mixedSourceCnfNumericRun base limit hl used vm operations longRows
    pesNamedFiniteEnergy names (cnfSourceReturnedStore
      (mixedSourceCnfFullReturn base limit hl used vm operations longRows shortRows variableKeys)) x=
      pesNamedFiniteEnergy names long.1.2 x+
      if shortRows=[] then 0 else pesNamedFiniteEnergy names
        (cnfFilteredFull30Caller variableKeys long.1.1.used long.2 (fun _ => none) shortRows cnfNussleinEmptyStore).2.2.2.2 x :=
  current_cnf_short_source_return_energy names variableKeys _ _ _ _ shortRows x

theorem current_cnf_short_source_return_nonnegative {N : Nat} (names : Fin N → String)
    (variableKeys : List Nat) (used : List String) (vm : Nat → Option String)
    (old : String → Option PesTaggedMetadata) (incoming : PesNamedSparseState String)
    (rows : List (List Int)) (hi : ∀ x : String → Bool,0≤pesNamedFiniteEnergy names incoming x)
    (hs : ∀ x : String → Bool,0≤pesNamedFiniteEnergy names
      (cnfFilteredFull30Caller variableKeys used vm (fun _ => none) rows cnfNussleinEmptyStore).2.2.2.2 x) :
    ∀ x : String → Bool,0≤pesNamedFiniteEnergy names
      (cnfSourceReturnedStore (cnfShortSourceReturn variableKeys used vm old incoming rows)) x := by
  intro x
  rw [current_cnf_short_source_return_energy]
  split_ifs
  · exact add_nonneg (hi x) (le_refl 0)
  · exact add_nonneg (hi x) (hs x)

theorem current_cnf_short_source_return_zero_iff {N : Nat} (names : Fin N → String)
    (variableKeys : List Nat) (used : List String) (vm : Nat → Option String)
    (old : String → Option PesTaggedMetadata) (incoming : PesNamedSparseState String)
    (rows : List (List Int)) (x : String → Bool)
    (hi : 0≤pesNamedFiniteEnergy names incoming x)
    (hs : 0≤pesNamedFiniteEnergy names
      (cnfFilteredFull30Caller variableKeys used vm (fun _ => none) rows cnfNussleinEmptyStore).2.2.2.2 x) :
    pesNamedFiniteEnergy names (cnfSourceReturnedStore (cnfShortSourceReturn variableKeys used vm old incoming rows)) x=0 ↔
      pesNamedFiniteEnergy names incoming x=0 ∧
      (rows=[] ∨ pesNamedFiniteEnergy names
        (cnfFilteredFull30Caller variableKeys used vm (fun _ => none) rows cnfNussleinEmptyStore).2.2.2.2 x=0) := by
  rw [current_cnf_short_source_returned_store]
  by_cases h : rows=[]
  · simp [h]
  · rw [ite_eq_right h]
    simpa only [h,false_or] using current_cnf_sparse_merge_zero_iff names incoming
      (cnfFilteredFull30Caller variableKeys used vm (fun _ => none) rows cnfNussleinEmptyStore).2.2.2.2 x hi hs

end CryptoQUBO
