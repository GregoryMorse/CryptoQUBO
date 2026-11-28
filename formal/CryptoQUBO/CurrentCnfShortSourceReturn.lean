module
public import CryptoQUBO.CurrentCnfFull30DictionaryDomain
public import CryptoQUBO.CurrentCnfFilteredMergedCorrect
public import CryptoQUBO.CurrentMixedSourceCnfReserved
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Exact source return objects: coefficient dictionary, offset, complete numeric
-- map, and joined tagged submap. The local helper counter is not returned.
def cnfShortSourceReturn (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (old : String → Option PesTaggedMetadata)
    (incoming : PesNamedSparseState String) (rows : List (List Int)) :
    ((String × String) → Option Int) × Int × (Nat → Option String) × (String → Option PesTaggedMetadata) :=
  if rows=[] then (incoming.entries,incoming.offset,vm,old)
  else
    let short := cnfFilteredFull30Caller variableKeys used vm (fun _ => none) rows cnfNussleinEmptyStore
    let merged := cnfSparseMerge incoming short.2.2.2.2
    (merged.entries,merged.offset,short.2.2.1,cnfShortTaggedMetadata old short.2.2.2.1)

-- Ordered add_bqm loop, parameterized by the actual dictionary's key iteration.
def cnfShortSourceDictionaryReturn (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (old : String → Option PesTaggedMetadata)
    (incoming : PesNamedSparseState String) (rows : List (List Int))
    (keys : List (String × String)) :
    ((String × String) → Option Int) × Int × (Nat → Option String) × (String → Option PesTaggedMetadata) :=
  if rows=[] then (incoming.entries,incoming.offset,vm,old)
  else
    let short := cnfFilteredFull30Caller variableKeys used vm (fun _ => none) rows cnfNussleinEmptyStore
    let merged := cnfSparseDictionaryMerge incoming short.2.2.2.2 keys
    (merged.entries,merged.offset,short.2.2.1,cnfShortTaggedMetadata old short.2.2.2.1)

def mixedSourceCnfFullReturn (base : Nat) (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound) (used : List String) (vm : Nat → Option String)
    (operations : List MixedPreludeOperation) (longRows shortRows : List (List Int))
    (variableKeys : List Nat) :
    ((String × String) → Option Int) × Int × (Nat → Option String) × (String → Option PesTaggedMetadata) :=
  let long := mixedSourceCnfNumericRun base limit hl used vm operations longRows
  cnfShortSourceReturn variableKeys long.1.1.used long.2 long.1.1.dictionary.values long.1.2 shortRows

theorem current_cnf_short_source_return_empty (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (old : String → Option PesTaggedMetadata)
    (incoming : PesNamedSparseState String) :
    cnfShortSourceReturn variableKeys used vm old incoming []=(incoming.entries,incoming.offset,vm,old) := rfl

theorem current_cnf_short_source_return_nonempty (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (old : String → Option PesTaggedMetadata)
    (incoming : PesNamedSparseState String) (rows : List (List Int)) (h : rows≠[]) :
    let short := cnfFilteredFull30Caller variableKeys used vm (fun _ => none) rows cnfNussleinEmptyStore
    let merged := cnfSparseMerge incoming short.2.2.2.2
    cnfShortSourceReturn variableKeys used vm old incoming rows=
      (merged.entries,merged.offset,short.2.2.1,cnfShortTaggedMetadata old short.2.2.2.1) := by
  simp only [cnfShortSourceReturn,ite_eq_right h]

theorem current_cnf_short_source_dictionary_return (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (old : String → Option PesTaggedMetadata)
    (incoming : PesNamedSparseState String) (rows : List (List Int))
    (hc : cnfSparseCanonical incoming.entries) (keys : List (String × String)) (hn : keys.Nodup)
    (he : ∀ key,key∈keys ↔
      (cnfFilteredFull30Caller variableKeys used vm (fun _ => none) rows cnfNussleinEmptyStore).2.2.2.2.entries key≠none) :
    cnfShortSourceDictionaryReturn variableKeys used vm old incoming rows keys=
      cnfShortSourceReturn variableKeys used vm old incoming rows := by
  have hr := current_cnf_filtered_full30_dictionary_ready variableKeys used vm (fun _ => none) rows
    cnfNussleinEmptyStore current_cnf_sparse_empty_ready
  have hk : ∀ key∈keys,pesNamedSparseKey key.1 key.2=key := fun key hm => hr.1 key ((he key).mp hm)
  have hd : ∀ key,key∉keys →
      ((cnfFilteredFull30Caller variableKeys used vm (fun _ => none) rows cnfNussleinEmptyStore).2.2.2.2.entries key).getD 0=0 := by
    intro key hn
    have hh : (cnfFilteredFull30Caller variableKeys used vm (fun _ => none) rows cnfNussleinEmptyStore).2.2.2.2.entries key=none := by
      by_contra hh
      exact hn ((he key).mpr hh)
    simp [hh]
  unfold cnfShortSourceDictionaryReturn cnfShortSourceReturn
  split_ifs
  · rfl
  · dsimp only
    rw [current_cnf_sparse_dictionary_merge incoming _ keys hc hn hk hd]

theorem current_cnf_short_source_dictionary_realizable (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (old : String → Option PesTaggedMetadata)
    (incoming : PesNamedSparseState String) (rows : List (List Int))
    (hc : cnfSparseCanonical incoming.entries) :
    ∃ keys : List (String × String),keys.Nodup ∧
      (∀ key,key∈keys ↔
        (cnfFilteredFull30Caller variableKeys used vm (fun _ => none) rows cnfNussleinEmptyStore).2.2.2.2.entries key≠none) ∧
      cnfShortSourceDictionaryReturn variableKeys used vm old incoming rows keys=
        cnfShortSourceReturn variableKeys used vm old incoming rows := by
  obtain ⟨keys,hn,_,he,_⟩ := current_cnf_filtered_full30_exact_dictionary variableKeys used vm (fun _ => none) rows
  exact ⟨keys,hn,he,current_cnf_short_source_dictionary_return variableKeys used vm old incoming rows hc keys hn he⟩

theorem current_mixed_source_cnf_full_return_empty (base : Nat) (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound) (used : List String) (vm : Nat → Option String)
    (operations : List MixedPreludeOperation) (longRows : List (List Int)) (variableKeys : List Nat) :
    let long := mixedSourceCnfNumericRun base limit hl used vm operations longRows
    mixedSourceCnfFullReturn base limit hl used vm operations longRows [] variableKeys=
      (long.1.2.entries,long.1.2.offset,long.2,long.1.1.dictionary.values) := rfl

theorem current_mixed_source_cnf_full_return_dictionary (base : Nat) (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound) (used : List String) (vm : Nat → Option String)
    (operations : List MixedPreludeOperation) (longRows shortRows : List (List Int))
    (variableKeys : List Nat) (hb : ∀ C∈longRows,∀ lit∈C,lit.natAbs≤base) :
    let long := mixedSourceCnfNumericRun base limit hl used vm operations longRows
    ∃ keys : List (String × String),keys.Nodup ∧
      (∀ key,key∈keys ↔
        (cnfFilteredFull30Caller variableKeys long.1.1.used long.2 (fun _ => none) shortRows cnfNussleinEmptyStore).2.2.2.2.entries key≠none) ∧
      cnfShortSourceDictionaryReturn variableKeys long.1.1.used long.2 long.1.1.dictionary.values long.1.2 shortRows keys=
        mixedSourceCnfFullReturn base limit hl used vm operations longRows shortRows variableKeys := by
  intro long
  exact current_cnf_short_source_dictionary_realizable variableKeys long.1.1.used long.2
    long.1.1.dictionary.values long.1.2 shortRows
    (current_mixed_source_cnf_numeric_sparse_canonical base limit hl used vm operations longRows hb)

end CryptoQUBO
