module
public import CryptoQUBO.CurrentCnfFilteredFull30Frames
public import CryptoQUBO.CurrentCnfShortSourceReturn
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_short_source_numeric_frame (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (old : String → Option PesTaggedMetadata)
    (incoming : PesNamedSparseState String) (rows : List (List Int))
    (hkeys : ∀ key,vm key≠none → key∈variableKeys) :
    ∀ key,vm key≠none → (cnfShortSourceReturn variableKeys used vm old incoming rows).2.2.1 key=vm key := by
  intro key hk
  unfold cnfShortSourceReturn
  split_ifs
  · rfl
  · exact current_cnf_filtered_full30_numeric_frame variableKeys used vm (fun _ => none) rows
      cnfNussleinEmptyStore hkeys key hk

theorem current_cnf_short_source_tagged_frame (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (old : String → Option PesTaggedMetadata)
    (incoming : PesNamedSparseState String) (rows : List (List Int)) (name : String) (hn : name∈used) :
    (cnfShortSourceReturn variableKeys used vm old incoming rows).2.2.2 name=old name := by
  unfold cnfShortSourceReturn
  split_ifs
  · rfl
  · exact current_cnf_filtered_full30_tagged_frame variableKeys used vm old rows cnfNussleinEmptyStore name hn

theorem current_mixed_source_cnf_return_numeric_frame (base : Nat) (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound) (used : List String) (vm : Nat → Option String)
    (operations : List MixedPreludeOperation) (longRows shortRows : List (List Int))
    (variableKeys : List Nat)
    (hkeys : ∀ key,(mixedSourceCnfNumericRun base limit hl used vm operations longRows).2 key≠none → key∈variableKeys) :
    ∀ key,(mixedSourceCnfNumericRun base limit hl used vm operations longRows).2 key≠none →
      (mixedSourceCnfFullReturn base limit hl used vm operations longRows shortRows variableKeys).2.2.1 key=
        (mixedSourceCnfNumericRun base limit hl used vm operations longRows).2 key :=
  current_cnf_short_source_numeric_frame variableKeys _ _ _ _ shortRows hkeys

theorem current_mixed_source_cnf_return_tagged_frame (base : Nat) (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound) (used : List String) (vm : Nat → Option String)
    (operations : List MixedPreludeOperation) (longRows shortRows : List (List Int))
    (variableKeys : List Nat) (name : String)
    (hn : name∈(mixedSourceCnfNumericRun base limit hl used vm operations longRows).1.1.used) :
    (mixedSourceCnfFullReturn base limit hl used vm operations longRows shortRows variableKeys).2.2.2 name=
      (mixedSourceCnfNumericRun base limit hl used vm operations longRows).1.1.dictionary.values name :=
  current_cnf_short_source_tagged_frame variableKeys _ _ _ _ shortRows name hn

theorem current_mixed_source_cnf_return_original_numeric_frame (base : Nat) (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound) (used : List String) (vm : Nat → Option String)
    (operations : List MixedPreludeOperation) (longRows shortRows : List (List Int))
    (variableKeys : List Nat) (hb : ∀ C∈longRows,∀ lit∈C,lit.natAbs≤base)
    (hvm : ∀ key name,vm key=some name → key≤base ∧ name∈used)
    (hkeys : ∀ key,(mixedSourceCnfNumericRun base limit hl used vm operations longRows).2 key≠none → key∈variableKeys) :
    ∀ key,vm key≠none →
      (mixedSourceCnfFullReturn base limit hl used vm operations longRows shortRows variableKeys).2.2.1 key=vm key := by
  intro key hk
  have hm := (current_mixed_source_cnf_numeric_map_invariants base limit hl used vm operations longRows hb hvm).2
  cases he : vm key with
  | none => exact False.elim (hk he)
  | some name =>
    have hlong := hm key (hvm key name he).1
    have hn : (mixedSourceCnfNumericRun base limit hl used vm operations longRows).2 key≠none := by
      rw [hlong]
      exact hk
    exact (current_mixed_source_cnf_return_numeric_frame base limit hl used vm operations longRows shortRows
      variableKeys hkeys key hn).trans (hlong.trans he)

theorem current_mixed_source_cnf_return_complete_frames (base : Nat) (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound) (used : List String) (vm : Nat → Option String)
    (operations : List MixedPreludeOperation) (longRows shortRows : List (List Int))
    (hb : ∀ C∈longRows,∀ lit∈C,lit.natAbs≤base)
    (hvm : ∀ key name,vm key=some name → key≤base) :
    let long := mixedSourceCnfNumericRun base limit hl used vm operations longRows
    ∃ variableKeys : List Nat,variableKeys.Nodup ∧ (∀ key,long.2 key≠none ↔ key∈variableKeys) ∧
      (∀ key,long.2 key≠none →
        (mixedSourceCnfFullReturn base limit hl used vm operations longRows shortRows variableKeys).2.2.1 key=long.2 key) ∧
      (∀ name∈long.1.1.used,
        (mixedSourceCnfFullReturn base limit hl used vm operations longRows shortRows variableKeys).2.2.2 name=
          long.1.1.dictionary.values name) := by
  intro long
  obtain ⟨preludeKeys,_,_,hd,he⟩ := current_mixed_source_cnf_numeric_complete_domain base limit hl used vm operations longRows hb hvm
  exact ⟨_,hd,he,current_mixed_source_cnf_return_numeric_frame base limit hl used vm operations longRows shortRows _
    (fun key hk => (he key).mp hk),current_mixed_source_cnf_return_tagged_frame base limit hl used vm operations longRows shortRows _⟩

end CryptoQUBO
