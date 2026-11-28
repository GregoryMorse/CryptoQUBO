module
public import CryptoQUBO.CurrentXorOptimizerInputEntry
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped symmDiff

/-- Fixed-length view of the source's parallel masks/parities arrays. -/
def CurrentXorSearchRows (size : Nat) := Fin size → Nat × Bool

def currentXorSearchFromList (rows : List (Nat × Bool)) : CurrentXorSearchRows rows.length :=
  fun index => rows.get index

def currentXorSearchEquation (names : List String) (row : Nat × Bool) : Finset String × Bool :=
  ((currentXorNameMaskDecode names row.1).toFinset,row.2)

def CurrentXorSearchTruth {size : Nat} (names : List String) (rows : CurrentXorSearchRows size)
    (value : String → Bool) : Prop :=
  ∀ index,currentAffineRowTruth (currentXorSearchEquation names (rows index)) value

/-- Both target stores change together; the distinct source row is retained. -/
def currentXorSearchRowWrite {size : Nat} (rows : CurrentXorSearchRows size)
    (target source : Fin size) : CurrentXorSearchRows size :=
  fun index => if index=target then ((rows target).1 ^^^ (rows source).1,
    Bool.xor (rows target).2 (rows source).2) else rows index

theorem current_xor_search_decode_xor (names : List String) (distinct : names.Nodup)
    (left right : Nat) :
    (currentXorNameMaskDecode names (left ^^^ right)).toFinset=
      (currentXorNameMaskDecode names left).toFinset ∆
        (currentXorNameMaskDecode names right).toFinset := by
  ext name
  simp only [List.mem_toFinset,Finset.mem_symmDiff,
    current_xor_name_mask_decode_mem names distinct,Nat.testBit_xor]
  cases left.testBit (names.idxOf name) <;> cases right.testBit (names.idxOf name) <;>
    simp

theorem current_xor_search_xor_equation (names : List String) (distinct : names.Nodup)
    (left right : Nat × Bool) :
    currentXorSearchEquation names (left.1 ^^^ right.1,Bool.xor left.2 right.2)=
      currentAffineAddRows (currentXorSearchEquation names left)
        (currentXorSearchEquation names right) := by
  simp only [currentXorSearchEquation,currentAffineAddRows,
    current_xor_search_decode_xor names distinct]

theorem current_xor_search_row_write_truth {size : Nat} (names : List String)
    (distinct : names.Nodup) (rows : CurrentXorSearchRows size)
    (target source : Fin size) (different : source≠target) (value : String → Bool) :
    CurrentXorSearchTruth names (currentXorSearchRowWrite rows target source) value ↔
      CurrentXorSearchTruth names rows value := by
  constructor
  · intro after
    have pivot := after source
    simp only [currentXorSearchRowWrite,ite_eq_right different] at pivot
    intro index
    by_cases same : index=target
    · subst index
      have changed := after target
      simp only [currentXorSearchRowWrite,ite_true,
        current_xor_search_xor_equation names distinct] at changed
      exact (current_affine_row_addition _ _ value pivot).mp changed
    · simpa only [currentXorSearchRowWrite,ite_eq_right same] using after index
  · intro before index
    by_cases same : index=target
    · subst index
      simp only [currentXorSearchRowWrite,ite_true,
        current_xor_search_xor_equation names distinct]
      exact (current_affine_row_addition _ _ value (before source)).mpr (before target)
    · simpa only [currentXorSearchRowWrite,ite_eq_right same] using before index

def CurrentXorSearchBounds {size : Nat} (rows : CurrentXorSearchRows size) (width : Nat) : Prop :=
  ∀ index,∀ bit∈currentXorMaskSourceSupport (rows index).1,bit<width

theorem current_xor_search_row_write_bounds {size : Nat} (rows : CurrentXorSearchRows size)
    (target source : Fin size) (width : Nat) (bounded : CurrentXorSearchBounds rows width) :
    CurrentXorSearchBounds (currentXorSearchRowWrite rows target source) width := by
  intro index bit member
  by_cases same : index=target
  · subst index
    simp only [currentXorSearchRowWrite,ite_true,
      current_xor_mask_source_support_xor,Finset.mem_symmDiff] at member
    rcases member with first | second
    · exact bounded target bit first.1
    · exact bounded source bit second.1
  · exact bounded index bit (by
      simpa only [currentXorSearchRowWrite,ite_eq_right same] using member)

theorem current_xor_search_row_write_nonzero {size : Nat} (rows : CurrentXorSearchRows size)
    (target source : Fin size) (nonzero : ∀ index,(rows index).1≠0)
    (kept : (rows target).1 ^^^ (rows source).1≠0) :
    ∀ index,(currentXorSearchRowWrite rows target source index).1≠0 := by
  intro index
  by_cases same : index=target
  · subst index
    simpa only [currentXorSearchRowWrite,ite_true] using kept
  · simpa only [currentXorSearchRowWrite,ite_eq_right same] using nonzero index

theorem current_xor_search_from_list_truth (names : List String) (rows : List (Nat × Bool))
    (value : String → Bool) :
    CurrentXorSearchTruth names (currentXorSearchFromList rows) value ↔
      ∀ row∈rows,currentAffineRowTruth (currentXorSearchEquation names row) value := by
  constructor
  · intro indexed row member
    obtain ⟨index,equal⟩ := List.mem_iff_get.mp member
    rw [← equal]
    exact indexed index
  · intro listed index
    exact listed _ (List.get_mem rows index)

/-- SAME complete prepared array, with original tuple truth under ONE valuation. -/
theorem current_xor_search_prepared_input_truth (key : String → String × String)
    (rows : List (String × (List String × Bool))) (value : String → Bool) :
    CurrentXorSearchTruth (currentXorOptimizerInputLabels key rows)
      (currentXorSearchFromList (currentXorOptimizerInputPrepared key rows).2.1) value ↔
      ∀ row∈rows,CurrentXorOptimizerTupleTruth row value := by
  rw [current_xor_search_from_list_truth]
  change (∀ encoded∈rows.map (fun row => (currentXorOptimizerInputMask key rows row,row.2.2)),
    currentAffineRowTruth (currentXorSearchEquation (currentXorOptimizerInputLabels key rows) encoded) value) ↔ _
  have exactRow (row : String × (List String × Bool)) (member : row∈rows) :
      currentAffineRowTruth (currentXorSearchEquation (currentXorOptimizerInputLabels key rows)
        (currentXorOptimizerInputMask key rows row,row.2.2)) value ↔
          CurrentXorOptimizerTupleTruth row value := by
    unfold currentAffineRowTruth currentXorSearchEquation
    dsimp only
    have namesDistinct : (currentXorOptimizerInputLabels key rows).Nodup :=
      current_xor_canonical_names_distinct key _
    rw [current_xor_nodup_enumeration_parity _
      (current_xor_name_mask_decode_distinct _ namesDistinct _) value]
    exact current_xor_optimizer_input_mask_truth key rows row member value
  constructor
  · intro truth row member
    exact (exactRow row member).mp (truth _ (List.mem_map.mpr ⟨row,member,rfl⟩))
  · intro truth encoded member
    obtain ⟨row,inside,rfl⟩ := List.mem_map.mp member
    exact (exactRow row inside).mpr (truth row inside)

end CryptoQUBO
