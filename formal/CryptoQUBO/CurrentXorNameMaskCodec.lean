module
public import CryptoQUBO.CurrentXorMaskSourceBridge
public import Mathlib.Combinatorics.Colex
public import Mathlib.Data.List.Sort
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped symmDiff

/-- The source collects every XOR output and input before assigning positions. -/
def currentXorSourceNames (rows : List (String × (Finset String × Bool))) : Finset String :=
  (rows.flatMap (fun row => row.1::row.2.1.sort (· ≤ ·))).toFinset

/-- Finite sorting model; the host type/repr key is an explicit interface. -/
def currentXorCanonicalNames (key : String → String × String)
    (rows : List (String × (Finset String × Bool))) : List String :=
  ((currentXorSourceNames rows).sort (· ≤ ·)).mergeSort (fun a b => decide
    ((key a).1<(key b).1 ∨ ((key a).1=(key b).1 ∧ (key a).2≤(key b).2)))

theorem current_xor_canonical_names_distinct (key : String → String × String)
    (rows : List (String × (Finset String × Bool))) :
    (currentXorCanonicalNames key rows).Nodup := by
  exact (Finset.sort_nodup _ _).mergeSort

theorem current_xor_canonical_names_complete (key : String → String × String)
    (rows : List (String × (Finset String × Bool))) :
    (currentXorCanonicalNames key rows).toFinset=currentXorSourceNames rows := by
  ext name
  simp [currentXorCanonicalNames]

theorem current_xor_canonical_names_row (key : String → String × String)
    (rows : List (String × (Finset String × Bool)))
    (row : String × (Finset String × Bool)) (member : row∈rows) :
    row.1∈currentXorCanonicalNames key rows ∧
      ∀ name∈row.2.1,name∈currentXorCanonicalNames key rows := by
  have collect (name : String) (inside : name=row.1 ∨ name∈row.2.1) :
      name∈currentXorCanonicalNames key rows := by
    rw [← List.mem_toFinset,current_xor_canonical_names_complete]
    simp only [currentXorSourceNames,List.mem_toFinset,List.mem_flatMap]
    exact ⟨row,member,by simpa using inside⟩
  exact ⟨collect _ (Or.inl rfl),fun name h => collect name (Or.inr h)⟩

def currentXorNameIndices (names : List String) (support : Finset String) : Finset Nat :=
  support.image names.idxOf

def currentXorNameSetMask (names : List String) (support : Finset String) : Nat :=
  ∑ position∈currentXorNameIndices names support,2^position

/-- Literal source SUM; repeated unnormalized inputs are not silently changed to XOR. -/
def currentXorNameListMask (names inputs : List String) : Nat :=
  (inputs.map (fun name => 1 <<< names.idxOf name)).sum

/-- Literal ordered range/filter/get decoder. -/
def currentXorNameMaskDecode (names : List String) (mask : Nat) : List String :=
  ((List.range names.length).filter (fun position => mask.testBit position)).map
    (fun position => names[position]!)

theorem current_xor_name_position_bound (names : List String) (name : String)
    (member : name∈names) : names.idxOf name<names.length := by
  exact List.idxOf_lt_length_of_mem member

theorem current_xor_name_position_get (names : List String) (name : String)
    (member : name∈names) : names[names.idxOf name]! = name := by
  rw [getElem!_pos names (names.idxOf name) (List.idxOf_lt_length_of_mem member)]
  exact List.getElem_idxOf _

theorem current_xor_name_indices_card (names : List String) (support : Finset String)
    (covered : ∀ name∈support,name∈names) :
    (currentXorNameIndices names support).card=support.card := by
  apply Finset.card_image_iff.mpr
  intro a ha b _ equal
  exact (List.idxOf_inj (covered a ha)).mp equal

theorem current_xor_name_list_mask_exact (names inputs : List String)
    (distinct : inputs.Nodup) (covered : ∀ name∈inputs,name∈names) :
    currentXorNameListMask names inputs=currentXorNameSetMask names inputs.toFinset := by
  unfold currentXorNameListMask currentXorNameSetMask currentXorNameIndices
  simp only [Nat.shiftLeft_eq,Nat.one_mul]
  rw [Finset.sum_image]
  · exact (List.sum_toFinset _ distinct).symm
  · intro a ha b _ equal
    exact (List.idxOf_inj (covered a (List.mem_toFinset.mp ha))).mp equal

theorem current_xor_name_set_mask_support (names : List String) (support : Finset String) :
    currentXorMaskSourceSupport (currentXorNameSetMask names support)=
      currentXorNameIndices names support := by
  exact Finset.toFinset_bitIndices_sum_two_pow _

theorem current_xor_name_set_mask_bound (names : List String) (support : Finset String)
    (covered : ∀ name∈support,name∈names) :
    currentXorNameSetMask names support<2^names.length := by
  apply Nat.lt_pow_two_of_testBit
  intro position outside
  apply Bool.eq_false_iff.mpr
  intro bit
  have member : position∈currentXorNameIndices names support := by
    rw [← current_xor_name_set_mask_support]
    simpa [currentXorMaskSourceSupport] using bit
  obtain ⟨name,inside,rfl⟩ := Finset.mem_image.mp member
  exact (not_lt_of_ge outside) (List.idxOf_lt_length_of_mem (covered name inside))

theorem current_xor_name_set_mask_weight (names : List String) (support : Finset String)
    (covered : ∀ name∈support,name∈names) :
    currentXorMaskSourceWeight (currentXorNameSetMask names support)=support.card := by
  rw [current_xor_mask_source_weight_card,current_xor_name_set_mask_support]
  exact current_xor_name_indices_card names support covered

theorem current_xor_name_mask_decode_mem (names : List String) (distinct : names.Nodup)
    (mask : Nat) (name : String) :
    name∈currentXorNameMaskDecode names mask ↔
      name∈names ∧ mask.testBit (names.idxOf name)=true := by
  constructor
  · intro member
    obtain ⟨position,inside,equal⟩ := List.mem_map.mp member
    obtain ⟨bound,bit⟩ := List.mem_filter.mp inside
    have indexBound := List.mem_range.mp bound
    rw [getElem!_pos names position indexBound] at equal
    subst name
    exact ⟨List.getElem_mem indexBound,by simpa only [distinct.idxOf_getElem position indexBound] using bit⟩
  · rintro ⟨member,bit⟩
    apply List.mem_map.mpr
    exact ⟨names.idxOf name,List.mem_filter.mpr
      ⟨List.mem_range.mpr (List.idxOf_lt_length_of_mem member),bit⟩,
      current_xor_name_position_get names name member⟩

theorem current_xor_name_set_mask_decode (names : List String) (distinct : names.Nodup)
    (support : Finset String) (covered : ∀ name∈support,name∈names) :
    (currentXorNameMaskDecode names (currentXorNameSetMask names support)).toFinset=support := by
  ext name
  rw [List.mem_toFinset,current_xor_name_mask_decode_mem names distinct]
  have bits : (currentXorNameSetMask names support).testBit (names.idxOf name)=true ↔
      names.idxOf name∈currentXorNameIndices names support := by
    rw [← current_xor_name_set_mask_support]
    simp [currentXorMaskSourceSupport]
  rw [bits]
  constructor
  · rintro ⟨member,indexed⟩
    obtain ⟨other,inside,equal⟩ := Finset.mem_image.mp indexed
    have same : other=name := (List.idxOf_inj (covered other inside)).mp equal
    simpa only [same] using inside
  · intro member
    exact ⟨covered name member,Finset.mem_image.mpr ⟨name,member,rfl⟩⟩

theorem current_xor_name_list_mask_decode (names inputs : List String)
    (namesDistinct : names.Nodup) (inputsDistinct : inputs.Nodup)
    (covered : ∀ name∈inputs,name∈names) :
    (currentXorNameMaskDecode names (currentXorNameListMask names inputs)).toFinset=inputs.toFinset := by
  rw [current_xor_name_list_mask_exact names inputs inputsDistinct covered]
  exact current_xor_name_set_mask_decode names namesDistinct inputs.toFinset
    (fun name member => covered name (List.mem_toFinset.mp member))

end CryptoQUBO
