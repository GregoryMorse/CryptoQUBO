module
public import CryptoQUBO.CurrentXorPersistentOuterPass
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def currentXorTupleRowToSet (row : String × (List String × Bool)) :
    String × (Finset String × Bool) :=
  (row.1,(row.2.1.toFinset,row.2.2))

def currentXorTupleSourceNames (rows : List (String × (List String × Bool))) : Finset String :=
  (rows.flatMap (fun row => row.1::row.2.1)).toFinset

theorem current_xor_tuple_source_name_collection (rows : List (String × (List String × Bool))) :
    currentXorSourceNames (rows.map currentXorTupleRowToSet)=currentXorTupleSourceNames rows := by
  ext name
  simp only [currentXorSourceNames,currentXorTupleSourceNames,List.mem_toFinset,List.mem_flatMap,List.mem_map]
  constructor
  · rintro ⟨_,⟨row,member,rfl⟩,inside⟩
    exact ⟨row,member,by simpa [currentXorTupleRowToSet] using inside⟩
  · rintro ⟨row,member,inside⟩
    exact ⟨currentXorTupleRowToSet row,⟨row,member,rfl⟩,by simpa [currentXorTupleRowToSet] using inside⟩

/-- Literal initial SUM masks, retaining the original tuple order. -/
def currentXorTupleInputMasks (names : List String)
    (rows : List (String × (List String × Bool))) : List (String × (Nat × Bool)) :=
  rows.map (fun row => (row.1,(currentXorNameListMask names row.2.1,row.2.2)))

theorem current_xor_tuple_input_masks_encode (names : List String)
    (rows : List (String × (List String × Bool)))
    (normalized : ∀ row∈rows,row.2.1.Nodup)
    (covered : ∀ row∈rows,∀ name∈row.2.1,name∈names) :
    currentXorTupleInputMasks names rows=
      (rows.map currentXorTupleRowToSet).map (currentXorPersistentRowEncode names) := by
  rw [currentXorTupleInputMasks,List.map_map]
  apply List.map_congr_left
  intro row member
  simp only [Function.comp_apply,currentXorTupleRowToSet,currentXorPersistentRowEncode,currentXorMaskBankEncode]
  rw [current_xor_name_list_mask_exact names row.2.1 (normalized row member) (covered row member)]

/-- Same collected canonical dictionary, literal SUM input, persistent EMPTY heap
    and the exact source ordered tuple decoder. The host key remains explicit. -/
def currentXorCanonicalSourcePass (key : String → String × String)
    (rows : List (String × (List String × Bool))) : List (String × (List String × Bool)) :=
  let names := currentXorCanonicalNames key (rows.map currentXorTupleRowToSet)
  let result := currentXorPersistentOuterPass names currentXorPersistentHeapEmpty
    ⟨[],current_xor_persistent_heap_empty⟩ (currentXorTupleInputMasks names rows)
  result.1.map (fun row => (row.1,(currentXorNameMaskDecode names row.2.1,row.2.2)))

theorem current_xor_canonical_source_pass_decoded (key : String → String × String)
    (rows : List (String × (List String × Bool)))
    (normalized : ∀ row∈rows,row.2.1.Nodup) :
    (currentXorCanonicalSourcePass key rows).map currentXorTupleRowToSet=
      currentXorGreedyPass [] (rows.map currentXorTupleRowToSet) := by
  let names := currentXorCanonicalNames key (rows.map currentXorTupleRowToSet)
  have complete : ∀ row∈rows.map currentXorTupleRowToSet,row.1∈names ∧ ∀ name∈row.2.1,name∈names :=
    fun row member => current_xor_canonical_names_row key _ row member
  have tupleCovered : ∀ row∈rows,∀ name∈row.2.1,name∈names := by
    intro row member name inside
    exact (complete (currentXorTupleRowToSet row) (List.mem_map.mpr ⟨row,member,rfl⟩)).2 name
      (List.mem_toFinset.mpr inside)
  have masks := current_xor_tuple_input_masks_encode names rows normalized tupleCovered
  have decoded := current_xor_persistent_outer_decoded names
    (current_xor_canonical_names_distinct key _) (rows.map currentXorTupleRowToSet) complete
  dsimp only [currentXorCanonicalSourcePass]
  rw [masks,List.map_map]
  exact decoded

theorem current_xor_canonical_source_pass_distinct (key : String → String × String)
    (rows : List (String × (List String × Bool)))
    (row : String × (List String × Bool)) (member : row∈currentXorCanonicalSourcePass key rows) :
    row.2.1.Nodup := by
  unfold currentXorCanonicalSourcePass at member
  obtain ⟨numeric,_,rfl⟩ := List.mem_map.mp member
  exact current_xor_name_mask_decode_distinct _ (current_xor_canonical_names_distinct key _) numeric.2.1

theorem current_xor_canonical_source_pass_truth (key : String → String × String)
    (rows : List (String × (List String × Bool)))
    (normalized : ∀ row∈rows,row.2.1.Nodup) (value : String → Bool) :
    CurrentXorGreedyTruth ((currentXorCanonicalSourcePass key rows).map currentXorTupleRowToSet) value ↔
      CurrentXorGreedyTruth (rows.map currentXorTupleRowToSet) value := by
  rw [current_xor_canonical_source_pass_decoded key rows normalized]
  exact current_xor_greedy_empty_bank_complete _ value

end CryptoQUBO
