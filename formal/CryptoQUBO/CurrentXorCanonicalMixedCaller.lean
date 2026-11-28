module
public import CryptoQUBO.CurrentXorMixedFraming
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def currentXorTupleMixedRows {α : Type} (rows : List (Sum (String × (List String × Bool)) α)) :
    List (String × (List String × Bool)) :=
  rows.filterMap (fun row => match row with | .inl item => some item | .inr _ => none)

def currentXorMixedTupleEncode {α : Type} (names : List String) :
    Sum (String × (List String × Bool)) α → Sum (String × (Nat × Bool)) α
  | .inl row => .inl (row.1,(currentXorNameListMask names row.2.1,row.2.2))
  | .inr other => .inr other

def currentXorMixedTupleDecode {α : Type} (names : List String) :
    Sum (String × (Nat × Bool)) α → Sum (String × (List String × Bool)) α
  | .inl row => .inl (row.1,(currentXorNameMaskDecode names row.2.1,row.2.2))
  | .inr other => .inr other

/-- Actual canonical collection, literal SUM encoding, EMPTY persistent stores,
    mixed source traversal and ordered decoding, carrying all other payloads. -/
def currentXorCanonicalMixedPass {α : Type} (key : String → String × String)
    (rows : List (Sum (String × (List String × Bool)) α)) :
    List (Sum (String × (List String × Bool)) α) :=
  let names := currentXorCanonicalNames key ((currentXorTupleMixedRows rows).map currentXorTupleRowToSet)
  let result := currentXorPersistentMixedPass names currentXorPersistentHeapEmpty
    ⟨[],current_xor_persistent_heap_empty⟩ (rows.map (currentXorMixedTupleEncode names))
  result.1.map (currentXorMixedTupleDecode names)

/-- Complete mixed caller projection and exact non-XOR payload/position frame. -/
theorem current_xor_canonical_mixed_projection {α : Type} (key : String → String × String)
    (rows : List (Sum (String × (List String × Bool)) α)) :
    currentXorTupleMixedRows (currentXorCanonicalMixedPass key rows)=
      currentXorCanonicalSourcePass key (currentXorTupleMixedRows rows) ∧
    (currentXorCanonicalMixedPass key rows).map
        (fun row => match row with | .inl _ => none | .inr other => some other)=
      rows.map (fun row => match row with | .inl _ => none | .inr other => some other) := by
  let names := currentXorCanonicalNames key ((currentXorTupleMixedRows rows).map currentXorTupleRowToSet)
  have inputXor (entries : List (Sum (String × (List String × Bool)) α)) (codecNames : List String) :
      currentXorMixedXorRows (entries.map (currentXorMixedTupleEncode codecNames))=
        currentXorTupleInputMasks codecNames (currentXorTupleMixedRows entries) := by
    induction entries with
    | nil => rfl
    | cons head rest ih =>
      cases head with
      | inl item =>
        simpa only [List.map_cons,currentXorMixedTupleEncode,currentXorMixedXorRows,
          currentXorTupleInputMasks,currentXorTupleMixedRows,List.filterMap_cons] using
          congrArg (fun tail => (item.1,(currentXorNameListMask codecNames item.2.1,item.2.2))::tail) ih
      | inr other =>
        simpa only [List.map_cons,currentXorMixedTupleEncode,currentXorMixedXorRows,
          currentXorTupleInputMasks,currentXorTupleMixedRows,List.filterMap_cons] using ih
  have outputXor (numericRows : List (Sum (String × (Nat × Bool)) α)) :
      currentXorTupleMixedRows (numericRows.map (currentXorMixedTupleDecode names))=
        (currentXorMixedXorRows numericRows).map
          (fun row => (row.1,(currentXorNameMaskDecode names row.2.1,row.2.2))) := by
    induction numericRows with
    | nil => rfl
    | cons head rest ih =>
      cases head with
      | inl item =>
        simpa only [List.map_cons,currentXorMixedTupleDecode,currentXorMixedXorRows,
          currentXorTupleMixedRows,List.filterMap_cons] using
          congrArg (fun tail => (item.1,(currentXorNameMaskDecode names item.2.1,item.2.2))::tail) ih
      | inr other =>
        simpa only [List.map_cons,currentXorMixedTupleDecode,currentXorMixedXorRows,
          currentXorTupleMixedRows,List.filterMap_cons] using ih
  have inputFrame (entries : List (Sum (String × (List String × Bool)) α)) (codecNames : List String) :
      currentXorMixedFrame (entries.map (currentXorMixedTupleEncode codecNames))=
        entries.map (fun row => match row with | .inl _ => none | .inr other => some other) := by
    induction entries with
    | nil => rfl
    | cons head rest ih =>
      cases head with
      | inl item =>
        simpa only [List.map_cons,currentXorMixedTupleEncode,currentXorMixedFrame] using
          congrArg (fun frame => none::frame) ih
      | inr other =>
        simpa only [List.map_cons,currentXorMixedTupleEncode,currentXorMixedFrame] using
          congrArg (fun frame => some other::frame) ih
  have outputFrame (numericRows : List (Sum (String × (Nat × Bool)) α)) :
      (numericRows.map (currentXorMixedTupleDecode names)).map
          (fun row => match row with | .inl _ => none | .inr other => some other)=
        currentXorMixedFrame numericRows := by
    induction numericRows with
    | nil => rfl
    | cons head rest ih =>
      cases head with
      | inl item =>
        simpa only [List.map_cons,currentXorMixedTupleDecode,currentXorMixedFrame] using
          congrArg (fun frame => none::frame) ih
      | inr other =>
        simpa only [List.map_cons,currentXorMixedTupleDecode,currentXorMixedFrame] using
          congrArg (fun frame => some other::frame) ih
  obtain ⟨pure,_,frame⟩ := current_xor_persistent_mixed_framing names currentXorPersistentHeapEmpty
    ⟨[],current_xor_persistent_heap_empty⟩ (rows.map (currentXorMixedTupleEncode names))
  constructor
  · dsimp only [currentXorCanonicalMixedPass]
    rw [outputXor,pure,inputXor]
    rfl
  · dsimp only [currentXorCanonicalMixedPass]
    rw [outputFrame,frame,inputFrame]

/-- Every XOR and non-XOR relation holds under the SAME original valuation. -/
theorem current_xor_canonical_mixed_truth {α : Type} (key : String → String × String)
    (rows : List (Sum (String × (List String × Bool)) α))
    (normalized : ∀ row∈currentXorTupleMixedRows rows,row.2.1.Nodup)
    (otherTruth : α → (String → Bool) → Prop) (value : String → Bool) :
    let result := currentXorCanonicalMixedPass key rows
    (CurrentXorGreedyTruth ((currentXorTupleMixedRows result).map currentXorTupleRowToSet) value ∧
      ∀ other∈result.filterMap (fun row => match row with | .inl _ => none | .inr item => some item),otherTruth other value) ↔
    (CurrentXorGreedyTruth ((currentXorTupleMixedRows rows).map currentXorTupleRowToSet) value ∧
      ∀ other∈rows.filterMap (fun row => match row with | .inl _ => none | .inr item => some item),otherTruth other value) := by
  obtain ⟨projection,frame⟩ := current_xor_canonical_mixed_projection key rows
  have others : (currentXorCanonicalMixedPass key rows).filterMap
        (fun row => match row with | .inl _ => none | .inr item => some item)=
      rows.filterMap (fun row => match row with | .inl _ => none | .inr item => some item) := by
    simpa only [List.filterMap_map,Function.comp_def,id_eq] using congrArg (List.filterMap id) frame
  dsimp only
  rw [projection,others]
  exact and_congr (current_xor_canonical_source_pass_truth key _ normalized value) Iff.rfl

end CryptoQUBO
