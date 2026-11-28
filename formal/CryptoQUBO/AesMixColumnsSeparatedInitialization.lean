module
public import CryptoQUBO.AesMixColumnsStateInitialization
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Retain the source construction's distinct container identities as well as
every occupied cell. Equal payloads do not collapse distinct byte/column lists.
The order witnesses separate all three allocation stages from the old heap. -/
theorem aes_affine_source_state_allocation_separated
    (before : Nat → Option (List AesAffinePythonValue)) (limit : Nat)
    (finite : ∀ identity data, before identity = some data → identity ≤ limit)
    (bits : Fin 128 → AesAffinePythonValue)
    (live : ∀ index, AesAffineAllocatedHeap before (bits index)) :
    ∃ byteIdentity : Nat → Nat, ∃ columnIdentity : Nat → Nat, ∃ stateIdentity : Nat,
    ∃ after : Nat → Option (List AesAffinePythonValue), ∃ bound : Nat,
      let bytes := fun index => ((List.ofFn bits).drop (8 * index)).take 8
      let columns := fun column => (List.range 4).map (fun row =>
        AesAffinePythonValue.list (byteIdentity (4 * column + row)) (bytes (4 * column + row)))
      let stateContents := (List.range 4).map (fun column =>
        AesAffinePythonValue.list (columnIdentity column) (columns column))
      Relation.ReflTransGen AesAffineListAllocationStep before after ∧
      (∀ old data, before old = some data → after old = some data) ∧
      limit ≤ bound ∧ (∀ identity data, after identity = some data → identity ≤ bound) ∧
      AesAffineAllocatedHeap after (.list stateIdentity stateContents) ∧
      (∀ column row : Fin 4,
        after (byteIdentity (4 * column.val + row.val)) =
          some (((List.ofFn bits).drop (32 * column.val + 8 * row.val)).take 8)) ∧
      (∀ column < 4, after (columnIdentity column) = some (columns column)) ∧
      after stateIdentity = some stateContents ∧
      Function.Injective byteIdentity ∧ Function.Injective columnIdentity ∧
      (∀ index, limit < byteIdentity index) ∧
      (∀ column, limit < columnIdentity column) ∧ limit < stateIdentity ∧
      (∀ index : Fin 16, ∀ column, byteIdentity index.val < columnIdentity column) ∧
      (∀ column : Fin 4, columnIdentity column.val < stateIdentity) ∧
      (∀ index : Fin 16, byteIdentity index.val < stateIdentity) := by
  let bytes := fun index => ((List.ofFn bits).drop (8 * index)).take 8
  have byteChildren : ∀ index < 16, ∀ child ∈ bytes index, AesAffineAllocatedHeap before child := by
    intro index inside child member
    obtain ⟨bit,rfl⟩ := List.mem_ofFn.mp (List.mem_of_mem_drop (List.mem_of_mem_take member))
    exact live bit
  obtain ⟨byteIdentity,byteHeap,byteBound,byteInjective,byteFresh,byteTrace,byteFrame,
      byteLarger,byteFinite,byteAllocated⟩ :=
    aes_affine_finite_lists_allocation before limit 16 finite bytes byteChildren
  let columns := fun column => (List.range 4).map (fun row =>
    AesAffinePythonValue.list (byteIdentity (4 * column + row)) (bytes (4 * column + row)))
  have columnChildren : ∀ column < 4, ∀ child ∈ columns column, AesAffineAllocatedHeap byteHeap child := by
    intro column inside child member
    obtain ⟨row,rowInside,rfl⟩ := List.mem_map.mp member
    have small := List.mem_range.mp rowInside
    exact (byteAllocated (4 * column + row) (by omega)).2
  obtain ⟨columnIdentity,columnHeap,columnBound,columnInjective,columnFresh,columnTrace,
      columnFrame,columnLarger,columnFinite,columnAllocated⟩ :=
    aes_affine_finite_lists_allocation byteHeap byteBound 4 byteFinite columns columnChildren
  let stateContents := (List.range 4).map (fun column =>
    AesAffinePythonValue.list (columnIdentity column) (columns column))
  have stateChildren : ∀ child ∈ stateContents, AesAffineAllocatedHeap columnHeap child := by
    intro child member
    obtain ⟨column,inside,rfl⟩ := List.mem_map.mp member
    exact (columnAllocated column (List.mem_range.mp inside)).2
  let stateIdentity := columnBound + 1
  have stateFresh : columnHeap stateIdentity = none := by
    cases hit : columnHeap stateIdentity with
    | none => rfl
    | some data => have small := columnFinite _ data hit; dsimp [stateIdentity] at small; omega
  have final := aes_affine_allocate_list columnHeap stateIdentity stateContents stateFresh stateChildren
  let after := Function.update columnHeap stateIdentity (some stateContents)
  have trace : Relation.ReflTransGen AesAffineListAllocationStep before after :=
    (byteTrace.trans columnTrace).tail final.1
  obtain ⟨bound,larger,finiteAfter⟩ := aes_affine_list_allocation_trace_finite before after limit finite trace
  have byteSmall (index : Fin 16) : byteIdentity index.val ≤ byteBound :=
    byteFinite _ _ (byteAllocated index.val index.isLt).1
  have columnSmall (column : Fin 4) : columnIdentity column.val ≤ columnBound :=
    columnFinite _ _ (columnAllocated column.val column.isLt).1
  refine ⟨byteIdentity,columnIdentity,stateIdentity,after,bound,trace,?_,larger,finiteAfter,
    final.2.2.2,?_,?_,by exact Function.update_self ..,byteInjective,columnInjective,byteFresh,?_,?_,?_,?_,?_⟩
  · intro old data hit
    exact final.2.1 old data (columnFrame old data (byteFrame old data hit))
  · intro column row
    have small : 4 * column.val + row.val < 16 := by omega
    have stored := final.2.1 _ _ (columnFrame _ _ (byteAllocated _ small).1)
    have offset : 8 * (4 * column.val + row.val) = 32 * column.val + 8 * row.val := by omega
    simpa only [bytes,offset] using stored
  · intro column inside
    exact final.2.1 _ _ (columnAllocated column inside).1
  · intro column
    exact Nat.lt_of_le_of_lt byteLarger (columnFresh column)
  · dsimp [stateIdentity]
    omega
  · intro index column
    exact Nat.lt_of_le_of_lt (byteSmall index) (columnFresh column)
  · intro column
    have small := columnSmall column
    dsimp [stateIdentity]
    omega
  · intro index
    have small := byteSmall index
    dsimp [stateIdentity]
    omega

/-- Source symbols, their flat input-vector list and the nested AES state are
allocated in order. All aliases share the same 128 formula objects. Distinct
names are unnecessary; distinct list identities and every stage boundary are
derived. This is the finite allocation interface, not a host-id realization. -/
theorem aes_affine_named_vector_state_initialization_separated
    (before : Nat → Option (List AesAffinePythonValue)) (limit : Nat)
    (finite : ∀ identity data, before identity = some data → identity ≤ limit)
    (names : Nat → String) :
    ∃ symbolIdentity : Nat → Nat, ∃ vectorIdentity : Nat, ∃ byteIdentity : Nat → Nat,
    ∃ columnIdentity : Nat → Nat, ∃ stateIdentity : Nat,
    ∃ after : Nat → Option (List AesAffinePythonValue), ∃ bound : Nat,
      let bits := fun index : Fin 128 => AesAffinePythonValue.list (symbolIdentity index.val) [.text (names index.val)]
      let bytes := fun index => ((List.ofFn bits).drop (8 * index)).take 8
      let columns := fun column => (List.range 4).map (fun row =>
        AesAffinePythonValue.list (byteIdentity (4 * column + row)) (bytes (4 * column + row)))
      let stateContents := (List.range 4).map (fun column =>
        AesAffinePythonValue.list (columnIdentity column) (columns column))
      Relation.ReflTransGen AesAffineListAllocationStep before after ∧
      (∀ old data, before old = some data → after old = some data) ∧
      limit ≤ bound ∧ (∀ identity data, after identity = some data → identity ≤ bound) ∧
      AesAffineAllocatedHeap after (.list vectorIdentity (List.ofFn bits)) ∧
      after vectorIdentity = some (List.ofFn bits) ∧
      AesAffineAllocatedHeap after (.list stateIdentity stateContents) ∧
      (∀ index : Fin 128,
        AesAffineAllocatedHeap after (bits index) ∧ AesAffineTypedFormula (bits index) ∧
        ∀ assignment : String → Bool, aesAffineActualFormulaValue assignment (bits index) = assignment (names index.val)) ∧
      (∀ column row : Fin 4,
        after (byteIdentity (4 * column.val + row.val)) =
          some (((List.ofFn bits).drop (32 * column.val + 8 * row.val)).take 8)) ∧
      (∀ column < 4, after (columnIdentity column) = some (columns column)) ∧
      after stateIdentity = some stateContents ∧
      Function.Injective symbolIdentity ∧ Function.Injective byteIdentity ∧ Function.Injective columnIdentity ∧
      (∀ index, limit < symbolIdentity index) ∧ limit < vectorIdentity ∧
      (∀ index : Fin 128, symbolIdentity index.val < vectorIdentity) ∧
      (∀ index, vectorIdentity < byteIdentity index) ∧
      (∀ column, vectorIdentity < columnIdentity column) ∧ vectorIdentity < stateIdentity ∧
      (∀ index : Fin 16, ∀ column, byteIdentity index.val < columnIdentity column) ∧
      (∀ column : Fin 4, columnIdentity column.val < stateIdentity) ∧
      (∀ index : Fin 16, byteIdentity index.val < stateIdentity) := by
  obtain ⟨symbolIdentity,symbolHeap,symbolBound,symbolInjective,symbolFresh,symbolTrace,
      symbolFrame,symbolLarger,symbolFinite,symbolAllocated,_⟩ :=
    aes_affine_source_symbols_initialization before limit 128 finite names
  let bits := fun index : Fin 128 => AesAffinePythonValue.list (symbolIdentity index.val) [.text (names index.val)]
  have live : ∀ index, AesAffineAllocatedHeap symbolHeap (bits index) := by
    intro index
    exact (symbolAllocated index.val index.isLt).1
  let vectorIdentity := symbolBound + 1
  have vectorFresh : symbolHeap vectorIdentity = none := by
    cases hit : symbolHeap vectorIdentity with
    | none => rfl
    | some data => have small := symbolFinite _ data hit; dsimp [vectorIdentity] at small; omega
  have vectorChildren : ∀ child ∈ List.ofFn bits, AesAffineAllocatedHeap symbolHeap child := by
    intro child member
    obtain ⟨index,rfl⟩ := List.mem_ofFn.mp member
    exact live index
  have vector := aes_affine_allocate_list symbolHeap vectorIdentity (List.ofFn bits) vectorFresh vectorChildren
  let vectorHeap := Function.update symbolHeap vectorIdentity (some (List.ofFn bits))
  have vectorTrace : Relation.ReflTransGen AesAffineListAllocationStep symbolHeap vectorHeap :=
    Relation.ReflTransGen.single vector.1
  obtain ⟨vectorBound,vectorLarger,vectorFinite⟩ :=
    aes_affine_list_allocation_trace_finite symbolHeap vectorHeap symbolBound symbolFinite vectorTrace
  have vectorLive : ∀ index, AesAffineAllocatedHeap vectorHeap (bits index) := by
    intro index
    exact aes_affine_allocated_heap_frame symbolHeap vectorHeap vector.2.1 _ (live index)
  obtain ⟨byteIdentity,columnIdentity,stateIdentity,after,bound,stateTrace,stateFrame,stateLarger,
      stateFinite,stateLive,byteStored,columnStored,stateStored,byteInjective,columnInjective,
      byteFresh,columnFresh,stateFresh,byteColumn,columnState,byteState⟩ :=
    aes_affine_source_state_allocation_separated vectorHeap vectorBound vectorFinite bits vectorLive
  have vectorStored : vectorHeap vectorIdentity = some (List.ofFn bits) := by exact Function.update_self ..
  have vectorSmall : vectorIdentity ≤ vectorBound := vectorFinite _ _ vectorStored
  have symbolSmall (index : Fin 128) : symbolIdentity index.val ≤ symbolBound := by
    cases h : symbolHeap (symbolIdentity index.val) with
    | none =>
      have allocated := (symbolAllocated index.val index.isLt).1
      cases allocated with
      | list identity children stored nested => simp [h] at stored
    | some contents => exact symbolFinite _ contents h
  refine ⟨symbolIdentity,vectorIdentity,byteIdentity,columnIdentity,stateIdentity,after,bound,
    symbolTrace.trans (vectorTrace.trans stateTrace),?_,
    symbolLarger.trans (vectorLarger.trans stateLarger),stateFinite,?_,?_,stateLive,?_,
    byteStored,columnStored,stateStored,symbolInjective,byteInjective,columnInjective,
    symbolFresh,?_,?_,?_,?_,?_,byteColumn,columnState,byteState⟩
  · intro old data hit
    exact stateFrame old data (vector.2.1 old data (symbolFrame old data hit))
  · exact aes_affine_allocated_heap_frame vectorHeap after stateFrame _ vector.2.2.2
  · exact stateFrame _ _ vectorStored
  · intro index
    exact ⟨aes_affine_allocated_heap_frame vectorHeap after stateFrame _ (vectorLive index),
      (aes_affine_source_symbol_type_value _ _).1,(aes_affine_source_symbol_type_value _ _).2⟩
  · dsimp [vectorIdentity]
    omega
  · intro index
    have small := symbolSmall index
    dsimp [vectorIdentity]
    omega
  · intro index
    exact Nat.lt_of_le_of_lt vectorSmall (byteFresh index)
  · intro column
    exact Nat.lt_of_le_of_lt vectorSmall (columnFresh column)
  · exact Nat.lt_of_le_of_lt vectorSmall stateFresh

end CryptoQUBO
