module
public import CryptoQUBO.AesMixColumnsAllocatedConstructor
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Reuse the accepted guarded list-comprehension allocator. The finite old
heap derives fresh identities for arbitrary already-live list payloads. -/
theorem aes_affine_finite_lists_allocation
    (before : Nat → Option (List AesAffinePythonValue)) (limit count : Nat)
    (finite : ∀ identity contents, before identity = some contents → identity ≤ limit)
    (contents : Nat → List AesAffinePythonValue)
    (live : ∀ index < count, ∀ child ∈ contents index, AesAffineAllocatedHeap before child) :
    ∃ identities : Nat → Nat, ∃ after : Nat → Option (List AesAffinePythonValue), ∃ bound : Nat,
      Function.Injective identities ∧ (∀ index, limit < identities index) ∧
      Relation.ReflTransGen AesAffineListAllocationStep before after ∧
      (∀ old data, before old = some data → after old = some data) ∧
      limit ≤ bound ∧ (∀ identity data, after identity = some data → identity ≤ bound) ∧
      (∀ index < count, after (identities index) = some (contents index) ∧
        AesAffineAllocatedHeap after (.list (identities index) (contents index))) := by
  let identities : Nat → Nat := fun index => limit + 1 + index
  let cells := (List.range count).map (fun index => (identities index,contents index))
  have injective : Function.Injective identities := by intro left right equal; dsimp [identities] at equal; omega
  have separate : (cells.map Prod.fst).Nodup := by
    simp only [cells,List.map_map,Function.comp_def]
    exact List.Nodup.map injective List.nodup_range
  have fresh : ∀ cell ∈ cells, before cell.1 = none := by
    intro cell member
    obtain ⟨index,_,rfl⟩ := List.mem_map.mp member
    cases hit : before (identities index) with
    | none => rfl
    | some data => have small := finite _ data hit; dsimp [identities] at small; omega
  have children : ∀ cell ∈ cells, ∀ child ∈ cell.2, AesAffineAllocatedHeap before child := by
    intro cell member
    obtain ⟨index,inside,rfl⟩ := List.mem_map.mp member
    exact live index (List.mem_range.mp inside)
  obtain ⟨after,trace,frame,stored,allocated⟩ := aes_affine_allocate_lists cells before separate fresh children
  obtain ⟨bound,larger,finiteAfter⟩ := aes_affine_list_allocation_trace_finite before after limit finite trace
  refine ⟨identities,after,bound,injective,?_,trace,frame,larger,finiteAfter,?_⟩
  · intro index
    dsimp [identities]
    omega
  · intro index inside
    have member : (identities index,contents index) ∈ cells :=
      List.mem_map.mpr ⟨index,List.mem_range.mpr inside,rfl⟩
    exact ⟨stored _ member,allocated _ member⟩

/-- The actual WFF make_sym payload is one text field. No distinct-name or
name-value provider is needed; repeated names read the same NAME assignment. -/
theorem aes_affine_source_symbol_type_value (identity : Nat) (name : String) :
    AesAffineTypedFormula (.list identity [.text name]) ∧
      ∀ assignment : String → Bool,
        aesAffineActualFormulaValue assignment (.list identity [.text name]) = assignment name := by
  refine ⟨.variable _ name rfl,?_⟩
  intro assignment
  have positive := aes_affine_work_positive (.list identity [.text name])
  cases work : aesAffinePythonWork (.list identity [.text name]) with
  | zero => omega
  | succ fuel =>
    simp only [aesAffineActualFormulaValue,work,aes_affine_wff_value_named,Option.getD_some]

theorem aes_affine_source_symbols_initialization
    (before : Nat → Option (List AesAffinePythonValue)) (limit count : Nat)
    (finite : ∀ identity contents, before identity = some contents → identity ≤ limit)
    (names : Nat → String) :
    ∃ identities : Nat → Nat, ∃ after : Nat → Option (List AesAffinePythonValue), ∃ bound : Nat,
      Function.Injective identities ∧ (∀ index, limit < identities index) ∧
      Relation.ReflTransGen AesAffineListAllocationStep before after ∧
      (∀ old data, before old = some data → after old = some data) ∧
      limit ≤ bound ∧ (∀ identity data, after identity = some data → identity ≤ bound) ∧
      (∀ index < count,
        AesAffineAllocatedHeap after (.list (identities index) [.text (names index)]) ∧
        AesAffineTypedFormula (.list (identities index) [.text (names index)])) ∧
      (∀ assignment : String → Bool,
        ((List.range count).map (fun index => AesAffinePythonValue.list (identities index) [.text (names index)])).map
          (aesAffineActualFormulaValue assignment) = (List.range count).map (fun index => assignment (names index))) := by
  have live : ∀ index < count, ∀ child ∈ [AesAffinePythonValue.text (names index)],
      AesAffineAllocatedHeap before child := by
    intro index inside child member
    have equal : child = .text (names index) := List.mem_singleton.mp member
    subst child
    exact .text _
  obtain ⟨identities,after,bound,separate,fresh,trace,frame,larger,finiteAfter,allocated⟩ :=
    aes_affine_finite_lists_allocation before limit count finite (fun index => [.text (names index)]) live
  refine ⟨identities,after,bound,separate,fresh,trace,frame,larger,finiteAfter,?_,?_⟩
  · intro index inside
    exact ⟨(allocated index inside).2,(aes_affine_source_symbol_type_value _ _).1⟩
  · intro assignment
    simp only [List.map_map,Function.comp_def]
    apply List.map_congr_left
    intro index member
    exact (aes_affine_source_symbol_type_value _ _).2 assignment

/-- Exact source byte offsets in both AES initial-state comprehensions. -/
theorem aes_affine_source_state_byte_slice {α : Type} (bits : Fin 128 → α)
    (column row : Fin 4) :
    ((List.ofFn bits).drop (32 * column.val + 8 * row.val)).take 8 =
      List.ofFn (fun bit : Fin 8 => bits ⟨32 * column.val + 8 * row.val + bit.val,by omega⟩) := by
  apply List.ext_getElem (by
    have c := column.isLt
    have r := row.isLt
    simp only [List.length_take,List.length_drop,List.length_ofFn]
    omega)
  intro index firstBound secondBound
  simp only [List.getElem_take,List.getElem_drop,List.getElem_ofFn]

theorem aes_affine_source_state_flatten {α : Type} (bits : Fin 128 → α) :
    (List.ofFn (fun column : Fin 4 => List.ofFn (fun row : Fin 4 =>
      List.ofFn (fun bit : Fin 8 => bits ⟨32 * column.val + 8 * row.val + bit.val,by omega⟩)))).flatten.flatten =
      List.ofFn bits := by
  have inner (column : Fin 4) :
      (List.ofFn (fun row : Fin 4 => List.ofFn (fun bit : Fin 8 =>
        bits ⟨32 * column.val + 8 * row.val + bit.val,by omega⟩))).flatten =
        List.ofFn (fun index : Fin 32 => bits ⟨32 * column.val + index.val,by omega⟩) := by
    simpa only [Nat.add_assoc] using (List.ofFn_mul' (m := 8) (n := 4)
      (fun index : Fin 32 => bits ⟨32 * column.val + index.val,by omega⟩)).symm
  rw [List.flatten_flatten,List.map_ofFn]
  simp only [Function.comp_def]
  have columns :
      List.ofFn (fun column : Fin 4 => (List.ofFn (fun row : Fin 4 =>
        List.ofFn (fun bit : Fin 8 => bits ⟨32 * column.val + 8 * row.val + bit.val,by omega⟩))).flatten) =
      List.ofFn (fun column : Fin 4 =>
        List.ofFn (fun index : Fin 32 => bits ⟨32 * column.val + index.val,by omega⟩)) := by
    apply congrArg (fun rows : Fin 4 → List α => List.ofFn rows)
    funext column
    exact inner column
  rw [columns]
  exact (List.ofFn_mul' (m := 32) (n := 4) bits).symm

/-- Allocate all16 source byte slices,then all4 column lists,then the outer
state. All original raw formula leaves and their aliases remain unchanged.
Containers are live data;only the leaves are formula roots. -/
theorem aes_affine_source_state_allocation
    (before : Nat → Option (List AesAffinePythonValue)) (limit : Nat)
    (finite : ∀ identity data, before identity = some data → identity ≤ limit)
    (bits : Fin 128 → AesAffinePythonValue)
    (live : ∀ index, AesAffineAllocatedHeap before (bits index)) :
    ∃ byteIdentity : Nat → Nat, ∃ columnIdentity : Nat → Nat, ∃ stateIdentity : Nat,
    ∃ after : Nat → Option (List AesAffinePythonValue), ∃ bound : Nat,
      let bytes := fun index => ((List.ofFn bits).drop (8 * index)).take 8
      let columns := fun column => (List.range 4).map (fun row =>
        AesAffinePythonValue.list (byteIdentity (4 * column + row)) (bytes (4 * column + row)))
      let state := AesAffinePythonValue.list stateIdentity ((List.range 4).map (fun column =>
        AesAffinePythonValue.list (columnIdentity column) (columns column)))
      Relation.ReflTransGen AesAffineListAllocationStep before after ∧
      (∀ old data, before old = some data → after old = some data) ∧
      limit ≤ bound ∧ (∀ identity data, after identity = some data → identity ≤ bound) ∧
      AesAffineAllocatedHeap after state ∧
      (∀ column row : Fin 4,
        after (byteIdentity (4 * column.val + row.val)) =
          some (((List.ofFn bits).drop (32 * column.val + 8 * row.val)).take 8)) := by
  let bytes := fun index => ((List.ofFn bits).drop (8 * index)).take 8
  have byteChildren : ∀ index < 16, ∀ child ∈ bytes index, AesAffineAllocatedHeap before child := by
    intro index inside child member
    have original := List.mem_of_mem_drop (List.mem_of_mem_take member)
    obtain ⟨bit,rfl⟩ := List.mem_ofFn.mp original
    exact live bit
  obtain ⟨byteIdentity,byteHeap,byteBound,_,_,byteTrace,byteFrame,_,byteFinite,byteAllocated⟩ :=
    aes_affine_finite_lists_allocation before limit 16 finite bytes byteChildren
  let columns := fun column => (List.range 4).map (fun row =>
    AesAffinePythonValue.list (byteIdentity (4 * column + row)) (bytes (4 * column + row)))
  have columnChildren : ∀ column < 4, ∀ child ∈ columns column, AesAffineAllocatedHeap byteHeap child := by
    intro column inside child member
    obtain ⟨row,rowInside,rfl⟩ := List.mem_map.mp member
    have small := List.mem_range.mp rowInside
    exact (byteAllocated (4 * column + row) (by omega)).2
  obtain ⟨columnIdentity,columnHeap,columnBound,_,_,columnTrace,columnFrame,_,columnFinite,columnAllocated⟩ :=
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
  refine ⟨byteIdentity,columnIdentity,stateIdentity,after,bound,trace,?_,larger,finiteAfter,final.2.2.2,?_⟩
  · intro old data hit
    exact final.2.1 old data (columnFrame old data (byteFrame old data hit))
  · intro column row
    have small : 4 * column.val + row.val < 16 := by omega
    have stored := final.2.1 _ _ (columnFrame _ _ (byteAllocated _ small).1)
    have offset : 8 * (4 * column.val + row.val) = 32 * column.val + 8 * row.val := by omega
    simpa only [bytes,offset] using stored

/-- Compose source make_sym allocations with all nested state containers.
The source-computed names may repeat. Every initial formula premise is DERIVED;
host allocation/identity realization and intervening AES rounds remain open. -/
theorem aes_affine_named_state_initialization
    (before : Nat → Option (List AesAffinePythonValue)) (limit : Nat)
    (finite : ∀ identity data, before identity = some data → identity ≤ limit)
    (names : Nat → String) :
    ∃ symbolIdentity : Nat → Nat, ∃ byteIdentity : Nat → Nat,
    ∃ columnIdentity : Nat → Nat, ∃ stateIdentity : Nat,
    ∃ after : Nat → Option (List AesAffinePythonValue), ∃ bound : Nat,
      let bits := fun index : Fin 128 => AesAffinePythonValue.list (symbolIdentity index.val) [.text (names index.val)]
      let bytes := fun index => ((List.ofFn bits).drop (8 * index)).take 8
      let columns := fun column => (List.range 4).map (fun row =>
        AesAffinePythonValue.list (byteIdentity (4 * column + row)) (bytes (4 * column + row)))
      let state := AesAffinePythonValue.list stateIdentity ((List.range 4).map (fun column =>
        AesAffinePythonValue.list (columnIdentity column) (columns column)))
      Relation.ReflTransGen AesAffineListAllocationStep before after ∧
      (∀ old data, before old = some data → after old = some data) ∧
      limit ≤ bound ∧ (∀ identity data, after identity = some data → identity ≤ bound) ∧
      AesAffineAllocatedHeap after state ∧
      (∀ index : Fin 128,
        AesAffineAllocatedHeap after (bits index) ∧ AesAffineTypedFormula (bits index) ∧
        ∀ assignment : String → Bool, aesAffineActualFormulaValue assignment (bits index) = assignment (names index.val)) := by
  obtain ⟨symbolIdentity,symbolHeap,symbolBound,_,_,symbolTrace,symbolFrame,symbolLarger,symbolFinite,symbolAllocated,_⟩ :=
    aes_affine_source_symbols_initialization before limit 128 finite names
  let bits := fun index : Fin 128 => AesAffinePythonValue.list (symbolIdentity index.val) [.text (names index.val)]
  have live : ∀ index, AesAffineAllocatedHeap symbolHeap (bits index) := by
    intro index
    exact (symbolAllocated index.val index.isLt).1
  obtain ⟨byteIdentity,columnIdentity,stateIdentity,after,bound,stateTrace,stateFrame,stateLarger,stateFinite,stateLive,_⟩ :=
    aes_affine_source_state_allocation symbolHeap symbolBound symbolFinite bits live
  refine ⟨symbolIdentity,byteIdentity,columnIdentity,stateIdentity,after,bound,
    symbolTrace.trans stateTrace,?_,symbolLarger.trans stateLarger,stateFinite,stateLive,?_⟩
  · intro old data hit
    exact stateFrame old data (symbolFrame old data hit)
  · intro index
    exact ⟨aes_affine_allocated_heap_frame symbolHeap after stateFrame _ (live index),
      (aes_affine_source_symbol_type_value _ _).1,(aes_affine_source_symbol_type_value _ _).2⟩

end CryptoQUBO
