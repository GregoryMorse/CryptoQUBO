module
public import CryptoQUBO.AesMixColumnsTypedCaller
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Occupied raw list cells, including empty lists. Tuples and scalar data do
not allocate list cells. Aliases are unrestricted and must agree on contents.
This is a data relation, not a host allocator or an evaluation certificate. -/
inductive AesAffineAllocatedHeap (heap : Nat → Option (List AesAffinePythonValue)) :
    AesAffinePythonValue → Prop where
  | boolean : (bit : Bool) → AesAffineAllocatedHeap heap (.boolean bit)
  | integer : (value : Int) → AesAffineAllocatedHeap heap (.integer value)
  | text : (name : String) → AesAffineAllocatedHeap heap (.text name)
  | none : AesAffineAllocatedHeap heap .none
  | tuple : (children : List AesAffinePythonValue) →
      (all : ∀ child ∈ children, AesAffineAllocatedHeap heap child) →
      AesAffineAllocatedHeap heap (.tuple children)
  | list : (identity : Nat) → (children : List AesAffinePythonValue) →
      (contents : heap identity = some children) →
      (all : ∀ child ∈ children, AesAffineAllocatedHeap heap child) →
      AesAffineAllocatedHeap heap (.list identity children)

/-- One successful fresh list allocation. Capacity, the host identity codec and
the source/runtime realization of this interface are separate obligations. -/
def AesAffineListAllocationStep
    (before after : Nat → Option (List AesAffinePythonValue)) : Prop :=
  ∃ identity children, before identity = none ∧
    (∀ child ∈ children, AesAffineAllocatedHeap before child) ∧
    after = Function.update before identity (some children)

theorem aes_affine_allocated_heap_stable
    (heap : Nat → Option (List AesAffinePythonValue)) (value : AesAffinePythonValue)
    (allocated : AesAffineAllocatedHeap heap value) :
    AesAffineStableHeap (fun identity => (heap identity).getD []) value := by
  induction allocated with
  | boolean bit => exact .boolean bit
  | integer value => exact .integer value
  | text name => exact .text name
  | none => exact .none
  | tuple children all ih => exact .tuple children ih
  | list identity children contents all ih =>
    exact .list identity children (by simp only [contents,Option.getD_some]) ih

theorem aes_affine_allocated_heap_frame
    (before after : Nat → Option (List AesAffinePythonValue))
    (frame : ∀ identity children, before identity = some children → after identity = some children)
    (value : AesAffinePythonValue) (allocated : AesAffineAllocatedHeap before value) :
    AesAffineAllocatedHeap after value := by
  induction allocated with
  | boolean bit => exact .boolean bit
  | integer value => exact .integer value
  | text name => exact .text name
  | none => exact .none
  | tuple children all ih => exact .tuple children ih
  | list identity children contents all ih => exact .list identity children (frame _ _ contents) ih

theorem aes_affine_allocate_list
    (before : Nat → Option (List AesAffinePythonValue)) (identity : Nat)
    (children : List AesAffinePythonValue) (fresh : before identity = none)
    (live : ∀ child ∈ children, AesAffineAllocatedHeap before child) :
    let after := Function.update before identity (some children)
    AesAffineListAllocationStep before after ∧
    (∀ old contents, before old = some contents → after old = some contents) ∧
    (∀ value, AesAffineAllocatedHeap before value → AesAffineAllocatedHeap after value) ∧
    AesAffineAllocatedHeap after (.list identity children) := by
  dsimp only
  have frame : ∀ old contents, before old = some contents →
      Function.update before identity (some children) old = some contents := by
    intro old contents hit
    have different : old ≠ identity := by intro same; subst old; rw [fresh] at hit; cases hit
    simpa only [Function.update_of_ne different] using hit
  refine ⟨⟨identity,children,fresh,live,rfl⟩,frame,?_,?_⟩
  · exact aes_affine_allocated_heap_frame before _ frame
  · exact .list identity children (by simp) (fun child member =>
      aes_affine_allocated_heap_frame before _ frame child (live child member))

/-- A list comprehension of distinct fresh cells retains every occupied old
cell and all raw aliases. Its children are the already-live shared payload. -/
theorem aes_affine_allocate_lists
    (cells : List (Nat × List AesAffinePythonValue))
    (before : Nat → Option (List AesAffinePythonValue))
    (distinct : (cells.map Prod.fst).Nodup)
    (fresh : ∀ cell ∈ cells, before cell.1 = none)
    (children : ∀ cell ∈ cells, ∀ child ∈ cell.2, AesAffineAllocatedHeap before child) :
    ∃ after : Nat → Option (List AesAffinePythonValue),
      Relation.ReflTransGen AesAffineListAllocationStep before after ∧
      (∀ old contents, before old = some contents → after old = some contents) ∧
      (∀ cell ∈ cells, after cell.1 = some cell.2) ∧
      (∀ cell ∈ cells, AesAffineAllocatedHeap after (.list cell.1 cell.2)) := by
  induction cells generalizing before with
  | nil => exact ⟨before,.refl,fun _ _ hit => hit,by simp,by simp⟩
  | cons cell cells ih =>
    have parts := List.nodup_cons.mp distinct
    have head := aes_affine_allocate_list before cell.1 cell.2 (fresh cell (by simp))
      (children cell (by simp))
    let next := Function.update before cell.1 (some cell.2)
    have tailFresh : ∀ item ∈ cells, next item.1 = none := by
      intro item member
      have different : item.1 ≠ cell.1 := by
        intro same
        exact parts.1 (List.mem_map.mpr ⟨item,member,same⟩)
      simpa only [next,Function.update_of_ne different] using fresh item (by simp [member])
    have tailChildren : ∀ item ∈ cells, ∀ child ∈ item.2, AesAffineAllocatedHeap next child := by
      intro item member child inside
      exact head.2.2.1 child (children item (by simp [member]) child inside)
    obtain ⟨after,trace,old,stored,allocated⟩ := ih next parts.2 tailFresh tailChildren
    refine ⟨after,(Relation.ReflTransGen.refl.tail head.1).trans trace,?_,?_,?_⟩
    · intro oldIdentity contents hit
      exact old oldIdentity contents (head.2.1 oldIdentity contents hit)
    · intro item member
      rcases List.mem_cons.mp member with same | member
      · subst item
        exact old cell.1 cell.2 (by simp [next])
      · exact stored item member
    · intro item member
      rcases List.mem_cons.mp member with same | member
      · subst item
        exact aes_affine_allocated_heap_frame next after old _ head.2.2.2
      · exact allocated item member

theorem aes_affine_nat_tuple_allocated
    (heap : Nat → Option (List AesAffinePythonValue)) (values : List Nat) :
    AesAffineAllocatedHeap heap (aesAffinePythonNatTuple values) := by
  apply AesAffineAllocatedHeap.tuple
  intro child member
  obtain ⟨value,_,rfl⟩ := List.mem_map.mp member
  exact .integer _

theorem aes_affine_basis_tuple_allocated
    (heap : Nat → Option (List AesAffinePythonValue)) (basis : List (Nat × Option Nat)) :
    AesAffineAllocatedHeap heap (aesAffinePythonBasisTuple basis) := by
  apply AesAffineAllocatedHeap.tuple
  intro child member
  obtain ⟨row,_,rfl⟩ := List.mem_map.mp member
  apply AesAffineAllocatedHeap.tuple
  intro item member
  simp only [List.mem_cons,List.not_mem_nil,or_false] at member
  rcases member with rfl | rfl
  · exact .integer _
  · cases row.2 with
    | none => exact .none
    | some pivot => exact .integer _

/-- Occupancy is checked for the shared input list and every output marker.
The source's exact packed payload is retained, with one common input identity.
No per-output liveness, stable-heap or Boolean-value provider is assumed. -/
theorem aes_affine_packed_outputs_allocation
    (before : Nat → Option (List AesAffinePythonValue))
    (masks constants : List Nat) (basis : List (Nat × Option Nat))
    (atoms : List (AesAffineFrozenKey × AesAffinePythonValue))
    (inputsIdentity : Nat) (outputIdentity : Nat → Nat)
    (representatives : ∀ entry ∈ atoms, AesAffineAllocatedHeap before entry.2)
    (inputFresh : before inputsIdentity = none)
    (outputFresh : ∀ index < masks.length, before (outputIdentity index) = none)
    (different : ∀ index < masks.length, outputIdentity index ≠ inputsIdentity)
    (distinct : Function.Injective outputIdentity) :
    ∃ after : Nat → Option (List AesAffinePythonValue),
      Relation.ReflTransGen AesAffineListAllocationStep before after ∧
      (∀ old contents, before old = some contents → after old = some contents) ∧
      after inputsIdentity = some (atoms.map Prod.snd) ∧
      (∀ output ∈ aesAffinePythonPackedOutputs masks constants basis atoms inputsIdentity outputIdentity,
        AesAffineAllocatedHeap after output) ∧
      (∀ output ∈ aesAffinePythonPackedOutputs masks constants basis atoms inputsIdentity outputIdentity,
        AesAffineStableHeap (fun identity => (after identity).getD []) output) := by
  let inputs := atoms.map Prod.snd
  have inputLive : ∀ child ∈ inputs, AesAffineAllocatedHeap before child := by
    intro child member
    obtain ⟨entry,inside,rfl⟩ := List.mem_map.mp member
    exact representatives entry inside
  have first := aes_affine_allocate_list before inputsIdentity inputs inputFresh inputLive
  let next := Function.update before inputsIdentity (some inputs)
  let specification := AesAffinePythonValue.tuple
    [aesAffinePythonNatTuple masks,aesAffinePythonNatTuple constants,aesAffinePythonBasisTuple basis]
  have specLive : AesAffineAllocatedHeap next specification := by
    apply AesAffineAllocatedHeap.tuple
    intro child member
    simp only [List.mem_cons,List.not_mem_nil,or_false] at member
    rcases member with rfl | rfl | rfl
    · exact aes_affine_nat_tuple_allocated next masks
    · exact aes_affine_nat_tuple_allocated next constants
    · exact aes_affine_basis_tuple_allocated next basis
  let cells := (List.range masks.length).map (fun index =>
    (outputIdentity index,[AesAffinePythonValue.integer 23,.integer (Int.ofNat index),
      specification,.list inputsIdentity inputs]))
  have separate : (cells.map Prod.fst).Nodup := by
    change (((List.range masks.length).map _).map Prod.fst).Nodup
    simp only [List.map_map,Function.comp_def]
    exact List.Nodup.map distinct List.nodup_range
  have empty : ∀ cell ∈ cells, next cell.1 = none := by
    intro cell member
    obtain ⟨index,inside,rfl⟩ := List.mem_map.mp member
    have bound := List.mem_range.mp inside
    simpa only [next,Function.update_of_ne (different index bound)] using outputFresh index bound
  have live : ∀ cell ∈ cells, ∀ child ∈ cell.2, AesAffineAllocatedHeap next child := by
    intro cell member child inside
    obtain ⟨index,_,rfl⟩ := List.mem_map.mp member
    simp only [List.mem_cons,List.not_mem_nil,or_false] at inside
    rcases inside with rfl | rfl | rfl | rfl
    · exact .integer 23
    · exact .integer _
    · exact specLive
    · exact first.2.2.2
  obtain ⟨after,trace,frame,stored,allocated⟩ := aes_affine_allocate_lists cells next separate empty live
  have packed : ∀ output ∈ aesAffinePythonPackedOutputs masks constants basis atoms inputsIdentity outputIdentity,
      AesAffineAllocatedHeap after output := by
    intro output member
    obtain ⟨index,inside,rfl⟩ := List.mem_map.mp member
    exact allocated _ (List.mem_map.mpr ⟨index,inside,rfl⟩)
  refine ⟨after,(Relation.ReflTransGen.refl.tail first.1).trans trace,?_,?_,packed,?_⟩
  · intro old contents hit
    exact frame old contents (first.2.1 old contents hit)
  · exact frame inputsIdentity inputs (by simp [next])
  · intro output member
    exact aes_affine_allocated_heap_stable after output (packed output member)

/-- A finite occupied heap supplies fresh identities for the shared input and
all outputs. Freshness is DERIVED from the heap bound, not from bare output-ID
parameters. The actual packed formulas are live, typed and have their accepted
raw affine values. This does not identify these witnesses with a host run. -/
theorem aes_affine_finite_heap_packed_allocation
    (before : Nat → Option (List AesAffinePythonValue)) (limit : Nat)
    (finite : ∀ identity contents, before identity = some contents → identity ≤ limit)
    (masks constants : List Nat) (basis : List (Nat × Option Nat))
    (atoms : List (AesAffineFrozenKey × AesAffinePythonValue))
    (same : masks.length = constants.length) (width : basis.length = masks.length)
    (representatives : ∀ entry ∈ atoms, AesAffineAllocatedHeap before entry.2)
    (typed : ∀ entry ∈ atoms, AesAffineTypedFormula entry.2) :
    ∃ inputsIdentity : Nat, ∃ outputIdentity : Nat → Nat,
    ∃ after : Nat → Option (List AesAffinePythonValue),
      inputsIdentity > limit ∧ (∀ index, outputIdentity index > inputsIdentity) ∧
      Function.Injective outputIdentity ∧
      Relation.ReflTransGen AesAffineListAllocationStep before after ∧
      (∀ old contents, before old = some contents → after old = some contents) ∧
      after inputsIdentity = some (atoms.map Prod.snd) ∧
      (∀ output ∈ aesAffinePythonPackedOutputs masks constants basis atoms inputsIdentity outputIdentity,
        AesAffineAllocatedHeap after output ∧
        AesAffineStableHeap (fun identity => (after identity).getD []) output ∧
        AesAffineTypedFormula output) ∧
      (∀ assignment : String → Bool,
        (aesAffinePythonPackedOutputs masks constants basis atoms inputsIdentity outputIdentity).map
          (aesAffineActualFormulaValue assignment) =
          (List.range masks.length).map (fun index =>
            aesPythonAffineBoolRow (atoms.map (fun entry => aesAffineActualFormulaValue assignment entry.2))
              (masks.getD index 0) (constants.getD index 0))) := by
  let inputsIdentity := limit + 1
  let outputIdentity : Nat → Nat := fun index => limit + 2 + index
  have empty : ∀ identity, limit < identity → before identity = none := by
    intro identity bound
    cases hit : before identity with
    | none => rfl
    | some contents => have bounded := finite identity contents hit; omega
  have inputFresh : before inputsIdentity = none := empty _ (by omega)
  have outputFresh : ∀ index < masks.length, before (outputIdentity index) = none := by
    intro index ignored
    exact empty _ (by dsimp only [outputIdentity]; omega)
  have different : ∀ index < masks.length, outputIdentity index ≠ inputsIdentity := by
    intro index ignored
    dsimp only [outputIdentity,inputsIdentity]
    omega
  have distinct : Function.Injective outputIdentity := by
    intro left right equal
    dsimp only [outputIdentity] at equal
    omega
  obtain ⟨after,trace,frame,inputLive,allocated,stable⟩ :=
    aes_affine_packed_outputs_allocation before masks constants basis atoms inputsIdentity outputIdentity
      representatives inputFresh outputFresh different distinct
  refine ⟨inputsIdentity,outputIdentity,after,by omega,?_,distinct,trace,frame,inputLive,?_,?_⟩
  · intro index
    dsimp only [outputIdentity,inputsIdentity]
    omega
  · intro output member
    exact ⟨allocated output member,stable output member,
      aes_affine_packed_outputs_typed masks constants basis atoms inputsIdentity outputIdentity
        same width typed output member⟩
  · intro assignment
    exact aes_affine_actual_packed_output_values assignment masks constants basis atoms
      inputsIdentity outputIdentity same width typed

end CryptoQUBO
