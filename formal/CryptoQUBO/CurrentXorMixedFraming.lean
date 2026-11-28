module
public import CryptoQUBO.CurrentXorCanonicalCaller
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_xor_persistent_outer_aligned (names : List String)
    (heap : List Nat × List Bool × List Nat × (Nat → List Nat))
    (aligned : currentXorPersistentAligned heap) (rows : List (String × (Nat × Bool))) :
    currentXorPersistentAligned (currentXorPersistentOuterPass names heap aligned rows).2 := by
  induction rows generalizing heap with
  | nil => exact aligned
  | cons row rest ih =>
    dsimp only [currentXorPersistentOuterPass]
    apply ih

def currentXorMixedXorRows {α : Type} (rows : List (Sum (String × (Nat × Bool)) α)) :
    List (String × (Nat × Bool)) :=
  rows.filterMap (fun row => match row with | .inl item => some item | .inr _ => none)

/-- Option payloads record non-XOR values AND every XOR/non-XOR position. -/
def currentXorMixedFrame {α : Type} (rows : List (Sum (String × (Nat × Bool)) α)) : List (Option α) :=
  rows.map (fun row => match row with | .inl _ => none | .inr item => some item)

/-- A one-row outer transition is exactly the source XOR branch; other rows
    append unchanged and carry the same heap to the following iteration. -/
def currentXorPersistentMixedPass {α : Type} (names : List String)
    (heap : List Nat × List Bool × List Nat × (Nat → List Nat))
    (aligned : currentXorPersistentAligned heap) :
    List (Sum (String × (Nat × Bool)) α) →
      List (Sum (String × (Nat × Bool)) α) × (List Nat × List Bool × List Nat × (Nat → List Nat))
  | [] => ([],heap)
  | .inr other::rest =>
    let tail := currentXorPersistentMixedPass names heap aligned rest
    (.inr other::tail.1,tail.2)
  | .inl row::rest =>
    let one := currentXorPersistentOuterPass names heap aligned [row]
    let tail := currentXorPersistentMixedPass names one.2
      (current_xor_persistent_outer_aligned names heap aligned [row]) rest
    ((one.1.map Sum.inl)++tail.1,tail.2)

/-- Whole mixed-loop projection and final state, plus exact payload/position frame. -/
theorem current_xor_persistent_mixed_framing {α : Type} (names : List String)
    (heap : List Nat × List Bool × List Nat × (Nat → List Nat))
    (aligned : currentXorPersistentAligned heap) (rows : List (Sum (String × (Nat × Bool)) α)) :
    let result := currentXorPersistentMixedPass names heap aligned rows
    let pure := currentXorPersistentOuterPass names heap aligned (currentXorMixedXorRows rows)
    currentXorMixedXorRows result.1=pure.1 ∧ result.2=pure.2 ∧
      currentXorMixedFrame result.1=currentXorMixedFrame rows := by
  induction rows generalizing heap with
  | nil => exact ⟨rfl,rfl,rfl⟩
  | cons head rest ih =>
    cases head with
    | inr other =>
      obtain ⟨tailRows,tailHeap,tailFrame⟩ := ih heap aligned
      refine ⟨?_,?_,?_⟩
      · simpa only [currentXorPersistentMixedPass,currentXorMixedXorRows,List.filterMap_cons] using tailRows
      · simpa only [currentXorPersistentMixedPass,currentXorMixedXorRows,List.filterMap_cons] using tailHeap
      · simpa only [currentXorPersistentMixedPass,currentXorMixedFrame,List.map_cons] using
          congrArg (fun frame => some other::frame) tailFrame
    | inl row =>
      let one := currentXorPersistentOuterPass names heap aligned [row]
      obtain ⟨tailRows,tailHeap,tailFrame⟩ := ih one.2
        (current_xor_persistent_outer_aligned names heap aligned [row])
      let reduced := currentXorPersistentReduce heap aligned row.2
      refine ⟨?_,?_,?_⟩
      · simpa only [currentXorPersistentMixedPass,currentXorPersistentOuterPass,currentXorMixedXorRows,
          List.map_cons,List.map_nil,List.singleton_append,List.filterMap_cons,List.filterMap_nil,one] using
          congrArg (fun tail => (row.1,reduced)::tail) tailRows
      · simpa only [currentXorPersistentMixedPass,currentXorPersistentOuterPass,currentXorMixedXorRows,
          List.filterMap_cons,one] using tailHeap
      · simpa only [currentXorPersistentMixedPass,currentXorPersistentOuterPass,currentXorMixedFrame,
          List.map_cons,List.map_nil,List.singleton_append,one] using
          congrArg (fun frame => none::frame) tailFrame

end CryptoQUBO
