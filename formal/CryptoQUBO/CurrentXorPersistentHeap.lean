module
public import CryptoQUBO.CurrentXorMaskGreedyReduce
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- A view, not a replacement for the four separately mutated source stores. -/
def currentXorPersistentHeapEncode (bank : List (Nat × Bool)) :
    List Nat × List Bool × List Nat × (Nat → List Nat) :=
  (bank.map Prod.fst, bank.map Prod.snd,
    bank.map (fun pivot => currentXorMaskSourceWeight pivot.1),
    currentXorCandidateIncidence (bank.map Prod.fst))

/-- The actual EMPTY masks/parities/weights/bit-index heap. -/
def currentXorPersistentHeapEmpty :
    List Nat × List Bool × List Nat × (Nat → List Nat) :=
  ([], [], [], fun _ => [])

/-- The actual append index is the OLD mask-list length; weight is cached once. -/
def currentXorPersistentHeapPush
    (heap : List Nat × List Bool × List Nat × (Nat → List Nat))
    (pivot : Nat × Bool) : List Nat × List Bool × List Nat × (Nat → List Nat) :=
  (heap.1 ++ [pivot.1], heap.2.1 ++ [pivot.2],
    heap.2.2.1 ++ [currentXorMaskSourceWeight pivot.1],
    currentXorCandidatePush (currentXorSourceBitLoop pivot.1) heap.1.length heap.2.2.2)

theorem current_xor_persistent_incidence_append (masks : List Nat) (mask bit : Nat) :
    currentXorCandidateIncidence (masks ++ [mask]) bit =
      currentXorCandidatePush (currentXorSourceBitLoop mask) masks.length
        (currentXorCandidateIncidence masks) bit := by
  rw [current_xor_candidate_push_exact _ (current_xor_source_bit_loop_distinct mask)]
  have bits : bit ∈ currentXorSourceBitLoop mask ↔ mask.testBit bit = true := by
    rw [← List.mem_toFinset, current_xor_source_bit_loop_support]
    simp [currentXorMaskSourceSupport]
  simp only [currentXorCandidateIncidence, current_xor_candidate_build_exact,
    List.nil_append, List.zipIdx_append, List.zipIdx_cons, List.zipIdx_nil,
    List.filter_append, List.map_append, List.filter_cons, List.filter_nil]
  by_cases member : mask.testBit bit = true <;> simp [bits, member]

theorem current_xor_persistent_heap_empty :
    currentXorPersistentHeapEmpty = currentXorPersistentHeapEncode [] := by
  rfl

theorem current_xor_persistent_heap_push_encode (bank : List (Nat × Bool))
    (pivot : Nat × Bool) :
    currentXorPersistentHeapPush (currentXorPersistentHeapEncode bank) pivot =
      currentXorPersistentHeapEncode (bank ++ [pivot]) := by
  simp only [currentXorPersistentHeapPush, currentXorPersistentHeapEncode,
    List.map_append, List.map_cons, List.map_nil, List.length_map]
  refine Prod.ext rfl (Prod.ext rfl (Prod.ext rfl ?_))
  funext bit
  simpa only [List.length_map] using
    (current_xor_persistent_incidence_append (bank.map Prod.fst) pivot.1 bit).symm

theorem current_xor_persistent_heap_pair_push_encode (bank : List (Nat × Bool))
    (original reduced : Nat × Bool) :
    currentXorPersistentHeapPush
        (currentXorPersistentHeapPush (currentXorPersistentHeapEncode bank) original) reduced =
      currentXorPersistentHeapEncode (bank ++ [original, reduced]) := by
  rw [current_xor_persistent_heap_push_encode, current_xor_persistent_heap_push_encode]
  simp only [List.append_assoc, List.singleton_append]

/-- Entire insertion trace, carrying the actual persistent heap between insertions. -/
def currentXorPersistentHeapBuild : List (Nat × Bool) →
    (List Nat × List Bool × List Nat × (Nat → List Nat)) →
    (List Nat × List Bool × List Nat × (Nat → List Nat))
  | [], heap => heap
  | pivot :: rest, heap => currentXorPersistentHeapBuild rest (currentXorPersistentHeapPush heap pivot)

theorem current_xor_persistent_heap_build_encode («prefix» entries : List (Nat × Bool)) :
    currentXorPersistentHeapBuild entries (currentXorPersistentHeapEncode «prefix») =
      currentXorPersistentHeapEncode («prefix» ++ entries) := by
  induction entries generalizing «prefix» with
  | nil => simp [currentXorPersistentHeapBuild]
  | cons pivot rest ih =>
    rw [currentXorPersistentHeapBuild, current_xor_persistent_heap_push_encode, ih]
    simp only [List.append_assoc, List.singleton_append]

theorem current_xor_persistent_heap_build_from_empty (entries : List (Nat × Bool)) :
    currentXorPersistentHeapBuild entries currentXorPersistentHeapEmpty =
      currentXorPersistentHeapEncode entries := by
  rw [current_xor_persistent_heap_empty, current_xor_persistent_heap_build_encode]
  rfl

end CryptoQUBO
