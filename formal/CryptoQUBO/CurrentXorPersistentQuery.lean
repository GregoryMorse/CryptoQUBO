module
public import CryptoQUBO.CurrentXorPersistentHeap
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Payload reads use the separate source mask and parity stores. -/
def currentXorPersistentPayload
    (heap : List Nat × List Bool × List Nat × (Nat → List Nat)) (index : Nat) : Nat × Bool :=
  (heap.1[index]!,heap.2.1[index]!)

/-- Source score reads the cached weight at the same candidate index. -/
def currentXorPersistentScore (pending : Nat)
    (heap : List Nat × List Bool × List Nat × (Nat → List Nat)) (index : Nat) : Int :=
  2*(currentXorMaskSourceWeight (pending &&& heap.1[index]!) : Int)-(heap.2.2.1[index]! : Int)

def currentXorPersistentIndices (pending : Nat)
    (heap : List Nat × List Bool × List Nat × (Nat → List Nat)) : List Nat :=
  (currentXorCandidateCollect (currentXorSourceBitLoop pending) heap.2.2.2).sort (· ≤ ·)

/-- Literal mutable best index and best score, including strict first-tie behavior. -/
def currentXorPersistentIndexScan (pending : Nat)
    (heap : List Nat × List Bool × List Nat × (Nat → List Nat)) :
    List Nat → Option Nat → Int → Option Nat × Int
  | [],chosen,bestScore => (chosen,bestScore)
  | index::rest,chosen,bestScore =>
    let score := currentXorPersistentScore pending heap index
    if bestScore<score then currentXorPersistentIndexScan pending heap rest (some index) score
    else currentXorPersistentIndexScan pending heap rest chosen bestScore

theorem current_xor_persistent_payload_encode (bank : List (Nat × Bool)) (index : Nat)
    (bound : index<bank.length) :
    currentXorPersistentPayload (currentXorPersistentHeapEncode bank) index=bank[index]! := by
  simp [currentXorPersistentPayload,currentXorPersistentHeapEncode,getElem!_pos,bound]

theorem current_xor_persistent_score_encode (pending : Nat) (bank : List (Nat × Bool))
    (index : Nat) (bound : index<bank.length) :
    currentXorPersistentScore pending (currentXorPersistentHeapEncode bank) index=
      currentXorSourceMaskScore pending (bank[index]!).1 := by
  simp [currentXorPersistentScore,currentXorPersistentHeapEncode,currentXorSourceMaskScore,
    getElem!_pos,bound]

theorem current_xor_persistent_indices_encode (pending : Nat) (bank : List (Nat × Bool)) :
    currentXorPersistentIndices pending (currentXorPersistentHeapEncode bank)=
      (currentXorSourceCandidates (bank.map Prod.fst) pending).sort (· ≤ ·) := by
  rfl

theorem current_xor_persistent_indices_bound (pending : Nat) (bank : List (Nat × Bool))
    (index : Nat) (member : index∈currentXorPersistentIndices pending (currentXorPersistentHeapEncode bank)) :
    index<bank.length := by
  rw [current_xor_persistent_indices_encode,Finset.mem_sort] at member
  simpa only [List.length_map] using (current_xor_source_candidates_exact _ _ _).mp member |>.1

/-- Complete scan result, preserving the actual stored score as well as chosen payload. -/
theorem current_xor_persistent_index_scan_encode (pending : Nat) (bank : List (Nat × Bool))
    (indices : List Nat) (bounded : ∀ index∈indices,index<bank.length)
    (chosen : Option Nat) (bestScore : Int) :
    let result := currentXorPersistentIndexScan pending (currentXorPersistentHeapEncode bank)
      indices chosen bestScore
    (result.1.map (currentXorPersistentPayload (currentXorPersistentHeapEncode bank)),result.2)=
      currentXorMaskSourceScan pending
        (indices.map (currentXorPersistentPayload (currentXorPersistentHeapEncode bank)))
        (chosen.map (currentXorPersistentPayload (currentXorPersistentHeapEncode bank))) bestScore := by
  induction indices generalizing chosen bestScore with
  | nil => rfl
  | cons index rest ih =>
    have headBound := bounded index (by simp)
    have tailBound : ∀ item∈rest,item<bank.length :=
      fun item member => bounded item (List.mem_cons_of_mem _ member)
    have score := current_xor_persistent_score_encode pending bank index headBound
    have payload := current_xor_persistent_payload_encode bank index headBound
    dsimp only
    simp only [currentXorPersistentIndexScan,List.map_cons,currentXorMaskSourceScan,score,payload]
    split
    · simpa only [Option.map_some,payload] using
        ih tailBound (some index) (currentXorSourceMaskScore pending (bank[index]!).1)
    · exact ih tailBound chosen bestScore

def currentXorPersistentSelect (pending : Nat)
    (heap : List Nat × List Bool × List Nat × (Nat → List Nat)) : Option (Nat × Bool) × Int :=
  let result := currentXorPersistentIndexScan pending heap (currentXorPersistentIndices pending heap) none 0
  (result.1.map (currentXorPersistentPayload heap),result.2)

theorem current_xor_persistent_selection_encode (pending : Nat) (bank : List (Nat × Bool)) :
    currentXorPersistentSelect pending (currentXorPersistentHeapEncode bank)=
      currentXorMaskSourceScan pending (currentXorMaskCandidateValues pending bank) none 0 := by
  rw [currentXorPersistentSelect,current_xor_persistent_index_scan_encode pending bank _
    (fun index member => current_xor_persistent_indices_bound pending bank index member)]
  simp only [Option.map_none,current_xor_persistent_indices_encode,currentXorMaskCandidateValues]
  apply congrArg (fun candidates => currentXorMaskSourceScan pending candidates none 0)
  apply List.map_congr_left
  intro index member
  have bound := current_xor_persistent_indices_bound pending bank index (by
    rwa [current_xor_persistent_indices_encode])
  exact current_xor_persistent_payload_encode bank index bound

end CryptoQUBO
