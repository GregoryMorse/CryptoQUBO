module
public import CryptoQUBO.CurrentXorPersistentReduce
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped symmDiff

def currentXorPersistentRowEncode (names : List String)
    (row : String × (Finset String × Bool)) : String × (Nat × Bool) :=
  (row.1,currentXorMaskBankEncode names row.2)

def currentXorGreedyFinalBank (bank : List (Finset String × Bool)) :
    List (String × (Finset String × Bool)) → List (Finset String × Bool)
  | [] => bank
  | row::rest =>
    let reduced := currentXorGreedyReduce bank row.2
    currentXorGreedyFinalBank
      (bank++[currentXorGreedyEquation row.1 row.2,currentXorGreedyEquation row.1 reduced]) rest

/-- Literal outer loop: retain the heap, rewrite the row, then insert both full
    equations in original-then-rewritten order, including output cancellation. -/
def currentXorPersistentOuterPass (names : List String)
    (heap : List Nat × List Bool × List Nat × (Nat → List Nat))
    (aligned : currentXorPersistentAligned heap) :
    List (String × (Nat × Bool)) →
      List (String × (Nat × Bool)) × (List Nat × List Bool × List Nat × (Nat → List Nat))
  | [] => ([],heap)
  | row::rest =>
    let reduced := currentXorPersistentReduce heap aligned row.2
    let originalEquation := (row.2.1 ^^^ (1 <<< names.idxOf row.1),row.2.2)
    let reducedEquation := (reduced.1 ^^^ (1 <<< names.idxOf row.1),reduced.2)
    let nextHeap := currentXorPersistentHeapPush (currentXorPersistentHeapPush heap originalEquation) reducedEquation
    let nextAligned := current_xor_persistent_push_aligned _
      (current_xor_persistent_push_aligned heap aligned originalEquation) reducedEquation
    let tail := currentXorPersistentOuterPass names nextHeap nextAligned rest
    ((row.1,reduced)::tail.1,tail.2)

theorem current_xor_persistent_equation_encode (names : List String) (output : String)
    (row : Finset String × Bool) (covered : ∀ name∈row.1,name∈names)
    (outputCovered : output∈names) :
    currentXorMaskBankEncode names (currentXorGreedyEquation output row)=
      ((currentXorMaskBankEncode names row).1 ^^^ (1 <<< names.idxOf output),row.2) := by
  apply Prod.ext
  · exact (current_xor_name_mask_output_cancel names row.1 output (fun name member => by
      rcases Finset.mem_union.mp member with first | second
      · exact covered name first
      · simpa only [Finset.mem_singleton.mp second] using outputCovered)).symm
  · rfl

/-- Entire emitted-row and final-heap correspondence. Coverage is propagated
    through the actual two insertions and every recursive reduction. -/
theorem current_xor_persistent_outer_encode (names : List String)
    (bank : List (Finset String × Bool)) (rows : List (String × (Finset String × Bool)))
    (bankCovered : ∀ pivot∈bank,∀ name∈pivot.1,name∈names)
    (rowsCovered : ∀ row∈rows,row.1∈names ∧ ∀ name∈row.2.1,name∈names) :
    let result := currentXorPersistentOuterPass names
      (currentXorPersistentHeapEncode (bank.map (currentXorMaskBankEncode names)))
      ⟨bank.map (currentXorMaskBankEncode names),rfl⟩
      (rows.map (currentXorPersistentRowEncode names))
    result.1=(currentXorGreedyPass bank rows).map (currentXorPersistentRowEncode names) ∧
      result.2=currentXorPersistentHeapEncode
        ((currentXorGreedyFinalBank bank rows).map (currentXorMaskBankEncode names)) ∧
      (∀ row∈currentXorGreedyPass bank rows,row.1∈names ∧ ∀ name∈row.2.1,name∈names) ∧
      (∀ pivot∈currentXorGreedyFinalBank bank rows,∀ name∈pivot.1,name∈names) := by
  induction rows generalizing bank with
  | nil =>
    exact ⟨rfl,rfl,(by simp [currentXorGreedyPass]),bankCovered⟩
  | cons row rest ih =>
    have headCovered := rowsCovered row (by simp)
    have restCovered : ∀ item∈rest,item.1∈names ∧ ∀ name∈item.2.1,name∈names :=
      fun item member => rowsCovered item (List.mem_cons_of_mem _ member)
    let reduced := currentXorGreedyReduce bank row.2
    let originalEquation := currentXorGreedyEquation row.1 row.2
    let reducedEquation := currentXorGreedyEquation row.1 reduced
    let nextBank := bank++[originalEquation,reducedEquation]
    obtain ⟨reduceRun,reducedCovered⟩ := current_xor_mask_source_reduce_encode names bank row.2 bankCovered headCovered.2
    have persistentRun :
        currentXorPersistentReduce (currentXorPersistentHeapEncode (bank.map (currentXorMaskBankEncode names)))
          ⟨bank.map (currentXorMaskBankEncode names),rfl⟩ (currentXorMaskBankEncode names row.2)=
          currentXorMaskBankEncode names reduced := by
      rw [current_xor_persistent_reduce_encode,reduceRun]
    have originalEncode := current_xor_persistent_equation_encode names row.1 row.2 headCovered.2 headCovered.1
    have reducedEncode := current_xor_persistent_equation_encode names row.1 reduced reducedCovered headCovered.1
    have nextCovered : ∀ pivot∈nextBank,∀ name∈pivot.1,name∈names := by
      intro pivot member name inside
      rcases List.mem_append.mp member with old | later
      · exact bankCovered pivot old name inside
      · simp at later
        rcases later with rfl | rfl
        · rcases Finset.mem_symmDiff.mp inside with first | second
          · exact headCovered.2 name first.1
          · have same := Finset.mem_singleton.mp second.1
            simpa only [same] using headCovered.1
        · rcases Finset.mem_symmDiff.mp inside with first | second
          · exact reducedCovered name first.1
          · have same := Finset.mem_singleton.mp second.1
            simpa only [same] using headCovered.1
    have nextHeap : currentXorPersistentHeapPush
        (currentXorPersistentHeapPush
          (currentXorPersistentHeapEncode (bank.map (currentXorMaskBankEncode names)))
          ((currentXorMaskBankEncode names row.2).1 ^^^ (1 <<< names.idxOf row.1),(currentXorMaskBankEncode names row.2).2))
        ((currentXorMaskBankEncode names reduced).1 ^^^ (1 <<< names.idxOf row.1),(currentXorMaskBankEncode names reduced).2)=
        currentXorPersistentHeapEncode (nextBank.map (currentXorMaskBankEncode names)) := by
      rw [current_xor_persistent_heap_pair_push_encode]
      congr 1
      simp only [nextBank,List.map_append,List.map_cons,List.map_nil,originalEquation,reducedEquation,
        originalEncode,reducedEncode]
      rfl
    obtain ⟨tailRows,tailHeap,tailCovered,tailBankCovered⟩ := ih nextBank nextCovered restCovered
    refine ⟨?_,?_,?_,tailBankCovered⟩
    · simpa only [List.map_cons,currentXorPersistentRowEncode,currentXorPersistentOuterPass,
        currentXorGreedyPass,persistentRun,nextHeap] using
        congrArg (fun tail => (row.1,currentXorMaskBankEncode names reduced)::tail) tailRows
    · simpa only [List.map_cons,currentXorPersistentRowEncode,currentXorPersistentOuterPass,
        currentXorGreedyFinalBank,persistentRun,nextHeap] using tailHeap
    · intro item member
      simp only [currentXorGreedyPass,List.mem_cons] at member
      rcases member with same | later
      · cases same
        exact ⟨headCovered.1,reducedCovered⟩
      · exact tailCovered item later

def currentXorPersistentRowDecode (names : List String)
    (row : String × (Nat × Bool)) : String × (Finset String × Bool) :=
  (row.1,((currentXorNameMaskDecode names row.2.1).toFinset,row.2.2))

theorem current_xor_persistent_outer_decoded (names : List String) (distinct : names.Nodup)
    (rows : List (String × (Finset String × Bool)))
    (covered : ∀ row∈rows,row.1∈names ∧ ∀ name∈row.2.1,name∈names) :
    let result := currentXorPersistentOuterPass names currentXorPersistentHeapEmpty
      ⟨[],current_xor_persistent_heap_empty⟩ (rows.map (currentXorPersistentRowEncode names))
    result.1.map (currentXorPersistentRowDecode names)=currentXorGreedyPass [] rows := by
  obtain ⟨run,_,outputCovered,_⟩ := current_xor_persistent_outer_encode names [] rows (by simp) covered
  dsimp only
  change ((currentXorPersistentOuterPass names (currentXorPersistentHeapEncode ([] : List (Nat × Bool)))
    ⟨[],rfl⟩ (rows.map (currentXorPersistentRowEncode names))).1).map
    (currentXorPersistentRowDecode names)=currentXorGreedyPass [] rows
  erw [run]
  rw [List.map_map]
  calc
    _=(currentXorGreedyPass [] rows).map id := by
      apply List.map_congr_left
      intro row member
      have domain := (outputCovered row member).2
      change (row.1,((currentXorNameMaskDecode names (currentXorNameSetMask names row.2.1)).toFinset,row.2.2))=row
      rw [current_xor_name_set_mask_decode names distinct _ domain]
    _=currentXorGreedyPass [] rows := List.map_id _

theorem current_xor_persistent_outer_truth (names : List String) (distinct : names.Nodup)
    (rows : List (String × (Finset String × Bool)))
    (covered : ∀ row∈rows,row.1∈names ∧ ∀ name∈row.2.1,name∈names) (value : String → Bool) :
    let result := currentXorPersistentOuterPass names currentXorPersistentHeapEmpty
      ⟨[],current_xor_persistent_heap_empty⟩ (rows.map (currentXorPersistentRowEncode names))
    CurrentXorGreedyTruth (result.1.map (currentXorPersistentRowDecode names)) value ↔
      CurrentXorGreedyTruth rows value := by
  dsimp only
  rw [current_xor_persistent_outer_decoded names distinct rows covered]
  exact current_xor_greedy_empty_bank_complete rows value

end CryptoQUBO
