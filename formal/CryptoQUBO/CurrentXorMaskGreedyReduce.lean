module
public import CryptoQUBO.CurrentXorMaskBankSelection
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped symmDiff

theorem current_xor_mask_scan_chosen_positive (pending : Nat) (bank : List (Nat × Bool))
    (incumbent : Option (Nat × Bool)) (bestScore : Int) (nonnegative : 0≤bestScore)
    (valid : ∀ pivot,incumbent=some pivot → 0<currentXorSourceMaskScore pending pivot.1)
    (pivot : Nat × Bool)
    (chosen : (currentXorMaskSourceScan pending bank incumbent bestScore).1=some pivot) :
    0<currentXorSourceMaskScore pending pivot.1 := by
  induction bank generalizing incumbent bestScore with
  | nil => exact valid pivot chosen
  | cons head rest ih =>
    rw [currentXorMaskSourceScan] at chosen
    split at chosen
    · next improves =>
      have positive : 0<currentXorSourceMaskScore pending head.1 := lt_of_le_of_lt nonnegative improves
      exact ih (some head) _ (le_of_lt positive)
        (fun candidate same => by cases Option.some.inj same;exact positive) chosen
    · exact ih incumbent bestScore nonnegative valid chosen

theorem current_xor_mask_score_descent (pending pivot : Nat)
    (positive : 0<currentXorSourceMaskScore pending pivot) :
    currentXorMaskSourceWeight (pending ^^^ pivot)<currentXorMaskSourceWeight pending := by
  let left := currentXorMaskSourceSupport pending
  let right := currentXorMaskSourceSupport pivot
  have union : (left∆right)∪(left∩right)=left∪right := by
    ext position
    simp only [Finset.mem_union,Finset.mem_inter,Finset.mem_symmDiff]
    tauto
  have inter : (left∆right)∩(left∩right)=∅ := by
    ext position
    simp only [Finset.mem_inter,Finset.mem_symmDiff,Finset.notMem_empty,iff_false]
    tauto
  have first := Finset.card_union_add_card_inter (left∆right) (left∩right)
  have second := Finset.card_union_add_card_inter left right
  rw [union,inter,Finset.card_empty,Nat.add_zero] at first
  rw [currentXorSourceMaskScore,current_xor_mask_source_weight_card,
    current_xor_mask_source_support_and,current_xor_mask_source_weight_card] at positive
  rw [current_xor_mask_source_weight_card,current_xor_mask_source_support_xor,
    current_xor_mask_source_weight_card]
  change (left∆right).card<left.card
  change 0<2*(left∩right).card-(right.card : Int) at positive
  omega

/-- Literal full while-loop, using the actual incidence-filtered selector and XOR update. -/
def currentXorMaskSourceReduce (bank : List (Nat × Bool)) (row : Nat × Bool) : Nat × Bool :=
  match _chosen : (currentXorMaskSourceScan row.1 (currentXorMaskCandidateValues row.1 bank) none 0).1 with
  | none => row
  | some pivot => currentXorMaskSourceReduce bank (row.1 ^^^ pivot.1,Bool.xor row.2 pivot.2)
termination_by currentXorMaskSourceWeight row.1
decreasing_by
  apply current_xor_mask_score_descent
  exact current_xor_mask_scan_chosen_positive row.1 _ none 0 (by omega) (by simp) pivot _chosen

/-- The complete numeric loop equals the accepted finite-set loop, retaining domain coverage. -/
theorem current_xor_mask_source_reduce_encode (names : List String)
    (bank : List (Finset String × Bool)) (row : Finset String × Bool)
    (bankCovered : ∀ pivot∈bank,∀ name∈pivot.1,name∈names)
    (rowCovered : ∀ name∈row.1,name∈names) :
    currentXorMaskSourceReduce (bank.map (currentXorMaskBankEncode names))
      (currentXorMaskBankEncode names row)=
      currentXorMaskBankEncode names (currentXorGreedyReduce bank row) ∧
      ∀ name∈(currentXorGreedyReduce bank row).1,name∈names := by
  have correct : ∀ size,∀ row : Finset String × Bool,row.1.card=size →
      (∀ name∈row.1,name∈names) →
      currentXorMaskSourceReduce (bank.map (currentXorMaskBankEncode names))
        (currentXorMaskBankEncode names row)=
        currentXorMaskBankEncode names (currentXorGreedyReduce bank row) ∧
        ∀ name∈(currentXorGreedyReduce bank row).1,name∈names := by
    intro size
    induction size using Nat.strong_induction_on with
    | h size ih =>
      intro row cardinal covered
      have abstractStep : currentXorGreedyReduce bank row=
          (match currentXorGreedyBest row.1 bank with
          | none => row
          | some pivot => currentXorGreedyReduce bank (currentAffineAddRows row pivot)) := by
        rw [currentXorGreedyReduce]
        cases choice : currentXorGreedyBest row.1 bank <;> rfl
      have selection := current_xor_mask_source_selection_complete names row.1 bank covered bankCovered
      rw [currentXorMaskSourceReduce]
      dsimp only [currentXorMaskBankEncode] at selection ⊢
      rw [selection]
      rw [abstractStep]
      cases chosen : currentXorGreedyBest row.1 bank with
      | none =>
        simpa only [chosen,Option.map_none] using
          (show (currentXorNameSetMask names row.1,row.2)=
              (currentXorNameSetMask names row.1,row.2) ∧ ∀ name∈row.1,name∈names from ⟨rfl,covered⟩)
      | some pivot =>
        have good := current_xor_greedy_best_sound row.1 bank pivot chosen
        have pivotCovered := bankCovered pivot good.1
        have smaller := current_xor_greedy_score_descent row.1 pivot good.2
        have newCovered : ∀ name∈(currentAffineAddRows row pivot).1,name∈names := by
          intro name member
          rcases Finset.mem_symmDiff.mp member with first | second
          · exact covered name first.1
          · exact pivotCovered name second.1
        have step : (currentXorNameSetMask names row.1 ^^^ currentXorNameSetMask names pivot.1,
            Bool.xor row.2 pivot.2)=currentXorMaskBankEncode names (currentAffineAddRows row pivot) := by
          apply Prod.ext
          · exact current_xor_name_mask_xor names row.1 pivot.1 (fun name member => by
              rcases Finset.mem_union.mp member with first | second
              · exact covered name first
              · exact pivotCovered name second)
          · rfl
        have result := ih _ (by simpa only [← cardinal,currentAffineAddRows] using smaller)
          (currentAffineAddRows row pivot) rfl newCovered
        simp only [Option.map_some,currentXorMaskBankEncode]
        rw [step]
        exact result
  exact correct _ row rfl rowCovered

theorem current_xor_mask_source_reduce_decoded (names : List String) (distinct : names.Nodup)
    (bank : List (Finset String × Bool)) (row : Finset String × Bool)
    (bankCovered : ∀ pivot∈bank,∀ name∈pivot.1,name∈names)
    (rowCovered : ∀ name∈row.1,name∈names) :
    let result := currentXorMaskSourceReduce (bank.map (currentXorMaskBankEncode names))
      (currentXorMaskBankEncode names row)
    ((currentXorNameMaskDecode names result.1).toFinset,result.2)=currentXorGreedyReduce bank row := by
  obtain ⟨run,covered⟩ := current_xor_mask_source_reduce_encode names bank row bankCovered rowCovered
  dsimp only
  rw [run]
  apply Prod.ext
  · exact current_xor_name_set_mask_decode names distinct _ covered
  · rfl

theorem current_xor_mask_source_reduce_truth (names : List String) (distinct : names.Nodup)
    (bank : List (Finset String × Bool)) (row : Finset String × Bool) (output : String)
    (bankCovered : ∀ pivot∈bank,∀ name∈pivot.1,name∈names)
    (rowCovered : ∀ name∈row.1,name∈names) (value : String → Bool)
    (valid : currentAffineSystemTruth bank value) :
    let result := currentXorMaskSourceReduce (bank.map (currentXorMaskBankEncode names))
      (currentXorMaskBankEncode names row)
    currentAffineRowTruth (currentXorGreedyEquation output
      ((currentXorNameMaskDecode names result.1).toFinset,result.2)) value ↔
      currentAffineRowTruth (currentXorGreedyEquation output row) value := by
  dsimp only
  rw [current_xor_mask_source_reduce_decoded names distinct bank row bankCovered rowCovered]
  exact current_xor_greedy_reduce_correct bank value valid output row

end CryptoQUBO
