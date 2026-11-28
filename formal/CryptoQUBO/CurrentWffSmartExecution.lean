module
public import CryptoQUBO.CurrentWffSmartConstructorPlan
public import Mathlib.Tactic.IntervalCases
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

inductive CurrentWffSmartRequest where
  | make : CurrentWffBinary → CurrentWffTree → CurrentWffTree → CurrentWffSmartRequest
  | compress : CurrentWffBinary → CurrentWffTree → CurrentWffTree → CurrentWffSmartRequest
  | decode : Fin 16 → CurrentWffTree → CurrentWffTree → CurrentWffSmartRequest

def currentWffRequestMeasure : CurrentWffSmartRequest → Nat
  | .make _ a b => 3*(currentWffTreeWeight a + currentWffTreeWeight b)+2
  | .compress _ a b => 3*(currentWffTreeWeight a + currentWffTreeWeight b)+1
  | .decode _ a b => 3*(currentWffTreeWeight a + currentWffTreeWeight b)+3

-- Literal eager list: all ten same-input smart binary calls are present.
def currentWffSmartEntries (make : CurrentWffBinary → CurrentWffTree)
    (a b : CurrentWffTree) : List CurrentWffTree :=
  [.constant false,make .nor,make .cnimply,currentWffNegate a,
   make .nimply,currentWffNegate b,make .parity,make .nand,
   make .conjunction,make .xnor,b,make .imply,a,make .cimply,
   make .disjunction,.constant true]

def currentWffSmartExecute (request : CurrentWffSmartRequest) : CurrentWffTree :=
  match request with
  | .make tag a b => match _h : currentWffMakePlan tag a b with
    | .done result => result
    | .compress nextTag c d => currentWffSmartExecute (.compress nextTag c d)
  | .compress tag a b => match _h : currentWffCompressionChoice tag a b with
    | none => .binary tag a b
    | some plan => currentWffSmartExecute
        (.decode ⟨currentWffTruthCode plan.2.2,current_wff_truth_code_bound plan.2.2⟩ plan.1 plan.2.1)
  | .decode code a b =>
      (currentWffSmartEntries (fun tag => currentWffSmartExecute (.make tag a b)) a b).getD code.val (.constant true)
termination_by currentWffRequestMeasure request
decreasing_by
  all_goals simp only [currentWffRequestMeasure]
  · have hw := current_wff_make_plan_operand_weight _ _ _ _ _ _ _h
    omega
  · have hw := current_wff_compression_choice_decreases _ _ _ _ _h
    omega
  · omega

def currentWffRequestValue (assignment : Nat → Bool) : CurrentWffSmartRequest → Bool
  | .make tag a b => currentWffBinaryValue tag (currentWffTreeValue assignment a) (currentWffTreeValue assignment b)
  | .compress tag a b => currentWffBinaryValue tag (currentWffTreeValue assignment a) (currentWffTreeValue assignment b)
  | .decode code a b => currentWffTreeValue assignment (currentWffRawGetBinOp a b code.val)

theorem current_wff_smart_entries_value (make : CurrentWffBinary → CurrentWffTree)
    (a b : CurrentWffTree) (assignment : Nat → Bool) (code : Fin 16)
    (hm : ∀ tag,currentWffTreeValue assignment (make tag) =
      currentWffBinaryValue tag (currentWffTreeValue assignment a) (currentWffTreeValue assignment b)) :
    currentWffTreeValue assignment ((currentWffSmartEntries make a b).getD code.val (.constant true)) =
      currentWffTreeValue assignment (currentWffRawGetBinOp a b code.val) := by
  rcases code with ⟨code,hcode⟩
  interval_cases code <;> simp [currentWffSmartEntries,currentWffRawGetBinOp,currentWffTreeValue,hm]

theorem current_wff_smart_execution_value (request : CurrentWffSmartRequest)
    (assignment : Nat → Bool) :
    currentWffTreeValue assignment (currentWffSmartExecute request) =
      currentWffRequestValue assignment request := by
  suffices h : ∀ n, ∀ r : CurrentWffSmartRequest, currentWffRequestMeasure r = n →
      currentWffTreeValue assignment (currentWffSmartExecute r) = currentWffRequestValue assignment r from
    h _ request rfl
  intro n
  refine Nat.strongRecOn n ?_
  intro n ih r hn
  cases r with
  | make tag a b =>
    rw [currentWffSmartExecute]
    split
    · rename_i result hp
      have hv := current_wff_make_plan_value tag a b assignment
      rw [hp] at hv
      exact hv
    · rename_i nextTag c d hp
      have hw := current_wff_make_plan_operand_weight tag a b c d nextTag hp
      have hm : currentWffRequestMeasure (.compress nextTag c d) < n := by
        simp only [currentWffRequestMeasure] at hn ⊢
        omega
      rw [ih _ hm _ rfl]
      have hv := current_wff_make_plan_value tag a b assignment
      rw [hp] at hv
      exact hv
  | compress tag a b =>
    rw [currentWffSmartExecute]
    split
    · rfl
    · rename_i plan hp
      have hw := current_wff_compression_choice_decreases tag a b plan hp
      have hm : currentWffRequestMeasure
          (.decode ⟨currentWffTruthCode plan.2.2,current_wff_truth_code_bound plan.2.2⟩ plan.1 plan.2.1) < n := by
        simp only [currentWffRequestMeasure] at hn ⊢
        omega
      rw [ih _ hm _ rfl]
      change currentWffTreeValue assignment
        (currentWffRawGetBinOp plan.1 plan.2.1 (currentWffTruthCode plan.2.2)) = _
      exact current_wff_compression_raw_decode_value tag a b assignment plan hp
  | decode code a b =>
    rw [currentWffSmartExecute]
    apply current_wff_smart_entries_value
    intro tag
    have hm : currentWffRequestMeasure (.make tag a b) < n := by
      simp only [currentWffRequestMeasure] at hn ⊢
      omega
    exact ih _ hm _ rfl

-- Every eager table entry is covered, even if code selects a different entry.
theorem current_wff_eager_constructor_entries (a b : CurrentWffTree) (assignment : Nat → Bool) :
    ∀ tag,currentWffTreeValue assignment (currentWffSmartExecute (.make tag a b)) =
      currentWffBinaryValue tag (currentWffTreeValue assignment a) (currentWffTreeValue assignment b) := by
  intro tag
  exact current_wff_smart_execution_value (.make tag a b) assignment

end CryptoQUBO
