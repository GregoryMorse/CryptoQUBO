module
public import CryptoQUBO.AesMixColumnsActualRepresentatives
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem aes_affine_actual_boolean_value (assignment : String → Bool) (bit : Bool) :
    aesAffineActualFormulaValue assignment (.boolean bit) = bit := by
  simp [aesAffineActualFormulaValue,aesAffinePythonWork,aesAffineWffValueFuel]

theorem aes_affine_actual_children_evaluate (assignment : String → Bool) (fuel : Nat)
    (inputs : List AesAffinePythonValue)
    (typed : ∀ child ∈ inputs, AesAffineTypedFormula child)
    (enough : ∀ child ∈ inputs, aesAffinePythonWork child ≤ fuel) :
    inputs.mapM (aesAffineWffValueFuel assignment fuel) =
      some (inputs.map (aesAffineActualFormulaValue assignment)) := by
  induction inputs with
  | nil => rfl
  | cons child rest ih =>
    simp only [List.mapM_cons,List.map_cons,
      aes_affine_actual_formula_value_success assignment child (typed child (by simp)) fuel
        (enough child (by simp)),bind,Option.bind]
    rw [ih (fun value member => typed value (by simp [member]))
      (fun value member => enough value (by simp [member]))]
    rfl

theorem aes_affine_actual_negation_value (assignment : String → Bool)
    (root child : AesAffinePythonValue)
    (sequence : aesAffineValueSequence root = some [.integer 0,child])
    (typed : AesAffineTypedFormula child) :
    aesAffineActualFormulaValue assignment root = !(aesAffineActualFormulaValue assignment child) := by
  have smaller := aes_affine_value_sequence_child_work root child _ sequence (by simp)
  have observed := aes_affine_actual_formula_value_success assignment root
    (.negation root child sequence typed) (aesAffinePythonWork root + 1) (by omega)
  rw [aes_affine_value_sequence_evaluator root _ sequence] at observed
  simp only [aesAffineWffValueFuel,bind,Option.bind] at observed
  rw [aes_affine_actual_formula_value_success assignment child typed _ (by omega)] at observed
  exact (Option.some.inj observed).symm

theorem aes_affine_actual_binary_value (assignment : String → Bool)
    (root left right : AesAffinePythonValue) (tag : Nat)
    (sequence : aesAffineValueSequence root = some [left,.integer (Int.ofNat tag),right])
    (lower : 7 ≤ tag) (upper : tag ≤ 16)
    (leftTyped : AesAffineTypedFormula left) (rightTyped : AesAffineTypedFormula right) :
    some (aesAffineActualFormulaValue assignment root) = aesAffineBinaryValue tag
      (aesAffineActualFormulaValue assignment left) (aesAffineActualFormulaValue assignment right) := by
  have leftSmall := aes_affine_value_sequence_child_work root left _ sequence (by simp)
  have rightSmall := aes_affine_value_sequence_child_work root right _ sequence (by simp)
  have observed := aes_affine_actual_formula_value_success assignment root
    (.binary root left right tag sequence lower upper leftTyped rightTyped)
    (aesAffinePythonWork root + 1) (by omega)
  rw [aes_affine_formula_binary_evaluate assignment _ root left right tag sequence,
    aes_affine_actual_formula_value_success assignment left leftTyped _ (by omega),
    aes_affine_actual_formula_value_success assignment right rightTyped _ (by omega)] at observed
  exact observed.symm

/-- Marker inputs are the actual recursively evaluated ordered formulas. The
truth index and every numerical output selector are already part of the raw
interpreter; no freely chosen bit list/index/output is a hypothesis. -/
theorem aes_affine_actual_marker_value (assignment : String → Bool)
    (root specification args : AesAffinePythonValue) (tag selected : Nat)
    (inputs : List AesAffinePythonValue)
    (sequence : aesAffineValueSequence root = some
      [.integer (Int.ofNat tag),.integer (Int.ofNat selected),specification,args])
    (inputSequence : aesAffineValueSequence args = some inputs)
    (domain : AesAffineMarkerDomain inputs.length tag selected specification)
    (typed : ∀ child ∈ inputs, AesAffineTypedFormula child) :
    some (aesAffineActualFormulaValue assignment root) = aesAffineMarkerValue tag selected specification
      (inputs.map (aesAffineActualFormulaValue assignment)) := by
  have argsSmall := aes_affine_value_sequence_child_work root args _ sequence (by simp)
  have enough : ∀ child ∈ inputs, aesAffinePythonWork child ≤ aesAffinePythonWork root := by
    intro child member
    have small := aes_affine_value_sequence_child_work args child inputs inputSequence member
    omega
  have observed := aes_affine_actual_formula_value_success assignment root
    (.marker root specification args tag selected inputs sequence inputSequence domain typed)
    (aesAffinePythonWork root + 1) (by omega)
  rw [aes_affine_formula_marker_evaluate assignment _ root specification args tag selected inputs
    sequence inputSequence,aes_affine_actual_children_evaluate assignment _ inputs typed enough] at observed
  exact observed.symm

theorem aes_affine_actual_xor_foldl (bits : List Bool) (initial : Bool) :
    bits.foldl Bool.xor initial = Bool.xor initial (bits.foldr Bool.xor false) := by
  induction bits generalizing initial with
  | nil => simp
  | cons bit rest ih =>
    simp only [List.foldl_cons,List.foldr_cons,ih]
    exact Bool.xor_assoc _ _ _

theorem aes_affine_actual_xor_foldr_accumulator (bits : List Bool) (initial : Bool) :
    bits.foldr Bool.xor initial = Bool.xor (bits.foldr Bool.xor false) initial := by
  induction bits with
  | nil => simp
  | cons bit rest ih =>
    simp only [List.foldr_cons,ih]
    exact (Bool.xor_assoc _ _ _).symm

theorem aes_affine_actual_xor_reverse (bits : List Bool) :
    bits.reverse.foldr Bool.xor false = bits.foldr Bool.xor false := by
  induction bits with
  | nil => rfl
  | cons bit rest ih =>
    rw [List.reverse_cons,List.foldr_append]
    simp only [List.foldr_cons,List.foldr_nil,Bool.xor_false]
    rw [aes_affine_actual_xor_foldr_accumulator,ih,Bool.xor_comm]

theorem aes_affine_logical_marker_domain_nonempty (arity tag selected : Nat)
    (specification : AesAffinePythonValue)
    (domain : AesAffineMarkerDomain arity tag selected specification)
    (parity : tag = 21 ∨ tag = 22) : selected = 0 ∧ 0 < arity := by
  cases domain <;> omega

theorem aes_affine_actual_nary_parity_value (assignment : String → Bool)
    (root specification args : AesAffinePythonValue) (tag selected : Nat)
    (inputs : List AesAffinePythonValue)
    (sequence : aesAffineValueSequence root = some
      [.integer (Int.ofNat tag),.integer (Int.ofNat selected),specification,args])
    (inputSequence : aesAffineValueSequence args = some inputs)
    (domain : AesAffineMarkerDomain inputs.length tag selected specification)
    (typed : ∀ child ∈ inputs, AesAffineTypedFormula child) (parity : tag = 21 ∨ tag = 22) :
    aesAffineActualFormulaValue assignment root = Bool.xor (decide (tag = 22))
      ((inputs.map (aesAffineActualFormulaValue assignment)).foldr Bool.xor false) := by
  have observed := aes_affine_actual_marker_value assignment root specification args tag selected
    inputs sequence inputSequence domain typed
  obtain ⟨rfl,nonempty⟩ := aes_affine_logical_marker_domain_nonempty inputs.length tag selected
    specification domain parity
  cases inputs with
  | nil => simp at nonempty
  | cons first rest =>
    rcases parity with rfl | rfl
    all_goals
      have value := congrArg (fun output : Option Bool => output.getD false) observed
      simpa [aesAffineMarkerValue,aes_affine_actual_xor_foldl] using value

theorem aes_affine_actual_atomic_plan_value [DecidableEq AesAffineFrozenKey]
    (heap : Nat → List AesAffinePythonValue) (assignment : String → Bool)
    (atoms : List (AesAffineFrozenKey × AesAffinePythonValue))
    (term : AesAffinePythonValue) (typed : AesAffineTypedFormula term)
    (stable : AesAffineStableHeap heap term)
    (proper : aesAffineHeapAtoms heap aesAffineSeparatedFreeze atoms)
    (allTyped : ∀ entry ∈ atoms, AesAffineTypedFormula entry.2)
    (covered : aesAffineSeparatedFreeze term ∈ atoms.map Prod.fst) :
    aesAffineActualFormulaValue assignment term =
      aesAffinePlanValue false (some (aesAffineSeparatedFreeze term))
        (aesAffineActualDictionaryValue assignment atoms) := by
  simp only [aesAffinePlanValue,Option.map_some,Option.getD_some,Bool.false_xor]
  exact (aes_affine_actual_dictionary_covered heap assignment atoms term typed stable proper allTyped covered).symm

theorem aes_affine_keyed_sequence_plan (freeze : AesAffinePythonValue → AesAffineFrozenKey)
    (term : AesAffinePythonValue) (fields : List AesAffinePythonValue)
    (sequence : aesAffineValueSequence term = some fields) :
    aesAffineKeyedPlan freeze term = (aesAffinePythonChildrenPlan term fields).map
      (fun action => (action.1,action.2.1,action.2.2.map (fun _ => freeze term))) := by
  rw [aesAffineKeyedPlan,aes_affine_pending_sequence_plan term fields sequence]

/-- Actual source parser step preserves value,with covered atom values DERIVED
from the actual dictionary. This is the missing semantic instantiation of the
accepted parity algebra;coverage is data,never a Boolean value certificate. -/
theorem aes_affine_actual_keyed_plan_value [DecidableEq AesAffineFrozenKey]
    (heap : Nat → List AesAffinePythonValue) (assignment : String → Bool)
    (atoms : List (AesAffineFrozenKey × AesAffinePythonValue))
    (term : AesAffinePythonValue) (flip : Bool) (pushed : List AesAffinePythonValue)
    (key : Option AesAffineFrozenKey) (typed : AesAffineTypedFormula term)
    (stable : AesAffineStableHeap heap term)
    (proper : aesAffineHeapAtoms heap aesAffineSeparatedFreeze atoms)
    (allTyped : ∀ entry ∈ atoms, AesAffineTypedFormula entry.2)
    (plan : aesAffineKeyedPlan aesAffineSeparatedFreeze term = some (flip,pushed,key))
    (covered : ∀ k, key = some k → k ∈ atoms.map Prod.fst) :
    aesAffineActualFormulaValue assignment term = Bool.xor
      (aesAffinePlanValue flip key (aesAffineActualDictionaryValue assignment atoms))
      ((pushed.map (aesAffineActualFormulaValue assignment)).foldr Bool.xor false) := by
  have atomic : ∀ (typed : AesAffineTypedFormula term),
      (some (false,[],some (aesAffineSeparatedFreeze term)) :
        Option (Bool × List AesAffinePythonValue × Option AesAffineFrozenKey)) = some (flip,pushed,key) →
      aesAffineActualFormulaValue assignment term = Bool.xor
        (aesAffinePlanValue flip key (aesAffineActualDictionaryValue assignment atoms))
        ((pushed.map (aesAffineActualFormulaValue assignment)).foldr Bool.xor false) := by
    intro properTerm action
    cases action
    simpa using aes_affine_actual_atomic_plan_value heap assignment atoms term properTerm stable proper
      allTyped (covered _ rfl)
  cases typed with
  | boolean bit =>
    simp only [aesAffineKeyedPlan,aesAffinePythonPendingPlan,Option.map_some,Option.map_none,
      Option.some.injEq,Prod.mk.injEq] at plan
    rcases plan with ⟨rfl,rfl,rfl⟩
    simp [aes_affine_actual_boolean_value,aesAffinePlanValue]
  | text name =>
    apply atomic (.text name)
    simpa [aesAffineKeyedPlan,aesAffinePythonPendingPlan] using plan
  | «variable» root name sequence =>
    apply atomic (.variable term name sequence)
    simpa [aes_affine_keyed_sequence_plan aesAffineSeparatedFreeze term _ sequence,
      aesAffinePythonChildrenPlan] using plan
  | negation root child sequence childTyped =>
    rw [aes_affine_keyed_sequence_plan aesAffineSeparatedFreeze term _ sequence] at plan
    simp only [aesAffinePythonChildrenPlan,aesAffinePythonNotTag,decide_true,ite_true,
      Option.map_some,Option.map_none,Option.some.injEq,Prod.mk.injEq] at plan
    rcases plan with ⟨rfl,rfl,rfl⟩
    rw [aes_affine_actual_negation_value assignment term child sequence childTyped]
    simp [aesAffinePlanValue]
  | binary root left right tag sequence lower upper leftTyped rightTyped =>
    rw [aes_affine_keyed_sequence_plan aesAffineSeparatedFreeze term _ sequence] at plan
    have effect : aesAffinePythonChildrenPlan term [left,.integer (Int.ofNat tag),right] =
        if (Int.ofNat tag : Int) = 16 ∨ (Int.ofNat tag : Int) = 15 then
          some (decide ((Int.ofNat tag : Int) = 15),[right,left],none)
        else some (false,[],some (aesAffinePythonFreeze term)) := by
      cases left <;> rfl
    rw [effect] at plan
    split at plan
    · rename_i expands
      have values := aes_affine_actual_binary_value assignment term left right tag sequence lower upper
        leftTyped rightTyped
      have codes : tag = 16 ∨ tag = 15 := expands.elim
        (fun h => Or.inl (Int.ofNat.inj h)) (fun h => Or.inr (Int.ofNat.inj h))
      rcases codes with rfl | rfl
      all_goals
        simp only [Option.map_some,Option.map_none,Option.some.injEq,Prod.mk.injEq] at plan
        rcases plan with ⟨rfl,rfl,rfl⟩
        have value := congrArg (fun output : Option Bool => output.getD false) values
        simpa [aesAffineBinaryValue,aesAffinePlanValue,Bool.xor_comm] using value
    · apply atomic (.binary term left right tag sequence lower upper leftTyped rightTyped)
      simpa using plan
  | marker root specification args tag selected inputs sequence inputSequence domain children =>
    rw [aes_affine_keyed_sequence_plan aesAffineSeparatedFreeze term _ sequence] at plan
    simp only [aesAffinePythonChildrenPlan] at plan
    split at plan
    · rename_i expands
      have codes : tag = 21 ∨ tag = 22 := expands.elim
        (fun h => Or.inl (Int.ofNat.inj h)) (fun h => Or.inr (Int.ofNat.inj h))
      have value := aes_affine_actual_nary_parity_value assignment term specification args tag selected inputs
        sequence inputSequence domain children codes
      rw [aes_affine_value_sequence_iterable args inputs inputSequence] at plan
      simp only [bind,Option.bind,Option.map_some,Option.map_none,Option.some.injEq,Prod.mk.injEq] at plan
      rcases plan with ⟨rfl,rfl,rfl⟩
      simp only [List.map_reverse,aes_affine_actual_xor_reverse]
      rw [value]
      simp only [aesAffinePlanValue,Option.map_none,Option.getD_none,Bool.xor_false]
      rcases codes with rfl | rfl <;> rfl
    · apply atomic (.marker term specification args tag selected inputs sequence inputSequence domain children)
      simpa using plan

/-- Every emitted atomic key is stored after the step,even if it was already
in the support. This discharges local key coverage from actual source state. -/
theorem aes_affine_pending_step_emitted_key [DecidableEq AesAffineFrozenKey]
    (term : AesAffinePythonValue) (flip : Bool) (key : AesAffineFrozenKey)
    (state : AesAffinePendingState)
    (covered : ∀ k ∈ state.1.1, k ∈ state.2.map Prod.fst) :
    key ∈ (aesAffinePendingStep term flip (some key) state).2.map Prod.fst := by
  simp only [aesAffinePendingStep]
  split
  · exact covered key (by assumption)
  · exact aes_affine_setdefault_key state.2 key term

end CryptoQUBO
