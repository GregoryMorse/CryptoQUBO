module
public import CryptoQUBO.AesMixColumnsFormulaCongruence
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Actual formula value from its existing finite interpreter and source-work
bound. The fallback is relevant only outside the proved typed domain. -/
def aesAffineActualFormulaValue (assignment : String → Bool) (term : AesAffinePythonValue) : Bool :=
  (aesAffineWffValueFuel assignment (aesAffinePythonWork term) term).getD false

/-- Interpret the actual first stored representative. This reconstructs a
dictionary value from source data and NAME assignments; no atom callback is an
input. The absent-key default is never used for the covered-key conclusions. -/
def aesAffineActualDictionaryValue [DecidableEq AesAffineFrozenKey]
    (assignment : String → Bool) : List (AesAffineFrozenKey × AesAffinePythonValue) →
      AesAffineFrozenKey → Bool
  | [], _ => false
  | entry :: rest, key => if entry.1 = key then aesAffineActualFormulaValue assignment entry.2
      else aesAffineActualDictionaryValue assignment rest key

theorem aes_affine_actual_formula_value_success (assignment : String → Bool)
    (term : AesAffinePythonValue) (typed : AesAffineTypedFormula term) (fuel : Nat)
    (enough : aesAffinePythonWork term ≤ fuel) :
    aesAffineWffValueFuel assignment fuel term = some (aesAffineActualFormulaValue assignment term) := by
  obtain ⟨bit,stable⟩ := aes_affine_typed_value_stable assignment term typed
  simp only [aesAffineActualFormulaValue,stable _ le_rfl,Option.getD_some]
  exact stable fuel enough

theorem aes_affine_actual_formula_value_equal_keys (heap : Nat → List AesAffinePythonValue)
    (assignment : String → Bool) (first second : AesAffinePythonValue)
    (left : AesAffineTypedFormula first) (right : AesAffineTypedFormula second)
    (leftHeap : AesAffineStableHeap heap first) (rightHeap : AesAffineStableHeap heap second)
    (same : aesAffineSeparatedFreeze first = aesAffineSeparatedFreeze second) :
    aesAffineActualFormulaValue assignment first = aesAffineActualFormulaValue assignment second := by
  have values := aes_affine_typed_corrected_keys_value heap assignment
    (max (aesAffinePythonWork first) (aesAffinePythonWork second)) first second left right leftHeap rightHeap same
  rw [aes_affine_actual_formula_value_success assignment first left _ (le_max_left _ _),
    aes_affine_actual_formula_value_success assignment second right _ (le_max_right _ _)] at values
  exact Option.some.inj values

theorem aes_affine_pending_sequence_plan (term : AesAffinePythonValue)
    (fields : List AesAffinePythonValue) (sequence : aesAffineValueSequence term = some fields) :
    aesAffinePythonPendingPlan term = aesAffinePythonChildrenPlan term fields := by
  cases term <;> simp [aesAffineValueSequence] at sequence
  all_goals subst fields; rfl

/-- Every term actually pushed by a typed source parser step is typed. Numeric
marker DATA is not included among formula children or traversed as a formula. -/
theorem aes_affine_pending_plan_typed (term : AesAffinePythonValue)
    (flip : Bool) (pushed : List AesAffinePythonValue) (key : Option AesAffineFrozenKey)
    (typed : AesAffineTypedFormula term)
    (plan : aesAffinePythonPendingPlan term = some (flip,pushed,key)) :
    ∀ child ∈ pushed, AesAffineTypedFormula child := by
  cases typed with
  | boolean bit => cases plan; simp
  | text name => cases plan; simp
  | «variable» root name sequence =>
    rw [aes_affine_pending_sequence_plan term _ sequence] at plan
    simp only [aesAffinePythonChildrenPlan] at plan
    cases plan
    simp
  | negation root child sequence proper =>
    rw [aes_affine_pending_sequence_plan term _ sequence] at plan
    simp only [aesAffinePythonChildrenPlan,aesAffinePythonNotTag,decide_true,ite_true] at plan
    cases plan
    intro value member
    simpa using (List.mem_singleton.mp member ▸ proper)
  | binary root left right tag sequence lower upper leftTyped rightTyped =>
    rw [aes_affine_pending_sequence_plan term _ sequence] at plan
    have effect : aesAffinePythonChildrenPlan term [left,.integer (Int.ofNat tag),right] =
        if (Int.ofNat tag : Int) = 16 ∨ (Int.ofNat tag : Int) = 15 then
          some (decide ((Int.ofNat tag : Int) = 15),[right,left],none)
        else some (false,[],some (aesAffinePythonFreeze term)) := by
      cases left <;> rfl
    rw [effect] at plan
    split at plan
    · cases plan
      intro child member
      simp only [List.mem_cons,List.not_mem_nil,or_false] at member
      rcases member with rfl | rfl
      · exact rightTyped
      · exact leftTyped
    · cases plan
      simp
  | marker root specification args tag selected inputs sequence inputSequence domain proper =>
    rw [aes_affine_pending_sequence_plan term _ sequence] at plan
    simp only [aesAffinePythonChildrenPlan] at plan
    split at plan
    · rw [aes_affine_value_sequence_iterable args inputs inputSequence] at plan
      simp only [bind,Option.bind] at plan
      cases plan
      intro child member
      exact proper child (List.mem_reverse.mp member)
    · cases plan
      simp

theorem aes_affine_pending_step_typed [DecidableEq AesAffineFrozenKey]
    (term : AesAffinePythonValue) (flip : Bool) (key : Option AesAffineFrozenKey)
    (state : AesAffinePendingState) (typed : AesAffineTypedFormula term)
    (initial : ∀ entry ∈ state.2, AesAffineTypedFormula entry.2) :
    ∀ entry ∈ (aesAffinePendingStep term flip key state).2, AesAffineTypedFormula entry.2 := by
  cases key with
  | none => exact initial
  | some key =>
    simp only [aesAffinePendingStep]
    split
    · exact initial
    · unfold aesAffineAtomsSetDefault
      split
      · exact initial
      · intro entry member
        rcases List.mem_append.mp member with old | fresh
        · exact initial entry old
        · have same : entry = (key,term) := by simpa using fresh
          subst entry
          exact typed

theorem aes_affine_keyed_run_typed [DecidableEq AesAffineFrozenKey]
    (freeze : AesAffinePythonValue → AesAffineFrozenKey)
    (pending : List AesAffinePythonValue) (initial final : AesAffinePendingState)
    (typed : ∀ term ∈ pending, AesAffineTypedFormula term)
    (initialAtoms : ∀ entry ∈ initial.2, AesAffineTypedFormula entry.2)
    (success : aesAffineKeyedRun freeze pending initial = some final) :
    ∀ entry ∈ final.2, AesAffineTypedFormula entry.2 := by
  suffices all : ∀ n pending, aesAffinePendingWork pending = n → ∀ initial final,
      (∀ term ∈ pending, AesAffineTypedFormula term) →
      (∀ entry ∈ initial.2, AesAffineTypedFormula entry.2) →
      aesAffineKeyedRun freeze pending initial = some final →
      ∀ entry ∈ final.2, AesAffineTypedFormula entry.2 by
    exact all _ pending rfl initial final typed initialAtoms success
  intro n
  induction n using Nat.strong_induction_on with
  | h n ih =>
    intro pending measured initial final typed initialAtoms success
    cases pending with
    | nil => rw [aesAffineKeyedRun] at success; cases success; exact initialAtoms
    | cons term rest =>
      rw [aesAffineKeyedRun] at success
      split at success
      · cases success
      · rename_i flip pushed key plan
        have smaller : aesAffinePendingWork (pushed ++ rest) < n := by
          rw [← measured]
          exact aes_affine_keyed_stack_work freeze term rest pushed flip key plan
        have firstTyped := typed term (by simp)
        obtain ⟨previous,oldPlan,_⟩ := aes_affine_keyed_plan_frame freeze term flip pushed key plan
        have pushedTyped := aes_affine_pending_plan_typed term flip pushed previous firstTyped oldPlan
        have nextTyped : ∀ child ∈ pushed ++ rest, AesAffineTypedFormula child := by
          intro child member
          rcases List.mem_append.mp member with pushed | later
          · exact pushedTyped child pushed
          · exact typed child (by simp [later])
        exact ih _ smaller (pushed ++ rest) rfl _ final nextTyped
          (aes_affine_pending_step_typed term flip key initial firstTyped initialAtoms) success

theorem aes_affine_keyed_inputs_typed [DecidableEq AesAffineFrozenKey]
    (freeze : AesAffinePythonValue → AesAffineFrozenKey)
    (inputs : List AesAffinePythonValue) (initial final : AesAffineInputsState)
    (typed : ∀ term ∈ inputs, AesAffineTypedFormula term)
    (initialAtoms : ∀ entry ∈ initial.2, AesAffineTypedFormula entry.2)
    (success : aesAffineKeyedInputs freeze inputs initial = some final) :
    ∀ entry ∈ final.2, AesAffineTypedFormula entry.2 := by
  induction inputs generalizing initial with
  | nil =>
    simp only [aesAffineKeyedInputs,Option.some.injEq] at success
    subst final
    exact initialAtoms
  | cons input rest ih =>
    simp only [aesAffineKeyedInputs] at success
    cases run : aesAffineKeyedRun freeze [input] ((∅,false),initial.2) with
    | none => simp [run] at success
    | some result =>
      simp only [run,bind,Option.bind] at success
      have firstTyped : ∀ term ∈ [input], AesAffineTypedFormula term := by
        intro term member
        have same : term = input := by simpa using member
        subst term
        exact typed input (by simp)
      have next := aes_affine_keyed_run_typed freeze [input] ((∅,false),initial.2)
        result firstTyped initialAtoms run
      exact ih _ (fun term member => typed term (by simp [member])) next success

/-- A covered corrected key has the actual value of EVERY typed formula with
that key. Dictionary interpretation is computed from first stored data; it is
not a supplied valuation, and absent keys are excluded by explicit coverage. -/
theorem aes_affine_actual_dictionary_covered [DecidableEq AesAffineFrozenKey]
    (heap : Nat → List AesAffinePythonValue) (assignment : String → Bool)
    (atoms : List (AesAffineFrozenKey × AesAffinePythonValue))
    (term : AesAffinePythonValue) (typed : AesAffineTypedFormula term)
    (stable : AesAffineStableHeap heap term)
    (proper : aesAffineHeapAtoms heap aesAffineSeparatedFreeze atoms)
    (allTyped : ∀ entry ∈ atoms, AesAffineTypedFormula entry.2)
    (covered : aesAffineSeparatedFreeze term ∈ atoms.map Prod.fst) :
    aesAffineActualDictionaryValue assignment atoms (aesAffineSeparatedFreeze term) =
      aesAffineActualFormulaValue assignment term := by
  induction atoms with
  | nil => simp at covered
  | cons entry rest ih =>
    simp only [aesAffineActualDictionaryValue]
    by_cases found : entry.1 = aesAffineSeparatedFreeze term
    · rw [ite_eq_left found]
      have aligned := proper entry (by simp)
      exact aes_affine_actual_formula_value_equal_keys heap assignment entry.2 term
        (allTyped entry (by simp)) typed aligned.2 stable (aligned.1.symm.trans found)
    · rw [ite_eq_right found]
      apply ih (fun value member => proper value (by simp [member]))
        (fun value member => allTyped value (by simp [member]))
      simp only [List.map_cons,List.mem_cons] at covered
      rcases covered with wrong | later
      · exact False.elim (found wrong.symm)
      · exact later

/-- Actual successful values for every final representative, with root syntax,
stable heap,execution and dictionary coverage composed from accepted theorems.
The successful run is DERIVED from typed input syntax. -/
theorem aes_affine_typed_inputs_actual_representatives [DecidableEq AesAffineFrozenKey]
    (heap : Nat → List AesAffinePythonValue) (assignment : String → Bool)
    (inputs : List AesAffinePythonValue)
    (typed : ∀ term ∈ inputs, AesAffineTypedFormula term)
    (stable : ∀ term ∈ inputs, AesAffineStableHeap heap term) :
    ∃ final : AesAffineInputsState,
      aesAffineKeyedInputs aesAffineSeparatedFreeze inputs (([],[]),[]) = some final ∧
      (final.2.map Prod.fst).Nodup ∧
      (∀ entry ∈ final.2,
        AesAffineTypedFormula entry.2 ∧ entry.1 = aesAffineSeparatedFreeze entry.2 ∧
        AesAffineStableHeap heap entry.2 ∧
        aesAffineActualDictionaryValue assignment final.2 entry.1 = aesAffineActualFormulaValue assignment entry.2 ∧
        ∀ fuel, aesAffinePythonWork entry.2 ≤ fuel →
          aesAffineWffValueFuel assignment fuel entry.2 =
            some (aesAffineActualDictionaryValue assignment final.2 entry.1)) := by
  obtain ⟨final,run⟩ := aes_affine_keyed_inputs_total aesAffineSeparatedFreeze inputs
    (fun term member => aes_affine_typed_pending_domain term (typed term member)) (([],[]),[])
  have finalTyped := aes_affine_keyed_inputs_typed aesAffineSeparatedFreeze inputs
    (([],[]),[]) final typed (by simp) run
  have finalHeap := aes_affine_keyed_inputs_heap heap aesAffineSeparatedFreeze inputs
    (([],[]),[]) final stable (by simp [aesAffineHeapAtoms]) run
  have unique := (aes_affine_keyed_inputs_atoms aesAffineSeparatedFreeze inputs (([],[]),[]) final (by simp) run).2
  refine ⟨final,run,unique,?_⟩
  intro entry member
  have observed := finalHeap entry member
  have entryTyped := finalTyped entry member
  have value : aesAffineActualDictionaryValue assignment final.2 entry.1 =
      aesAffineActualFormulaValue assignment entry.2 := by
    rw [observed.1]
    exact aes_affine_actual_dictionary_covered heap assignment final.2 entry.2 entryTyped
      observed.2 finalHeap finalTyped (observed.1 ▸ List.mem_map.mpr ⟨entry,member,rfl⟩)
  refine ⟨entryTyped,observed.1,observed.2,value,?_⟩
  intro fuel enough
  rw [value]
  exact aes_affine_actual_formula_value_success assignment entry.2 entryTyped fuel enough

end CryptoQUBO
