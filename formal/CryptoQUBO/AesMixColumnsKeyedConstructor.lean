module
public import CryptoQUBO.AesMixColumnsAffineSerialize
public import CryptoQUBO.AesMixColumnsFreezeReadback
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Only the atomic key changes. All source control decisions, pending stack
pushes, flip bits, unsupported-input failures and iteration order are retained.
The source model's old pure key is discarded, not used to merge any support. -/
def aesAffineKeyedPlan (freeze : AesAffinePythonValue → AesAffineFrozenKey)
    (term : AesAffinePythonValue) :
    Option (Bool × List AesAffinePythonValue × Option AesAffineFrozenKey) :=
  (aesAffinePythonPendingPlan term).map (fun action =>
    (action.1, action.2.1, action.2.2.map (fun _ => freeze term)))

theorem aes_affine_keyed_plan_frame (freeze : AesAffinePythonValue → AesAffineFrozenKey)
    (term : AesAffinePythonValue) (flip : Bool) (pushed : List AesAffinePythonValue)
    (key : Option AesAffineFrozenKey)
    (success : aesAffineKeyedPlan freeze term = some (flip,pushed,key)) :
    ∃ previous : Option AesAffineFrozenKey,
      aesAffinePythonPendingPlan term = some (flip,pushed,previous) ∧
      key = previous.map (fun _ => freeze term) := by
  unfold aesAffineKeyedPlan at success
  cases old : aesAffinePythonPendingPlan term with
  | none => simp [old] at success
  | some action =>
    rcases action with ⟨f,children,previous⟩
    simp only [old, Option.map_some, Option.some.injEq] at success
    cases success
    exact ⟨previous,rfl,rfl⟩

theorem aes_affine_keyed_stack_work (freeze : AesAffinePythonValue → AesAffineFrozenKey)
    (term : AesAffinePythonValue) (rest pushed : List AesAffinePythonValue)
    (flip : Bool) (key : Option AesAffineFrozenKey)
    (success : aesAffineKeyedPlan freeze term = some (flip,pushed,key)) :
    aesAffinePendingWork (pushed ++ rest) < aesAffinePendingWork (term :: rest) := by
  obtain ⟨previous,plan,_⟩ := aes_affine_keyed_plan_frame freeze term flip pushed key success
  exact aes_affine_stack_work term rest pushed flip previous plan

theorem aes_affine_keyed_plan_key (freeze : AesAffinePythonValue → AesAffineFrozenKey)
    (term : AesAffinePythonValue) (flip : Bool) (pushed : List AesAffinePythonValue)
    (key : Option AesAffineFrozenKey)
    (success : aesAffineKeyedPlan freeze term = some (flip,pushed,key)) :
    ∀ k, key = some k → k = freeze term := by
  obtain ⟨previous,_,same⟩ := aes_affine_keyed_plan_frame freeze term flip pushed key success
  cases previous <;> simp_all

def aesAffineKeyedRun (freeze : AesAffinePythonValue → AesAffineFrozenKey) [DecidableEq AesAffineFrozenKey]
    (pending : List AesAffinePythonValue) (state : AesAffinePendingState) : Option AesAffinePendingState :=
  match pending with
  | [] => some state
  | term :: rest =>
    match _plan : aesAffineKeyedPlan freeze term with
    | none => none
    | some (flip, pushed, key) =>
      aesAffineKeyedRun freeze (pushed ++ rest) (aesAffinePendingStep term flip key state)
termination_by aesAffinePendingWork pending
decreasing_by exact aes_affine_keyed_stack_work freeze term rest pushed flip key _plan


theorem aes_affine_keyed_run_atoms (freeze : AesAffinePythonValue → AesAffineFrozenKey) [DecidableEq AesAffineFrozenKey]
    (pending : List AesAffinePythonValue) (initial final : AesAffinePendingState)
    (unique : (initial.2.map Prod.fst).Nodup)
    (finished : aesAffineKeyedRun freeze pending initial = some final) :
    initial.2 <+: final.2 ∧ (final.2.map Prod.fst).Nodup := by
  suffices all : ∀ n pending, aesAffinePendingWork pending = n → ∀ initial final,
      (initial.2.map Prod.fst).Nodup →
      aesAffineKeyedRun freeze pending initial = some final →
      initial.2 <+: final.2 ∧ (final.2.map Prod.fst).Nodup by
    exact all _ pending rfl initial final unique finished
  intro n
  induction n using Nat.strong_induction_on with
  | h n ih =>
    intro pending measured initial final unique finished
    cases pending with
    | nil =>
      rw [aesAffineKeyedRun] at finished
      cases finished
      exact ⟨List.prefix_rfl, unique⟩
    | cons term rest =>
      rw [aesAffineKeyedRun] at finished
      split at finished
      · cases finished
      · rename_i flip pushed key plan
        have smaller : aesAffinePendingWork (pushed ++ rest) < n := by
          rw [← measured]
          exact aes_affine_keyed_stack_work freeze term rest pushed flip key plan
        have step := aes_affine_pending_step_atoms term flip key initial unique
        have next := ih _ smaller (pushed ++ rest) rfl _ final step.2 finished
        exact ⟨step.1.trans next.1, next.2⟩


theorem aes_affine_keyed_run_covered (freeze : AesAffinePythonValue → AesAffineFrozenKey) [DecidableEq AesAffineFrozenKey]
    (pending : List AesAffinePythonValue) (initial final : AesAffinePendingState)
    (unique : (initial.2.map Prod.fst).Nodup)
    (covered : ∀ key ∈ initial.1.1, key ∈ initial.2.map Prod.fst)
    (success : aesAffineKeyedRun freeze pending initial = some final) :
    ∀ key ∈ final.1.1, key ∈ final.2.map Prod.fst := by
  suffices all : ∀ n pending, aesAffinePendingWork pending = n → ∀ initial final,
      (initial.2.map Prod.fst).Nodup →
      (∀ key ∈ initial.1.1, key ∈ initial.2.map Prod.fst) →
      aesAffineKeyedRun freeze pending initial = some final →
      ∀ key ∈ final.1.1, key ∈ final.2.map Prod.fst by
    exact all _ pending rfl initial final unique covered success
  intro n
  induction n using Nat.strong_induction_on with
  | h n ih =>
    intro pending measured initial final unique covered success
    cases pending with
    | nil =>
      rw [aesAffineKeyedRun] at success
      cases success
      exact covered
    | cons term rest =>
      rw [aesAffineKeyedRun] at success
      split at success
      · cases success
      · rename_i flip pushed key plan
        have smaller : aesAffinePendingWork (pushed ++ rest) < n := by
          rw [← measured]
          exact aes_affine_keyed_stack_work freeze term rest pushed flip key plan
        exact ih _ smaller (pushed ++ rest) rfl _ final
          (aes_affine_pending_step_atoms term flip key initial unique).2
          (aes_affine_pending_step_covered term flip key initial unique covered) success


def aesAffineKeyedInputs (freeze : AesAffinePythonValue → AesAffineFrozenKey) [DecidableEq AesAffineFrozenKey]
    (inputs : List AesAffinePythonValue) (state : AesAffineInputsState) : Option AesAffineInputsState :=
  match inputs with
  | [] => some state
  | value :: rest => do
    let result ← aesAffineKeyedRun freeze [value] ((∅, false), state.2)
    aesAffineKeyedInputs freeze rest
      ((state.1.1 ++ [result.1.1], state.1.2 ++ [result.1.2]), result.2)


theorem aes_affine_keyed_inputs_lengths (freeze : AesAffinePythonValue → AesAffineFrozenKey) [DecidableEq AesAffineFrozenKey]
    (inputs : List AesAffinePythonValue) (initial final : AesAffineInputsState)
    (success : aesAffineKeyedInputs freeze inputs initial = some final) :
    final.1.1.length = initial.1.1.length + inputs.length ∧
      final.1.2.length = initial.1.2.length + inputs.length := by
  induction inputs generalizing initial with
  | nil =>
    simp only [aesAffineKeyedInputs, Option.some.injEq] at success
    subst final
    simp
  | cons input rest ih =>
    simp only [aesAffineKeyedInputs] at success
    cases run : aesAffineKeyedRun freeze [input] ((∅, false), initial.2) with
    | none => simp [run] at success
    | some result =>
      simp only [run, bind, Option.bind] at success
      have next := ih _ success
      change final.1.1.length = (initial.1.1 ++ [result.1.1]).length + rest.length ∧
        final.1.2.length = (initial.1.2 ++ [result.1.2]).length + rest.length at next
      simp only [List.length_append, List.length_cons, List.length_nil] at next ⊢
      constructor <;> omega


theorem aes_affine_keyed_inputs_atoms (freeze : AesAffinePythonValue → AesAffineFrozenKey) [DecidableEq AesAffineFrozenKey]
    (inputs : List AesAffinePythonValue) (initial final : AesAffineInputsState)
    (unique : (initial.2.map Prod.fst).Nodup)
    (success : aesAffineKeyedInputs freeze inputs initial = some final) :
    initial.2 <+: final.2 ∧ (final.2.map Prod.fst).Nodup := by
  induction inputs generalizing initial with
  | nil =>
    simp only [aesAffineKeyedInputs, Option.some.injEq] at success
    subst final
    exact ⟨List.prefix_rfl, unique⟩
  | cons input rest ih =>
    simp only [aesAffineKeyedInputs] at success
    cases run : aesAffineKeyedRun freeze [input] ((∅, false), initial.2) with
    | none => simp [run] at success
    | some result =>
      simp only [run, bind, Option.bind] at success
      have step := aes_affine_keyed_run_atoms freeze [input] ((∅, false), initial.2) result unique run
      have next := ih _ step.2 success
      exact ⟨step.1.trans next.1, next.2⟩


theorem aes_affine_keyed_inputs_covered (freeze : AesAffinePythonValue → AesAffineFrozenKey) [DecidableEq AesAffineFrozenKey]
    (inputs : List AesAffinePythonValue) (initial final : AesAffineInputsState)
    (unique : (initial.2.map Prod.fst).Nodup)
    (covered : ∀ support ∈ initial.1.1, ∀ key ∈ support, key ∈ initial.2.map Prod.fst)
    (success : aesAffineKeyedInputs freeze inputs initial = some final) :
    ∀ support ∈ final.1.1, ∀ key ∈ support, key ∈ final.2.map Prod.fst := by
  induction inputs generalizing initial with
  | nil =>
    simp only [aesAffineKeyedInputs, Option.some.injEq] at success
    subst final
    exact covered
  | cons input rest ih =>
    simp only [aesAffineKeyedInputs] at success
    cases run : aesAffineKeyedRun freeze [input] ((∅, false), initial.2) with
    | none => simp [run] at success
    | some result =>
      simp only [run, bind, Option.bind] at success
      have frame := aes_affine_keyed_run_atoms freeze [input] ((∅, false), initial.2) result unique run
      have newCovered := aes_affine_keyed_run_covered freeze [input] ((∅, false), initial.2) result unique
        (by simp) run
      apply ih _ frame.2 _ success
      intro support member key inside
      change support ∈ initial.1.1 ++ [result.1.1] at member
      rcases List.mem_append.mp member with old | fresh
      · obtain ⟨entry,entryMember,equal⟩ := List.mem_map.mp (covered support old key inside)
        exact List.mem_map.mpr ⟨entry,frame.1.subset entryMember,equal⟩
      · have same : support = result.1.1 := by simpa using fresh
        exact newCovered key (same ▸ inside)


theorem aes_affine_keyed_inputs_serialize_exact (freeze : AesAffinePythonValue → AesAffineFrozenKey) [DecidableEq AesAffineFrozenKey]
    (inputs : List AesAffinePythonValue) (initialAtoms : List (AesAffineFrozenKey × AesAffinePythonValue))
    (final : AesAffineInputsState) (masks constants : List Nat)
    (unique : (initialAtoms.map Prod.fst).Nodup)
    (success : aesAffineKeyedInputs freeze inputs (([],[]),initialAtoms) = some final) :
    let rows := aesAffinePythonFlattenRows final.1.1.length final.1.1 final.1.2 masks constants
    let keys := final.2.map Prod.fst
    keys.Nodup ∧ (aesAffinePythonSerializeRows keys rows).1.length = min masks.length constants.length ∧
    (aesAffinePythonSerializeRows keys rows).2 = rows.map Prod.snd ∧
    ∀ row ∈ rows, aesAffinePythonPositionMask keys row.1 < 2 ^ keys.length ∧
      (aesAffinePythonPositionDecode keys (aesAffinePythonPositionMask keys row.1)).toFinset = row.1 := by
  have frame := aes_affine_keyed_inputs_atoms freeze inputs (([],[]),initialAtoms) final unique success
  have covered := aes_affine_keyed_inputs_covered freeze inputs (([],[]),initialAtoms) final unique (by simp) success
  have rowCoverage := aes_affine_flattened_rows_covered final masks constants covered
  have encoded := aes_affine_serialize_rows_exact (final.2.map Prod.fst) frame.2 _ rowCoverage
  refine ⟨frame.2,?_,encoded.2.1,encoded.2.2⟩
  simpa only [aesAffinePythonFlattenRows, List.length_map, List.length_zip] using encoded.1


def aesAffineKeyedFullCall (freeze : AesAffinePythonValue → AesAffineFrozenKey) [DecidableEq AesAffineFrozenKey]
    (inputs : List AesAffinePythonValue) (masks constants : List Nat)
    (basis : List (Nat × Option Nat)) (inputsIdentity : Nat) (outputIdentity : Nat → Nat) :
    Option (List AesAffinePythonValue) :=
  if masks.length ≠ constants.length then none
  else if basis.length ≠ masks.length then none
  else match aesAffinePythonBooleanInputs inputs with
    | some bits => (aesPythonAffineBoolCall bits masks constants basis).map (List.map AesAffinePythonValue.boolean)
    | none => do
      let final ← aesAffineKeyedInputs freeze inputs (([],[]),[])
      let rows := aesAffinePythonFlattenRows inputs.length final.1.1 final.1.2 masks constants
      let encoded := aesAffinePythonSerializeRows (final.2.map Prod.fst) rows
      pure (aesAffinePythonPackedOutputs encoded.1 encoded.2 basis final.2 inputsIdentity outputIdentity)


theorem aes_affine_keyed_full_call_bool (freeze : AesAffinePythonValue → AesAffineFrozenKey) [DecidableEq AesAffineFrozenKey]
    (bits : List Bool) (masks constants : List Nat) (basis : List (Nat × Option Nat))
    (inputsIdentity : Nat) (outputIdentity : Nat → Nat) :
    aesAffineKeyedFullCall freeze (bits.map AesAffinePythonValue.boolean) masks constants basis
      inputsIdentity outputIdentity =
      (aesPythonAffineBoolCall bits masks constants basis).map (List.map AesAffinePythonValue.boolean) := by
  by_cases same : masks.length = constants.length
  · by_cases width : basis.length = masks.length
    · simp [aesAffineKeyedFullCall, same, width, aes_affine_boolean_inputs_map]
    · have wrong : basis.length ≠ constants.length := by omega
      simp [aesAffineKeyedFullCall, aesPythonAffineBoolCall, same, wrong]
  · simp [aesAffineKeyedFullCall, aesPythonAffineBoolCall, same]


theorem aes_affine_keyed_full_call_symbolic (freeze : AesAffinePythonValue → AesAffineFrozenKey) [DecidableEq AesAffineFrozenKey]
    (inputs : List AesAffinePythonValue) (masks constants : List Nat)
    (basis : List (Nat × Option Nat)) (inputsIdentity : Nat) (outputIdentity : Nat → Nat)
    (final : AesAffineInputsState) (same : masks.length = constants.length)
    (width : basis.length = masks.length) (symbolic : aesAffinePythonBooleanInputs inputs = none)
    (success : aesAffineKeyedInputs freeze inputs (([],[]),[]) = some final) :
    let rows := aesAffinePythonFlattenRows final.1.1.length final.1.1 final.1.2 masks constants
    let encoded := aesAffinePythonSerializeRows (final.2.map Prod.fst) rows
    aesAffineKeyedFullCall freeze inputs masks constants basis inputsIdentity outputIdentity =
      some (aesAffinePythonPackedOutputs encoded.1 encoded.2 basis final.2 inputsIdentity outputIdentity) ∧
    (final.2.map Prod.fst).Nodup ∧
    ∀ row ∈ rows,
      aesAffinePythonPositionMask (final.2.map Prod.fst) row.1 < 2 ^ (final.2.map Prod.fst).length ∧
      (aesAffinePythonPositionDecode (final.2.map Prod.fst)
        (aesAffinePythonPositionMask (final.2.map Prod.fst) row.1)).toFinset = row.1 := by
  have lengths := aes_affine_keyed_inputs_lengths freeze inputs (([],[]),[]) final success
  have length : final.1.1.length = inputs.length := by simpa using lengths.1
  have encoded := aes_affine_keyed_inputs_serialize_exact freeze inputs [] final masks constants (by simp) success
  refine ⟨?_,encoded.1,encoded.2.2.2⟩
  simp only [aesAffineKeyedFullCall, same, width, ne_eq, not_true_eq_false, ite_false,
    symbolic, success, bind, Option.bind, pure, length]


/-- Actual heap CONTENTS, not a function assigning truth values to atom keys.
Each dictionary entry records the key of its retained actual representative. -/
def aesAffineHeapAtoms (heap : Nat → List AesAffinePythonValue)
    (freeze : AesAffinePythonValue → AesAffineFrozenKey)
    (atoms : List (AesAffineFrozenKey × AesAffinePythonValue)) : Prop :=
  ∀ entry ∈ atoms, entry.1 = freeze entry.2 ∧ AesAffineStableHeap heap entry.2

theorem aes_affine_iterable_heap (heap : Nat → List AesAffinePythonValue)
    (term : AesAffinePythonValue) (children : List AesAffinePythonValue)
    (stable : AesAffineStableHeap heap term)
    (iterable : aesAffinePythonIterable term = some children) :
    ∀ child ∈ children, AesAffineStableHeap heap child := by
  cases stable with
  | boolean bit => simp [aesAffinePythonIterable] at iterable
  | integer value => simp [aesAffinePythonIterable] at iterable
  | none => simp [aesAffinePythonIterable] at iterable
  | tuple values all =>
    simp only [aesAffinePythonIterable, Option.some.injEq] at iterable
    subst children
    exact all
  | list identity values contents all =>
    simp only [aesAffinePythonIterable, Option.some.injEq] at iterable
    subst children
    exact all
  | text name =>
    simp only [aesAffinePythonIterable, Option.some.injEq] at iterable
    subst children
    intro child member
    obtain ⟨character,_,rfl⟩ := List.mem_map.mp member
    exact AesAffineStableHeap.text _

theorem aes_affine_children_plan_heap (heap : Nat → List AesAffinePythonValue)
    (term : AesAffinePythonValue) (children pushed : List AesAffinePythonValue)
    (flip : Bool) (key : Option AesAffineFrozenKey)
    (all : ∀ child ∈ children, AesAffineStableHeap heap child)
    (plan : aesAffinePythonChildrenPlan term children = some (flip,pushed,key)) :
    ∀ child ∈ pushed, AesAffineStableHeap heap child := by
  unfold aesAffinePythonChildrenPlan at plan
  split at plan
  · split at plan
    · cases plan
      intro child member
      apply all child
      simp only [List.mem_cons] at member ⊢
      tauto
    · cases plan
      simp
  · split at plan
    · cases plan
      intro child member
      apply all child
      simp only [List.mem_cons] at member ⊢
      tauto
    · cases plan
      simp
  · split at plan
    · rename_i tag ignoredFirst ignoredSecond args tagCase
      cases he : aesAffinePythonIterable args with
      | none => simp [he] at plan
      | some values =>
        simp only [he] at plan
        rcases plan with ⟨rfl,rfl,rfl⟩
        have actual := aes_affine_iterable_heap heap args values (all args (by simp)) he
        intro child member
        exact actual child (List.mem_reverse.mp member)
    · cases plan
      simp
  · cases plan
    simp

theorem aes_affine_pending_plan_heap (heap : Nat → List AesAffinePythonValue)
    (term : AesAffinePythonValue) (flip : Bool) (pushed : List AesAffinePythonValue)
    (key : Option AesAffineFrozenKey) (stable : AesAffineStableHeap heap term)
    (plan : aesAffinePythonPendingPlan term = some (flip,pushed,key)) :
    ∀ child ∈ pushed, AesAffineStableHeap heap child := by
  cases stable with
  | boolean bit => cases plan; simp
  | integer value => simp [aesAffinePythonPendingPlan] at plan
  | none => simp [aesAffinePythonPendingPlan] at plan
  | text name => cases plan; simp
  | tuple children all => exact aes_affine_children_plan_heap heap _ children pushed flip key all plan
  | list identity children contents all => exact aes_affine_children_plan_heap heap _ children pushed flip key all plan

theorem aes_affine_pending_step_heap [DecidableEq AesAffineFrozenKey]
    (heap : Nat → List AesAffinePythonValue) (freeze : AesAffinePythonValue → AesAffineFrozenKey)
    (term : AesAffinePythonValue) (flip : Bool) (key : Option AesAffineFrozenKey)
    (state : AesAffinePendingState) (stable : AesAffineStableHeap heap term)
    (aligned : ∀ k, key = some k → k = freeze term)
    (initial : aesAffineHeapAtoms heap freeze state.2) :
    aesAffineHeapAtoms heap freeze (aesAffinePendingStep term flip key state).2 := by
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
          exact ⟨aligned key rfl, stable⟩

/-- The actual loop derives representative keys and stable observations from
its input stack and its initial dictionary, including after cancellations. -/
theorem aes_affine_keyed_run_heap [DecidableEq AesAffineFrozenKey]
    (heap : Nat → List AesAffinePythonValue) (freeze : AesAffinePythonValue → AesAffineFrozenKey)
    (pending : List AesAffinePythonValue) (initial final : AesAffinePendingState)
    (stable : ∀ term ∈ pending, AesAffineStableHeap heap term)
    (initialAtoms : aesAffineHeapAtoms heap freeze initial.2)
    (success : aesAffineKeyedRun freeze pending initial = some final) :
    aesAffineHeapAtoms heap freeze final.2 := by
  suffices all : ∀ n pending, aesAffinePendingWork pending = n → ∀ initial final,
      (∀ term ∈ pending, AesAffineStableHeap heap term) →
      aesAffineHeapAtoms heap freeze initial.2 →
      aesAffineKeyedRun freeze pending initial = some final →
      aesAffineHeapAtoms heap freeze final.2 by
    exact all _ pending rfl initial final stable initialAtoms success
  intro n
  induction n using Nat.strong_induction_on with
  | h n ih =>
    intro pending measured initial final stable initialAtoms success
    cases pending with
    | nil =>
      rw [aesAffineKeyedRun] at success
      cases success
      exact initialAtoms
    | cons term rest =>
      rw [aesAffineKeyedRun] at success
      split at success
      · cases success
      · rename_i flip pushed key plan
        have smaller : aesAffinePendingWork (pushed ++ rest) < n := by
          rw [← measured]
          exact aes_affine_keyed_stack_work freeze term rest pushed flip key plan
        have firstStable := stable term (by simp)
        obtain ⟨previous,oldPlan,_⟩ := aes_affine_keyed_plan_frame freeze term flip pushed key plan
        have pushedStable := aes_affine_pending_plan_heap heap term flip pushed previous firstStable oldPlan
        have nextStable : ∀ child ∈ pushed ++ rest, AesAffineStableHeap heap child := by
          intro child member
          rcases List.mem_append.mp member with pushed | later
          · exact pushedStable child pushed
          · exact stable child (by simp [later])
        have nextAtoms := aes_affine_pending_step_heap heap freeze term flip key initial firstStable
          (aes_affine_keyed_plan_key freeze term flip pushed key plan) initialAtoms
        exact ih _ smaller (pushed ++ rest) rfl _ final nextStable nextAtoms success

theorem aes_affine_keyed_inputs_heap [DecidableEq AesAffineFrozenKey]
    (heap : Nat → List AesAffinePythonValue) (freeze : AesAffinePythonValue → AesAffineFrozenKey)
    (inputs : List AesAffinePythonValue) (initial final : AesAffineInputsState)
    (stable : ∀ term ∈ inputs, AesAffineStableHeap heap term)
    (initialAtoms : aesAffineHeapAtoms heap freeze initial.2)
    (success : aesAffineKeyedInputs freeze inputs initial = some final) :
    aesAffineHeapAtoms heap freeze final.2 := by
  induction inputs generalizing initial with
  | nil =>
    simp only [aesAffineKeyedInputs, Option.some.injEq] at success
    subst final
    exact initialAtoms
  | cons input rest ih =>
    simp only [aesAffineKeyedInputs] at success
    cases run : aesAffineKeyedRun freeze [input] ((∅,false),initial.2) with
    | none => simp [run] at success
    | some result =>
      simp only [run, bind, Option.bind] at success
      have firstStable : ∀ term ∈ [input], AesAffineStableHeap heap term := by
        intro term member
        have same : term = input := by simpa using member
        subst term
        exact stable input (by simp)
      have next := aes_affine_keyed_run_heap heap freeze [input] ((∅,false),initial.2) result firstStable initialAtoms run
      exact ih _ (fun term member => stable term (by simp [member])) next success

/-- The named actual corrected source constructor fixes its key function;
no caller-provided key or Boolean truth-value callback occurs in this API. -/
def aesAffineSeparatedFullCall [DecidableEq AesAffineFrozenKey]
    (inputs : List AesAffinePythonValue) (masks constants : List Nat)
    (basis : List (Nat × Option Nat)) (inputsIdentity : Nat) (outputIdentity : Nat → Nat) :
    Option (List AesAffinePythonValue) :=
  aesAffineKeyedFullCall aesAffineSeparatedFreeze inputs masks constants basis inputsIdentity outputIdentity

/-- Readback is now a consequence of the successful CORRECTED source loops,
not an extra per-atom equality/stability certificate supplied by the caller. -/
theorem aes_affine_separated_inputs_representatives [DecidableEq AesAffineFrozenKey]
    (heap : Nat → List AesAffinePythonValue) (inputs : List AesAffinePythonValue)
    (final : AesAffineInputsState) (stable : ∀ term ∈ inputs, AesAffineStableHeap heap term)
    (success : aesAffineKeyedInputs aesAffineSeparatedFreeze inputs (([],[]),[]) = some final) :
    (final.2.map Prod.fst).Nodup ∧
      ∀ entry ∈ final.2, entry.1 = aesAffineSeparatedFreeze entry.2 ∧
        AesAffineStableHeap heap entry.2 ∧
        aesAffineSeparatedReadback heap entry.1 = some (aesAffineKeyNormal entry.2) := by
  have unique := (aes_affine_keyed_inputs_atoms aesAffineSeparatedFreeze inputs (([],[]),[]) final (by simp) success).2
  have frame := aes_affine_keyed_inputs_heap heap aesAffineSeparatedFreeze inputs (([],[]),[]) final stable (by simp [aesAffineHeapAtoms]) success
  refine ⟨unique,?_⟩
  intro entry member
  obtain ⟨same,observed⟩ := frame entry member
  exact ⟨same,observed,by rw [same];exact aes_affine_key_readback_complete heap entry.2 observed⟩

/-- Entire symbolic finite constructor output, exact support-bit serialization
and derived key/representative heap observations under the root input frame. -/
theorem aes_affine_separated_full_call_symbolic [DecidableEq AesAffineFrozenKey]
    (heap : Nat → List AesAffinePythonValue) (inputs : List AesAffinePythonValue)
    (masks constants : List Nat) (basis : List (Nat × Option Nat))
    (inputsIdentity : Nat) (outputIdentity : Nat → Nat) (final : AesAffineInputsState)
    (same : masks.length = constants.length) (width : basis.length = masks.length)
    (symbolic : aesAffinePythonBooleanInputs inputs = none)
    (stable : ∀ term ∈ inputs, AesAffineStableHeap heap term)
    (success : aesAffineKeyedInputs aesAffineSeparatedFreeze inputs (([],[]),[]) = some final) :
    let rows := aesAffinePythonFlattenRows final.1.1.length final.1.1 final.1.2 masks constants
    let encoded := aesAffinePythonSerializeRows (final.2.map Prod.fst) rows
    aesAffineSeparatedFullCall inputs masks constants basis inputsIdentity outputIdentity =
      some (aesAffinePythonPackedOutputs encoded.1 encoded.2 basis final.2 inputsIdentity outputIdentity) ∧
    (final.2.map Prod.fst).Nodup ∧
    (∀ row ∈ rows,
      aesAffinePythonPositionMask (final.2.map Prod.fst) row.1 < 2 ^ (final.2.map Prod.fst).length ∧
      (aesAffinePythonPositionDecode (final.2.map Prod.fst)
        (aesAffinePythonPositionMask (final.2.map Prod.fst) row.1)).toFinset = row.1) ∧
    (∀ entry ∈ final.2, entry.1 = aesAffineSeparatedFreeze entry.2 ∧
      AesAffineStableHeap heap entry.2 ∧
      aesAffineSeparatedReadback heap entry.1 = some (aesAffineKeyNormal entry.2)) := by
  have source := aes_affine_keyed_full_call_symbolic aesAffineSeparatedFreeze inputs masks constants
    basis inputsIdentity outputIdentity final same width symbolic success
  have representatives := aes_affine_separated_inputs_representatives heap inputs final stable success
  exact ⟨source.1,source.2.1,source.2.2,representatives.2⟩

theorem aes_affine_separated_full_call_bool [DecidableEq AesAffineFrozenKey]
    (bits : List Bool) (masks constants : List Nat) (basis : List (Nat × Option Nat))
    (inputsIdentity : Nat) (outputIdentity : Nat → Nat) :
    aesAffineSeparatedFullCall (bits.map AesAffinePythonValue.boolean) masks constants basis
      inputsIdentity outputIdentity =
      (aesPythonAffineBoolCall bits masks constants basis).map (List.map AesAffinePythonValue.boolean) := by
  exact aes_affine_keyed_full_call_bool aesAffineSeparatedFreeze bits masks constants basis inputsIdentity outputIdentity

end CryptoQUBO
