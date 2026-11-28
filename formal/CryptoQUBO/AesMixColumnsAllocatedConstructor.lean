module
public import CryptoQUBO.AesMixColumnsListAllocation
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem aes_affine_iterable_allocated (heap : Nat → Option (List AesAffinePythonValue))
    (term : AesAffinePythonValue) (children : List AesAffinePythonValue)
    (stable : AesAffineAllocatedHeap heap term)
    (iterable : aesAffinePythonIterable term = some children) :
    ∀ child ∈ children, AesAffineAllocatedHeap heap child := by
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
    exact AesAffineAllocatedHeap.text _

theorem aes_affine_children_plan_allocated (heap : Nat → Option (List AesAffinePythonValue))
    (term : AesAffinePythonValue) (children pushed : List AesAffinePythonValue)
    (flip : Bool) (key : Option AesAffineFrozenKey)
    (all : ∀ child ∈ children, AesAffineAllocatedHeap heap child)
    (plan : aesAffinePythonChildrenPlan term children = some (flip,pushed,key)) :
    ∀ child ∈ pushed, AesAffineAllocatedHeap heap child := by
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
        have actual := aes_affine_iterable_allocated heap args values (all args (by simp)) he
        intro child member
        exact actual child (List.mem_reverse.mp member)
    · cases plan
      simp
  · cases plan
    simp

theorem aes_affine_pending_plan_allocated (heap : Nat → Option (List AesAffinePythonValue))
    (term : AesAffinePythonValue) (flip : Bool) (pushed : List AesAffinePythonValue)
    (key : Option AesAffineFrozenKey) (stable : AesAffineAllocatedHeap heap term)
    (plan : aesAffinePythonPendingPlan term = some (flip,pushed,key)) :
    ∀ child ∈ pushed, AesAffineAllocatedHeap heap child := by
  cases stable with
  | boolean bit => cases plan; simp
  | integer value => simp [aesAffinePythonPendingPlan] at plan
  | none => simp [aesAffinePythonPendingPlan] at plan
  | text name => cases plan; simp
  | tuple children all => exact aes_affine_children_plan_allocated heap _ children pushed flip key all plan
  | list identity children contents all => exact aes_affine_children_plan_allocated heap _ children pushed flip key all plan

theorem aes_affine_pending_step_allocated [DecidableEq AesAffineFrozenKey]
    (heap : Nat → Option (List AesAffinePythonValue))
    (term : AesAffinePythonValue) (flip : Bool) (key : Option AesAffineFrozenKey)
    (state : AesAffinePendingState) (live : AesAffineAllocatedHeap heap term)
    (initial : ∀ entry ∈ state.2, AesAffineAllocatedHeap heap entry.2) :
    ∀ entry ∈ (aesAffinePendingStep term flip key state).2, AesAffineAllocatedHeap heap entry.2 := by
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
          exact live

/-- Actual work-founded parsing preserves occupied list observations for every
retained representative, including representatives kept after cancellation. -/
theorem aes_affine_keyed_run_allocated [DecidableEq AesAffineFrozenKey]
    (heap : Nat → Option (List AesAffinePythonValue))
    (freeze : AesAffinePythonValue → AesAffineFrozenKey)
    (pending : List AesAffinePythonValue) (initial final : AesAffinePendingState)
    (live : ∀ term ∈ pending, AesAffineAllocatedHeap heap term)
    (initialAtoms : ∀ entry ∈ initial.2, AesAffineAllocatedHeap heap entry.2)
    (success : aesAffineKeyedRun freeze pending initial = some final) :
    ∀ entry ∈ final.2, AesAffineAllocatedHeap heap entry.2 := by
  suffices all : ∀ n pending, aesAffinePendingWork pending = n → ∀ initial final,
      (∀ term ∈ pending, AesAffineAllocatedHeap heap term) →
      (∀ entry ∈ initial.2, AesAffineAllocatedHeap heap entry.2) →
      aesAffineKeyedRun freeze pending initial = some final →
      ∀ entry ∈ final.2, AesAffineAllocatedHeap heap entry.2 by
    exact all _ pending rfl initial final live initialAtoms success
  intro n
  induction n using Nat.strong_induction_on with
  | h n ih =>
    intro pending measured initial final live initialAtoms success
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
        have firstLive := live term (by simp)
        obtain ⟨previous,oldPlan,_⟩ := aes_affine_keyed_plan_frame freeze term flip pushed key plan
        have pushedLive := aes_affine_pending_plan_allocated heap term flip pushed previous firstLive oldPlan
        have nextLive : ∀ child ∈ pushed ++ rest, AesAffineAllocatedHeap heap child := by
          intro child member
          rcases List.mem_append.mp member with pushed | later
          · exact pushedLive child pushed
          · exact live child (by simp [later])
        have nextAtoms := aes_affine_pending_step_allocated heap term flip key initial firstLive initialAtoms
        exact ih _ smaller (pushed ++ rest) rfl _ final nextLive nextAtoms success

theorem aes_affine_keyed_inputs_allocated [DecidableEq AesAffineFrozenKey]
    (heap : Nat → Option (List AesAffinePythonValue))
    (freeze : AesAffinePythonValue → AesAffineFrozenKey)
    (inputs : List AesAffinePythonValue) (initial final : AesAffineInputsState)
    (live : ∀ term ∈ inputs, AesAffineAllocatedHeap heap term)
    (initialAtoms : ∀ entry ∈ initial.2, AesAffineAllocatedHeap heap entry.2)
    (success : aesAffineKeyedInputs freeze inputs initial = some final) :
    ∀ entry ∈ final.2, AesAffineAllocatedHeap heap entry.2 := by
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
      have firstLive : ∀ term ∈ [input], AesAffineAllocatedHeap heap term := by
        intro term member
        have same : term = input := by simpa using member
        subst term
        exact live input (by simp)
      have next := aes_affine_keyed_run_allocated heap freeze [input] ((∅,false),initial.2) result
        firstLive initialAtoms run
      exact ih _ (fun term member => live term (by simp [member])) next success

/-- Every finite allocation trace retains finite occupied support; no global
finite-host capacity or successful host allocator is assumed. -/
theorem aes_affine_list_allocation_trace_finite
    (before after : Nat → Option (List AesAffinePythonValue)) (limit : Nat)
    (finite : ∀ identity contents, before identity = some contents → identity ≤ limit)
    (trace : Relation.ReflTransGen AesAffineListAllocationStep before after) :
    ∃ bound : Nat, limit ≤ bound ∧
      ∀ identity contents, after identity = some contents → identity ≤ bound := by
  induction trace with
  | refl => exact ⟨limit,le_rfl,finite⟩
  | @tail current after prior step ih =>
    obtain ⟨bound,larger,finiteCurrent⟩ := ih
    obtain ⟨fresh,children,empty,live,rfl⟩ := step
    refine ⟨max bound fresh,larger.trans (le_max_left _ _),?_⟩
    intro identity contents hit
    by_cases same : identity = fresh
    · subst identity
      exact le_max_right _ _
    · have old : current identity = some contents := by
        simpa only [Function.update_of_ne same] using hit
      exact (finiteCurrent identity contents old).trans (le_max_left _ _)

/-- BOTH actual corrected constructor branches on allocated typed inputs.
Actual parsing DERIVES allocated representatives;finite occupied support
DERIVES fresh shared-list/marker identities. All output liveness,typing,finite
support and NAME-based affine values follow. Host allocation/initial state,
outer result-container identity and compiler realization remain separate. -/
theorem aes_affine_allocated_full_call [DecidableEq AesAffineFrozenKey]
    (before : Nat → Option (List AesAffinePythonValue)) (limit : Nat)
    (finite : ∀ identity contents, before identity = some contents → identity ≤ limit)
    (inputs : List AesAffinePythonValue) (masks constants : List Nat)
    (basis : List (Nat × Option Nat))
    (typed : ∀ term ∈ inputs, AesAffineTypedFormula term)
    (live : ∀ term ∈ inputs, AesAffineAllocatedHeap before term)
    (same : masks.length = constants.length) (width : basis.length = masks.length) :
    ∃ inputsIdentity : Nat, ∃ outputIdentity : Nat → Nat,
    ∃ outputs : List AesAffinePythonValue,
    ∃ after : Nat → Option (List AesAffinePythonValue), ∃ bound : Nat,
      aesAffineSeparatedFullCall inputs masks constants basis inputsIdentity outputIdentity = some outputs ∧
      Relation.ReflTransGen AesAffineListAllocationStep before after ∧
      (∀ old contents, before old = some contents → after old = some contents) ∧
      limit ≤ bound ∧ (∀ identity contents, after identity = some contents → identity ≤ bound) ∧
      (∀ output ∈ outputs,
        AesAffineAllocatedHeap after output ∧
        AesAffineStableHeap (fun identity => (after identity).getD []) output ∧
        AesAffineTypedFormula output) ∧
      (∀ assignment : String → Bool,
        outputs.map (aesAffineActualFormulaValue assignment) =
          (masks.zip constants).map (fun row =>
            aesPythonAffineBoolRow (inputs.map (aesAffineActualFormulaValue assignment)) row.1 row.2)) := by
  have stable : ∀ term ∈ inputs, AesAffineStableHeap (fun identity => (before identity).getD []) term := by
    intro term member
    exact aes_affine_allocated_heap_stable before term (live term member)
  suffices allocation : ∃ inputsIdentity : Nat, ∃ outputIdentity : Nat → Nat,
      ∃ outputs : List AesAffinePythonValue, ∃ after : Nat → Option (List AesAffinePythonValue),
        aesAffineSeparatedFullCall inputs masks constants basis inputsIdentity outputIdentity = some outputs ∧
        Relation.ReflTransGen AesAffineListAllocationStep before after ∧
        (∀ old contents, before old = some contents → after old = some contents) ∧
        (∀ output ∈ outputs, AesAffineAllocatedHeap after output) by
    obtain ⟨inputsIdentity,outputIdentity,outputs,after,returned,trace,frame,allocated⟩ := allocation
    obtain ⟨bound,larger,finiteAfter⟩ := aes_affine_list_allocation_trace_finite before after limit finite trace
    refine ⟨inputsIdentity,outputIdentity,outputs,after,bound,returned,trace,frame,larger,finiteAfter,?_,?_⟩
    · intro output member
      exact ⟨allocated output member,aes_affine_allocated_heap_stable after output (allocated output member),
        aes_affine_full_call_outputs_typed inputs outputs masks constants basis inputsIdentity outputIdentity
          typed returned output member⟩
    · intro assignment
      obtain ⟨actual,called,values⟩ := aes_affine_typed_full_call_values
        (fun identity => (before identity).getD []) assignment inputs masks constants basis
        inputsIdentity outputIdentity typed stable same width
      have equal : actual = outputs := Option.some.inj (called.symm.trans returned)
      simpa only [equal] using values
  cases detected : aesAffinePythonBooleanInputs inputs with
  | some bits =>
    have booleanSyntax := aes_affine_actual_boolean_inputs inputs bits detected
    let values := (List.range masks.length).map (fun index =>
      aesPythonAffineBoolRow bits (masks.getD index 0) (constants.getD index 0))
    have returned : aesAffineSeparatedFullCall inputs masks constants basis 0 (fun _ => 0) =
        some (values.map AesAffinePythonValue.boolean) := by
      rw [booleanSyntax,aesAffineSeparatedFullCall,aes_affine_keyed_full_call_bool]
      simp only [aesPythonAffineBoolCall,same,width,ne_eq,not_true_eq_false,ite_false,Option.map_some]
      simp only [values,same]
    refine ⟨0,fun _ => 0,values.map AesAffinePythonValue.boolean,before,returned,.refl,
      fun _ _ hit => hit,?_⟩
    intro output member
    obtain ⟨bit,_,rfl⟩ := List.mem_map.mp member
    exact .boolean bit
  | none =>
    obtain ⟨final,run⟩ := aes_affine_keyed_inputs_total aesAffineSeparatedFreeze inputs
      (fun term member => aes_affine_typed_pending_domain term (typed term member)) (([],[]),[])
    have representatives := aes_affine_keyed_inputs_allocated before aesAffineSeparatedFreeze inputs
      (([],[]),[]) final live (by simp) run
    have typedRepresentatives := aes_affine_keyed_inputs_typed aesAffineSeparatedFreeze inputs
      (([],[]),[]) final typed (by simp) run
    let rows := aesAffinePythonFlattenRows final.1.1.length final.1.1 final.1.2 masks constants
    let encoded := aesAffinePythonSerializeRows (final.2.map Prod.fst) rows
    have encodedSame : encoded.1.length = encoded.2.length := by
      simp only [encoded,aesAffinePythonSerializeRows,List.length_map]
    have encodedWidth : basis.length = encoded.1.length := by
      simpa only [encoded,aesAffinePythonSerializeRows,List.length_map,rows,
        aesAffinePythonFlattenRows,List.length_zip,same,Nat.min_self] using width
    obtain ⟨inputsIdentity,outputIdentity,after,_,_,_,trace,frame,_,allocated,_⟩ :=
      aes_affine_finite_heap_packed_allocation before limit finite encoded.1 encoded.2 basis final.2
        encodedSame encodedWidth representatives typedRepresentatives
    have shape := aes_affine_keyed_full_call_symbolic aesAffineSeparatedFreeze inputs masks constants basis
      inputsIdentity outputIdentity final same width detected run
    refine ⟨inputsIdentity,outputIdentity,
      aesAffinePythonPackedOutputs encoded.1 encoded.2 basis final.2 inputsIdentity outputIdentity,
      after,?_,trace,frame,?_⟩
    · exact shape.1
    · intro output member
      exact (allocated output member).1

end CryptoQUBO

