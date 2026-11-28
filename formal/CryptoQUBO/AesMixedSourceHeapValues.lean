module
public import CryptoQUBO.AesMixedSourceGroup
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- The current source names denote the actual immutable raw Python values.
The raw interpretation uses the original assignment; the current assignment
may extend it with compiler output names. No Boolean atom provider occurs. -/
def AesMixedSourceHeapValues {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (raw : Fin N → AesAffinePythonValue)
    (assignment current : String → Bool) (state : AesMixedSourceState N) : Prop :=
  ∀ node wire, currentWffReadHeap original state.2.2.2.1 node = .variable wire →
    current wire = aesAffineActualFormulaValue assignment (raw node)

theorem aes_mixed_source_heap_values_initial {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (raw : Fin N → AesAffinePythonValue)
    (identities : Fin N → Nat) (node : Fin N) (reserved : Finset String)
    (names : ∀ id wire, original id = .variable wire → raw id = .list (identities id) [.text wire])
    (assignment : String → Bool) :
    AesMixedSourceHeapValues original raw assignment assignment (aesMixedSourceInitial node reserved) := by
  intro id wire read
  have shape : original id = .variable wire := read
  rw [names id wire shape]
  unfold aesAffineActualFormulaValue
  cases measured : aesAffinePythonWork (.list (identities id) [.text wire]) with
  | zero => have positive := aes_affine_work_positive (.list (identities id) [.text wire]); omega
  | succ fuel => rw [aes_affine_wff_value_named]; rfl

/-- Actual ordered child reads and raw-value data correspondence derive the
ordinary child semantic invariant. Cached roots and literal leaves are uniform. -/
theorem aes_mixed_source_heap_child_values {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (raw : Fin N → AesAffinePythonValue)
    (assignment current : String → Bool) (before : AesMixedSourceState N)
    (meaning : AesMixedSourceHeapValues original raw assignment current before)
    (children : List (Fin N)) (wires : List String)
    (atoms : List (AesAffineFrozenKey × AesAffinePythonValue))
    (reads : List.Forall₂ (fun node wire =>
      currentWffReadHeap original before.2.2.2.1 node = .variable wire) children wires)
    (binding : List.Forall₂ (fun node entry => raw node = entry.2) children atoms) :
    wires.map current = atoms.map (fun entry => aesAffineActualFormulaValue assignment entry.2) := by
  induction reads generalizing atoms with
  | nil => cases binding; rfl
  | @cons node wire nodes wires read reads ih =>
    cases binding with
    | cons equal bindings =>
      simp only [List.map_cons]
      exact congrArg₂ List.cons ((meaning node wire read).trans (congrArg
        (aesAffineActualFormulaValue assignment) equal)) (ih _ bindings)

/-- Complete local caller plus one whole-cache valuation, not a separate
valuation for each selected output. The raw child invariant is preserved for
EVERY current heap name after the actual owner is cleared. All packet fields,
widths, ordered inputs, aliases, repeated children and zero arity are retained. -/
theorem aes_mixed_source_affine_group_heap_values [DecidableEq AesMixedCompilerKey] {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (raw : Fin N → AesAffinePythonValue)
    (assignment current : String → Bool) (before : AesMixedSourceState N)
    (owner : Fin N) (index : Nat) (masks constants : List Nat)
    (basis : List (Nat × Option Nat)) (children : List (Fin N))
    (wires : List String) (rest : List (CurrentWffTokenTask N))
    (atoms : List (AesAffineFrozenKey × AesAffinePythonValue))
    (inputsIdentity : Nat) (outputIdentity : Nat → Nat)
    (tasks : before.1 = .expression owner::rest) (held : before.2.1 = none)
    (read : currentWffReadHeap original before.2.2.2.1 owner =
      .marker 23 index (aesAffineCompilerPayloadCode (masks,constants,basis)) children)
    (reads : List.Forall₂ (fun node wire =>
      currentWffReadHeap original before.2.2.2.1 node = .variable wire) children wires)
    (binding : List.Forall₂ (fun node entry => raw node = entry.2) children atoms)
    (packet : (aesAffinePythonPackedOutputs masks constants basis atoms inputsIdentity outputIdentity)[index]? = some (raw owner))
    (typed : ∀ entry ∈ atoms, AesAffineTypedFormula entry.2)
    (same : masks.length = constants.length) (basisWidth : basis.length = masks.length)
    (bound : index < masks.length)
    (invariant : CurrentWffRegisteredCacheInvariant aesMixedCompilerRecipe aesMixedCompilerDeps before.2.2.2.2.1)
    (available : AesMixedSourceAvailable original before)
    (satisfied : CurrentWffBlockCacheSatisfied aesMixedCompilerRecipe current before.2.2.2.2.1.1)
    (meaning : AesMixedSourceHeapValues original raw assignment current before) :
    let input : AesMixedCompilerInput := .inr (masks,constants,basis,wires)
    let result := currentWffRegisteredCacheStep aesMixedCompilerRecipe (aesMixedCompilerEvent input) before.2.2.2.2.1
    ∃ selected : String, result.1[index]? = some selected ∧
      let after : AesMixedSourceState N :=
        (rest,some (.variable selected),before.2.2.1,
          Function.update before.2.2.2.1 owner (some selected),result.2,before.2.2.2.2.2++[input])
      AesMixedSourceRun original (4+2*children.length) before after ∧
      AesMixedSourceAvailable original after ∧
      CurrentWffRegisteredCacheInvariant aesMixedCompilerRecipe aesMixedCompilerDeps after.2.2.2.2.1 ∧
      ∃ extended : String → Bool,
        (∀ wire ∈ before.2.2.2.2.1.1.2.2.2, extended wire = current wire) ∧
        CurrentWffBlockCacheSatisfied aesMixedCompilerRecipe extended after.2.2.2.2.1.1 ∧
        AesMixedSourceHeapValues original raw assignment extended after ∧
        result.1.map extended = (aesAffinePythonPackedOutputs masks constants basis atoms
          inputsIdentity outputIdentity).map (aesAffineActualFormulaValue assignment) ∧
        extended selected = aesAffineActualFormulaValue assignment (raw owner) := by
  let input : AesMixedCompilerInput := .inr (masks,constants,basis,wires)
  let result := currentWffRegisteredCacheStep aesMixedCompilerRecipe (aesMixedCompilerEvent input) before.2.2.2.2.1
  have group := aes_mixed_source_affine_group original before owner index masks constants basis children wires rest
    tasks held read reads same basisWidth bound invariant available
  obtain ⟨selected,selection,run⟩ := group.2.2.2.2.2
  change result.1[index]? = some selected at selection
  let after : AesMixedSourceState N :=
    (rest,some (.variable selected),before.2.2.1,Function.update before.2.2.2.1 owner (some selected),
      result.2,before.2.2.2.2.2++[input])
  have ready : wires.toFinset ⊆ before.2.2.2.2.1.1.2.2.2 := by
    intro wire member
    have all : ∀ (nodes : List (Fin N)) (names : List String),
        List.Forall₂ (fun node name => currentWffReadHeap original before.2.2.2.1 node = .variable name) nodes names →
        ∀ name ∈ names, name ∈ before.2.2.2.2.1.1.2.2.2 := by
      intro nodes names relation
      induction relation with
      | nil => simp
      | @cons node head nodes tail reading readings ih =>
        intro output member
        rcases List.mem_cons.mp member with equal | later
        · subst output
          exact aes_mixed_source_read_variable_available original before available node head reading
        · exact ih output later
    exact all children wires reads wire (List.mem_toFinset.mp member)
  have childrenMeaning := aes_mixed_source_heap_child_values original raw assignment current before
    meaning children wires atoms reads binding
  -- The existing theorem computes the entire packet under the same raw assignment.
  -- Its assignment argument must be current for cache extension, so translate the
  -- raw packet values via the exact equal child-value list, not a callback.
  obtain ⟨extended,hs,frame,values⟩ := current_wff_block_cache_step_extension aesMixedCompilerRecipe
    aes_mixed_compiler_recipe_local (currentWffRegisteredCacheGuard before.2.2.2.2.1 (aesMixedCompilerEvent input))
    (aesMixedCompilerEvent input).1 before.2.2.2.2.1.1 invariant.1 ready current satisfied
  have projection := current_wff_registered_cache_step_projection aesMixedCompilerRecipe
    (aesMixedCompilerEvent input) before.2.2.2.2.1
  have inputFrame : wires.map extended = wires.map current := by
    apply List.map_congr_left
    intro wire member
    exact frame wire (ready (List.mem_toFinset.mpr member))
  have actualValues : result.1.map extended = (aesAffinePythonPackedOutputs masks constants basis atoms
      inputsIdentity outputIdentity).map (aesAffineActualFormulaValue assignment) := by
    rw [projection.1,values]
    change aesAffineCompilerCacheRecipe.2.2 extended (masks,constants,basis,wires) = _
    rw [aes_affine_actual_packed_output_values assignment masks constants basis atoms
      inputsIdentity outputIdentity same basisWidth typed]
    simp only [aesAffineCompilerCacheRecipe,inputFrame,childrenMeaning]
  have selectedValue : extended selected = aesAffineActualFormulaValue assignment (raw owner) := by
    have observed := congrArg (fun values : List Bool => values[index]?) actualValues
    simpa only [List.getElem?_map,selection,packet,Option.map_some,Option.some.injEq] using observed
  have afterAvailable := aes_mixed_source_run_available original (4+2*children.length) before after run available invariant
  refine ⟨selected,selection,run,afterAvailable.1,afterAvailable.2.1,extended,frame,?_,?_,actualValues,selectedValue⟩
  · rw [projection.2]
    exact hs
  · intro node wire reading
    by_cases equal : node = owner
    · subst node
      have wireEqual : selected = wire := by
        simpa only [after,currentWffReadHeap,Function.update_self,CurrentWffHeapShape.variable.injEq] using reading
      exact wireEqual ▸ selectedValue
    · have prior : currentWffReadHeap original before.2.2.2.1 node = .variable wire := by
        simpa only [after,currentWffReadHeap,Function.update_of_ne equal] using reading
      exact (frame wire (aes_mixed_source_read_variable_available original before available node wire prior)).trans
        (meaning node wire prior)

/-- At the real empty-cache entry the semantic and cache invariants are derived
from the named raw data. No cache truth certificate or child value provider is
supplied. The general theorem above also accepts previously compiled children. -/
theorem aes_mixed_source_initial_affine_heap_values [DecidableEq AesMixedCompilerKey] {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (raw : Fin N → AesAffinePythonValue)
    (identities : Fin N → Nat) (assignment : String → Bool) (reserved : Finset String)
    (owner : Fin N) (index : Nat) (masks constants : List Nat)
    (basis : List (Nat × Option Nat)) (children : List (Fin N)) (wires : List String)
    (atoms : List (AesAffineFrozenKey × AesAffinePythonValue))
    (inputsIdentity : Nat) (outputIdentity : Nat → Nat)
    (names : ∀ id wire, original id = .variable wire → raw id = .list (identities id) [.text wire])
    (covered : ∀ id wire, original id = .variable wire → wire ∈ reserved)
    (read : original owner = .marker 23 index (aesAffineCompilerPayloadCode (masks,constants,basis)) children)
    (reads : List.Forall₂ (fun node wire => original node = .variable wire) children wires)
    (binding : List.Forall₂ (fun node entry => raw node = entry.2) children atoms)
    (packet : (aesAffinePythonPackedOutputs masks constants basis atoms inputsIdentity outputIdentity)[index]? = some (raw owner))
    (typed : ∀ entry ∈ atoms, AesAffineTypedFormula entry.2)
    (same : masks.length = constants.length) (basisWidth : basis.length = masks.length)
    (bound : index < masks.length) :
    let before := aesMixedSourceInitial owner reserved
    let input : AesMixedCompilerInput := .inr (masks,constants,basis,wires)
    let result := currentWffRegisteredCacheStep aesMixedCompilerRecipe (aesMixedCompilerEvent input) before.2.2.2.2.1
    ∃ selected : String, result.1[index]? = some selected ∧
      let after : AesMixedSourceState N :=
        ([],some (.variable selected),[],Function.update (fun _ => none) owner (some selected),
          result.2,[input])
      AesMixedSourceRun original (4+2*children.length) before after ∧
      AesMixedSourceAvailable original after ∧
      CurrentWffRegisteredCacheInvariant aesMixedCompilerRecipe aesMixedCompilerDeps after.2.2.2.2.1 ∧
      ∃ extended : String → Bool,
        (∀ wire ∈ reserved, extended wire = assignment wire) ∧
        CurrentWffBlockCacheSatisfied aesMixedCompilerRecipe extended after.2.2.2.2.1.1 ∧
        AesMixedSourceHeapValues original raw assignment extended after ∧
        result.1.map extended = (aesAffinePythonPackedOutputs masks constants basis atoms
          inputsIdentity outputIdentity).map (aesAffineActualFormulaValue assignment) ∧
        extended selected = aesAffineActualFormulaValue assignment (raw owner) := by
  have satisfied : CurrentWffBlockCacheSatisfied aesMixedCompilerRecipe assignment
      (currentWffRegisteredCacheInitial reserved).1 := by
    intro outputs key member
    simp only [currentWffRegisteredCacheInitial,currentWffBlockCacheInitial,List.not_mem_nil] at member
  exact aes_mixed_source_affine_group_heap_values original raw assignment assignment
    (aesMixedSourceInitial owner reserved) owner index masks constants basis children wires [] atoms
    inputsIdentity outputIdentity rfl rfl read reads binding packet typed same basisWidth bound
    (current_wff_registered_cache_initial aesMixedCompilerRecipe aesMixedCompilerDeps reserved)
    (aes_mixed_source_initial_available original owner reserved covered) satisfied
    (aes_mixed_source_heap_values_initial original raw identities owner reserved names assignment)

end CryptoQUBO
