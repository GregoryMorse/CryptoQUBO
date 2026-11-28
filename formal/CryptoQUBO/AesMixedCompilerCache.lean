module
public import CryptoQUBO.CurrentWffMixedSourceMachine
public import CryptoQUBO.AesMixColumnsCompilerMarkerStep
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- One cache namespace and one allocation/registration state for all existing
scalar/logical/fallback events and complete affine packet keys. -/
def AesMixedCompilerKey := Sum CurrentWffMixedKey AesAffineCompilerKey
attribute [reducible] AesMixedCompilerKey

def aesMixedCompilerKeyDecidableEq : DecidableEq AesMixedCompilerKey :=
  @instDecidableEqSum CurrentWffMixedKey AesAffineCompilerKey
    currentWffMixedKeyDecidableEq aesAffineCompilerKeyDecidableEq

def AesMixedCompilerInput := Sum CurrentWffMixedInput AesAffineCompilerKey
attribute [reducible] AesMixedCompilerInput

def aesMixedCompilerRecipe : CurrentWffCacheRecipe AesMixedCompilerKey :=
  ((fun key => match key with
    | .inl old => currentWffMixedRecipe.1 old
    | .inr affine => aesAffineCompilerCacheRecipe.1 affine),
   (fun key => match key with
    | .inl old => currentWffMixedRecipe.2.1 old
    | .inr affine => aesAffineCompilerCacheRecipe.2.1 affine),
   (fun assignment key => match key with
    | .inl old => currentWffMixedRecipe.2.2 assignment old
    | .inr affine => aesAffineCompilerCacheRecipe.2.2 assignment affine))

def aesMixedCompilerDeps : AesMixedCompilerKey → Finset String
  | .inl old => currentWffMixedDeps old
  | .inr affine => affine.2.2.2.toFinset

def aesMixedCompilerEvent : AesMixedCompilerInput → CurrentWffRegisteredCacheEvent AesMixedCompilerKey
  | .inl old => let event := currentWffMixedEvent old; (.inl event.1,event.2)
  | .inr affine => (.inr affine,affine.2.2.2)

theorem aes_mixed_compiler_recipe_local : CurrentWffCacheRecipeLocal aesMixedCompilerRecipe := by
  constructor
  · intro assignment key
    cases key with
    | inl old => exact current_wff_mixed_recipe_local.1 assignment old
    | inr affine => exact aes_affine_compiler_cache_recipe_local.1 assignment affine
  · intro key assignment extended frame
    cases key with
    | inl old => exact current_wff_mixed_recipe_local.2 old assignment extended frame
    | inr affine => exact aes_affine_compiler_cache_recipe_local.2 affine assignment extended frame

theorem aes_mixed_compiler_deps_scope (key : AesMixedCompilerKey) :
    aesMixedCompilerDeps key ⊆ aesMixedCompilerRecipe.1 key := by
  cases key with
  | inl old => exact current_wff_mixed_deps_scope old
  | inr affine => exact Finset.Subset.refl _

theorem aes_mixed_compiler_event_faithful (input : AesMixedCompilerInput) :
    (aesMixedCompilerEvent input).2.toFinset = aesMixedCompilerDeps (aesMixedCompilerEvent input).1 := by
  cases input with
  | inl old => exact current_wff_mixed_event_faithful old
  | inr affine => rfl

/-- Arbitrary interleavings use the existing registered cache run. Availability
is the ordinary operational obligation, not an assumed truth provider. -/
theorem aes_mixed_compiler_run_invariant [DecidableEq AesMixedCompilerKey]
    (reserved : Finset String) (inputs : List AesMixedCompilerInput)
    (ready : CurrentWffRegisteredCacheReady aesMixedCompilerRecipe
      (currentWffRegisteredCacheInitial reserved) (inputs.map aesMixedCompilerEvent)) :
    let result := currentWffRegisteredCacheRun aesMixedCompilerRecipe
      (currentWffRegisteredCacheInitial reserved) (inputs.map aesMixedCompilerEvent)
    CurrentWffRegisteredCacheInvariant aesMixedCompilerRecipe aesMixedCompilerDeps result.2 ∧
      ∀ outputs ∈ result.1, ∀ wire ∈ outputs, wire ∈ result.2.2.1 := by
  have result := current_wff_registered_cache_run_invariant aesMixedCompilerRecipe
    aesMixedCompilerDeps aes_mixed_compiler_deps_scope
    (currentWffRegisteredCacheInitial reserved) (inputs.map aesMixedCompilerEvent)
    (current_wff_registered_cache_initial _ _ _) ?_ ready
  · exact ⟨result.1,result.2.2⟩
  · intro event member
    obtain ⟨input,_,rfl⟩ := List.mem_map.mp member
    exact aes_mixed_compiler_event_faithful input

/-- ONE valuation for the entire interleaved log, including cache hits and the
shared fresh-name cursor. No separate per-family valuation is combined. -/
theorem aes_mixed_compiler_run_joint_values [DecidableEq AesMixedCompilerKey]
    (reserved : Finset String) (inputs : List AesMixedCompilerInput)
    (ready : CurrentWffRegisteredCacheReady aesMixedCompilerRecipe
      (currentWffRegisteredCacheInitial reserved) (inputs.map aesMixedCompilerEvent))
    (assignment : String → Bool) :
    let events := inputs.map aesMixedCompilerEvent
    let result := currentWffRegisteredCacheRun aesMixedCompilerRecipe
      (currentWffRegisteredCacheInitial reserved) events
    ∃ extended : String → Bool,
      (∀ wire ∈ reserved, extended wire = assignment wire) ∧
      CurrentWffBlockCacheSatisfied aesMixedCompilerRecipe extended result.2.1 ∧
      List.Forall₂ (fun outputs request => outputs.map extended =
        aesMixedCompilerRecipe.2.2 extended request.2) result.1
        (currentWffRegisteredCacheRequests aesMixedCompilerRecipe
          (currentWffRegisteredCacheInitial reserved) events) ∧
      ∀ key outputs, result.2.1.2.1 key = some outputs →
        outputs.map extended = aesMixedCompilerRecipe.2.2 extended key :=
  current_wff_registered_cache_empty_joint_witness aesMixedCompilerRecipe
    aes_mixed_compiler_recipe_local reserved (inputs.map aesMixedCompilerEvent) ready assignment

/-- Cross-family insertion preserves every old mixed cache entry, including
its whole output tuple. The same registration state and allocation cursor are
used; no standalone affine state is spliced in. -/
theorem aes_mixed_compiler_affine_cache_frame [DecidableEq AesMixedCompilerKey]
    (key : AesAffineCompilerKey) (old : CurrentWffMixedKey)
    (state : CurrentWffRegisteredCacheState AesMixedCompilerKey) :
    (currentWffRegisteredCacheStep aesMixedCompilerRecipe (.inr key,key.2.2.2) state).2.1.2.1
        (.inl old) = state.1.2.1 (.inl old) := by
  rw [(current_wff_registered_cache_step_projection aesMixedCompilerRecipe
    (.inr key,key.2.2.2) state).2]
  cases hit : state.1.2.1 (.inr key) <;> simp [currentWffBlockCacheStep,hit]

/-- Actual computed affine rows retain their packed semantics when allocated
in the shared mixed cache, under the ordinary child semantic invariant. -/
theorem aes_mixed_compiler_affine_joint_values [DecidableEq AesMixedCompilerKey]
    (masks constants : List Nat) (basis : List (Nat × Option Nat))
    (atoms : List (AesAffineFrozenKey × AesAffinePythonValue))
    (inputsIdentity : Nat) (outputIdentity : Nat → Nat) (inputs : List String)
    (state : CurrentWffRegisteredCacheState AesMixedCompilerKey)
    (same : masks.length = constants.length) (width : basis.length = masks.length)
    (invariant : CurrentWffRegisteredCacheInvariant aesMixedCompilerRecipe aesMixedCompilerDeps state)
    (available : inputs.toFinset ⊆ state.1.2.2.2)
    (assignment : String → Bool)
    (satisfied : CurrentWffBlockCacheSatisfied aesMixedCompilerRecipe assignment state.1)
    (typed : ∀ entry ∈ atoms, AesAffineTypedFormula entry.2)
    (children : inputs.map assignment = atoms.map
      (fun entry => aesAffineActualFormulaValue assignment entry.2)) :
    let key : AesMixedCompilerKey := .inr (masks,constants,basis,inputs)
    let result := currentWffRegisteredCacheStep aesMixedCompilerRecipe (key,inputs) state
    ∃ extended : String → Bool,
      (∀ wire ∈ state.1.2.2.2, extended wire = assignment wire) ∧
      CurrentWffBlockCacheSatisfied aesMixedCompilerRecipe extended result.2.1 ∧
      result.1.map extended = (aesAffinePythonPackedOutputs masks constants basis atoms
        inputsIdentity outputIdentity).map (aesAffineActualFormulaValue assignment) := by
  let affine : AesAffineCompilerKey := (masks,constants,basis,inputs)
  let key : AesMixedCompilerKey := .inr affine
  let event : CurrentWffRegisteredCacheEvent AesMixedCompilerKey := (key,inputs)
  have projection := current_wff_registered_cache_step_projection aesMixedCompilerRecipe event state
  obtain ⟨extended,hs,frame,values⟩ := current_wff_block_cache_step_extension
    aesMixedCompilerRecipe aes_mixed_compiler_recipe_local
    (currentWffRegisteredCacheGuard state event) key state.1 invariant.1 available assignment satisfied
  have keyframe := aes_affine_compiler_cache_recipe_local.2 affine extended assignment
    (fun wire member => frame wire (available member))
  refine ⟨extended,frame,?_,?_⟩
  · rw [projection.2]; exact hs
  · rw [projection.1,values]
    change aesAffineCompilerCacheRecipe.2.2 extended affine = _
    rw [keyframe]
    exact aes_affine_compiler_cache_recipe_actual_packets assignment masks constants basis atoms
      inputsIdentity outputIdentity inputs same width typed children

end CryptoQUBO
