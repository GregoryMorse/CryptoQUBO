module
public import CryptoQUBO.AesMixColumnsCompilerCacheKey
public import CryptoQUBO.CurrentWffBlockCache
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- A total mathematical recipe. Actual packet correspondence below retains
both source width guards; the default values do not accept malformed packets. -/
def aesAffineCompilerCacheRecipe : CurrentWffCacheRecipe AesAffineCompilerKey :=
  ((fun key => key.2.2.2.toFinset),(fun key => key.1.length),
    fun assignment key => (List.range key.1.length).map (fun index =>
      aesPythonAffineBoolRow (key.2.2.2.map assignment)
        (key.1.getD index 0) (key.2.1.getD index 0)))

theorem aes_affine_compiler_cache_recipe_local :
    CurrentWffCacheRecipeLocal aesAffineCompilerCacheRecipe := by
  constructor
  · intro assignment key
    simp [aesAffineCompilerCacheRecipe]
  · intro key assignment extended agree
    have same : key.2.2.2.map assignment = key.2.2.2.map extended := by
      apply List.map_congr_left
      intro wire member
      exact agree wire (List.mem_toFinset.mpr member)
    simp only [aesAffineCompilerCacheRecipe,same]

/-- Child-wire semantics is the ordinary input invariant,not an atom callback.
All output values follow from the actual packed marker evaluator. -/
theorem aes_affine_compiler_cache_recipe_actual_packets
    (assignment : String → Bool) (masks constants : List Nat)
    (basis : List (Nat × Option Nat)) (atoms : List (AesAffineFrozenKey × AesAffinePythonValue))
    (inputsIdentity : Nat) (outputIdentity : Nat → Nat) (compiledInputs : List String)
    (same : masks.length = constants.length) (width : basis.length = masks.length)
    (typed : ∀ entry ∈ atoms, AesAffineTypedFormula entry.2)
    (children : compiledInputs.map assignment =
      atoms.map (fun entry => aesAffineActualFormulaValue assignment entry.2)) :
    aesAffineCompilerCacheRecipe.2.2 assignment (masks,constants,basis,compiledInputs) =
      (aesAffinePythonPackedOutputs masks constants basis atoms inputsIdentity outputIdentity).map
        (aesAffineActualFormulaValue assignment) := by
  rw [aes_affine_actual_packed_output_values assignment masks constants basis atoms
    inputsIdentity outputIdentity same width typed]
  simpa only [aesAffineCompilerCacheRecipe] using congrArg
    (fun bits => (List.range masks.length).map (fun index =>
      aesPythonAffineBoolRow bits (masks.getD index 0) (constants.getD index 0))) children

/-- The existing dynamic cache theorem supplies ONE valuation for arbitrary
interleaved affine groups from the empty cache. Ready is name availability only;
no successful cache trace or output-value certificate is supplied. -/
theorem aes_affine_compiler_cache_joint_witness [DecidableEq AesAffineCompilerKey]
    (reserved : Finset String) (requests : List (Finset String × AesAffineCompilerKey))
    (ready : CurrentWffBlockCacheReady aesAffineCompilerCacheRecipe
      (currentWffBlockCacheInitial reserved) requests) (assignment : String → Bool) :
    let result := currentWffBlockCacheRun aesAffineCompilerCacheRecipe
      (currentWffBlockCacheInitial reserved) requests
    ∃ extended : String → Bool,
      (∀ wire ∈ reserved, extended wire = assignment wire) ∧
      CurrentWffBlockCacheSatisfied aesAffineCompilerCacheRecipe extended result.2 ∧
      List.Forall₂ (fun outputs request => outputs.map extended =
        aesAffineCompilerCacheRecipe.2.2 extended request.2) result.1 requests ∧
      ∀ key outputs, result.2.2.1 key = some outputs →
        outputs.map extended = aesAffineCompilerCacheRecipe.2.2 extended key := by
  exact current_wff_block_cache_empty_joint_witness aesAffineCompilerCacheRecipe
    aes_affine_compiler_cache_recipe_local reserved requests ready assignment

/-- Repeated selected outputs of one packed group need no supplied sequence of
availability certificates. Availability of its ordered input names suffices. -/
theorem aes_affine_compiler_cache_repeated_ready [DecidableEq AesAffineCompilerKey]
    (keys : Finset String) (key : AesAffineCompilerKey)
    (state : CurrentWffBlockCacheState AesAffineCompilerKey)
    (invariant : CurrentWffBlockCacheInvariant aesAffineCompilerCacheRecipe state)
    (available : key.2.2.2.toFinset ⊆ state.2.2.2) (count : Nat) :
    CurrentWffBlockCacheReady aesAffineCompilerCacheRecipe state
      (List.replicate count (keys,key)) := by
  induction count generalizing state with
  | zero => trivial
  | succ count ih =>
    have step := current_wff_block_cache_step_invariant aesAffineCompilerCacheRecipe
      keys key state invariant available
    exact ⟨available,ih _ step.1 (available.trans step.2.2.2)⟩

/-- All selections of one actual packet group share one fresh-block valuation.
Original/previously available input names retain their assigned values. -/
theorem aes_affine_compiler_cache_repeated_joint_witness [DecidableEq AesAffineCompilerKey]
    (keys reserved : Finset String) (key : AesAffineCompilerKey)
    (available : key.2.2.2.toFinset ⊆ reserved) (count : Nat) (assignment : String → Bool) :
    let requests := List.replicate count (keys,key)
    let result := currentWffBlockCacheRun aesAffineCompilerCacheRecipe
      (currentWffBlockCacheInitial reserved) requests
    ∃ extended : String → Bool,
      (∀ wire ∈ reserved, extended wire = assignment wire) ∧
      List.Forall₂ (fun outputs request => outputs.map extended =
        aesAffineCompilerCacheRecipe.2.2 extended request.2) result.1 requests ∧
      ∀ outputs, result.2.2.1 key = some outputs →
        outputs.map extended = aesAffineCompilerCacheRecipe.2.2 assignment key := by
  have initial := current_wff_block_cache_initial aesAffineCompilerCacheRecipe reserved assignment
  have ready := aes_affine_compiler_cache_repeated_ready keys key
    (currentWffBlockCacheInitial reserved) initial.1 available count
  obtain ⟨extended,frame,_,outputs,cache⟩ := aes_affine_compiler_cache_joint_witness
    reserved (List.replicate count (keys,key)) ready assignment
  have values : aesAffineCompilerCacheRecipe.2.2 extended key =
      aesAffineCompilerCacheRecipe.2.2 assignment key :=
    aes_affine_compiler_cache_recipe_local.2 key extended assignment
      (fun wire member => frame wire (available member))
  refine ⟨extended,frame,outputs,?_⟩
  intro wires hit
  exact (cache key wires hit).trans values

end CryptoQUBO
