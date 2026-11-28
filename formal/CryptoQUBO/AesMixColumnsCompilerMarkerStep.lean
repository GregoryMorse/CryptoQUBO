module
public import CryptoQUBO.AesMixColumnsCompilerCacheValues
public import CryptoQUBO.CurrentWffRegisteredCache
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
/-- Decidable equality of the complete numerical/data key. -/
def aesAffineCompilerKeyDecidableEq : DecidableEq AesAffineCompilerKey :=
  @instDecidableEqProd (List Nat) (List Nat × List (Nat × Option Nat) × List String)
    inferInstance (@instDecidableEqProd (List Nat) (List (Nat × Option Nat) × List String)
      inferInstance (@instDecidableEqProd (List (Nat × Option Nat)) (List String)
        inferInstance inferInstance))


/-- The affine MARKEROP closing phase, after the generator has produced its
children. The stack is reversed. Both source width checks, the opening token,
zero arity, ordered dependency registration and selected-index failure remain. -/
def aesAffineCompilerMarkerStackStep {N : Nat} [DecidableEq AesAffineCompilerKey]
    (masks constants : List Nat) (basis : List (Nat × Option Nat))
    (selected arity : Nat) (stack : List (CurrentWffToken N))
    (state : CurrentWffRegisteredCacheState AesAffineCompilerKey) :
    Option (String × List (CurrentWffToken N) × CurrentWffRegisteredCacheState AesAffineCompilerKey) := do
  let inputs ← currentWffStackPop arity stack
  match inputs.2 with
  | .leftParen::rest =>
    if masks.length ≠ constants.length ∨ masks.length ≠ basis.length then none else do
      let key : AesAffineCompilerKey := (masks,constants,basis,inputs.1)
      let result := currentWffRegisteredCacheStep aesAffineCompilerCacheRecipe (key,inputs.1) state
      let wire ← result.1[selected]?
      pure (wire,rest,result.2)
  | _ => none

theorem aes_affine_compiler_marker_stack_equation {N : Nat} [DecidableEq AesAffineCompilerKey]
    (masks constants : List Nat) (basis : List (Nat × Option Nat))
    (selected : Nat) (inputs : List String) (rest : List (CurrentWffToken N))
    (state : CurrentWffRegisteredCacheState AesAffineCompilerKey)
    (same : masks.length = constants.length) (width : basis.length = masks.length) :
    aesAffineCompilerMarkerStackStep masks constants basis selected inputs.length
      (inputs.reverse.map .variable ++ .leftParen::rest) state =
      let result := currentWffRegisteredCacheStep aesAffineCompilerCacheRecipe
        ((masks,constants,basis,inputs),inputs) state
      result.1[selected]?.map (fun wire => (wire,rest,result.2)) := by
  simp only [aesAffineCompilerMarkerStackStep,current_wff_stack_pop_values]
  simp only [same,width,ne_self_iff_false,false_or,↓reduceIte]
  simp only [bind,Option.bind_some]
  cases (currentWffRegisteredCacheStep aesAffineCompilerCacheRecipe
    ((masks,constants,basis,inputs),inputs) state).1[selected]? <;> rfl

/-- No output-name provider or successful source trace is assumed. Available
child names plus the ordinary cache invariant derive a selected registered
wire, the exact entire-block cache entry and preservation of old availability. -/
theorem aes_affine_compiler_marker_stack_total {N : Nat} [DecidableEq AesAffineCompilerKey]
    (masks constants : List Nat) (basis : List (Nat × Option Nat))
    (selected : Nat) (inputs : List String) (rest : List (CurrentWffToken N))
    (state : CurrentWffRegisteredCacheState AesAffineCompilerKey)
    (same : masks.length = constants.length) (width : basis.length = masks.length)
    (bound : selected < masks.length)
    (invariant : CurrentWffRegisteredCacheInvariant aesAffineCompilerCacheRecipe
      (fun key => key.2.2.2.toFinset) state)
    (available : inputs.toFinset ⊆ state.1.2.2.2) :
    let key : AesAffineCompilerKey := (masks,constants,basis,inputs)
    let result := currentWffRegisteredCacheStep aesAffineCompilerCacheRecipe (key,inputs) state
    ∃ wire,
      aesAffineCompilerMarkerStackStep masks constants basis selected inputs.length
        (inputs.reverse.map .variable ++ .leftParen::rest) state = some (wire,rest,result.2) ∧
      result.1[selected]? = some wire ∧ result.1.length = masks.length ∧
      CurrentWffRegisteredCacheInvariant aesAffineCompilerCacheRecipe
        (fun key => key.2.2.2.toFinset) result.2 ∧
      wire ∈ result.2.2.1 ∧ state.1.2.2.2 ⊆ result.2.1.2.2.2 ∧
      (∀ old ∈ state.2.1, old ∈ result.2.2.1) ∧
      (∀ child ∈ inputs, child ∈ result.2.2.1) ∧
      result.2.1.2.1 key = some result.1 := by
  let key : AesAffineCompilerKey := (masks,constants,basis,inputs)
  let event : CurrentWffRegisteredCacheEvent AesAffineCompilerKey := (key,inputs)
  let result := currentWffRegisteredCacheStep aesAffineCompilerCacheRecipe event state
  have registered := current_wff_registered_cache_step_invariant aesAffineCompilerCacheRecipe
    (fun key => key.2.2.2.toFinset) (fun _ => Finset.Subset.refl _) event state
    invariant rfl available
  have projection := current_wff_registered_cache_step_projection aesAffineCompilerCacheRecipe event state
  have block := current_wff_block_cache_step_invariant aesAffineCompilerCacheRecipe
    (currentWffRegisteredCacheGuard state event) key state.1 invariant.1 available
  have length : result.1.length = masks.length := by
    rw [projection.1]; exact block.2.2.1
  let wire := result.1[selected]'(by omega)
  have hw : result.1[selected]? = some wire := List.getElem?_eq_getElem (by omega)
  have wiremem : wire ∈ result.1 := List.mem_of_getElem? hw
  have logged : (result.1,key) ∈ result.2.1.1 := by
    rw [projection.1,projection.2]; exact block.2.1
  have cache : result.2.1.2.1 key = some result.1 := by
    rw [projection.1,projection.2]
    change (currentWffBlockCacheStep aesAffineCompilerCacheRecipe
      (currentWffRegisteredCacheGuard state event) key state.1).2.2.1 key =
      some (currentWffBlockCacheStep aesAffineCompilerCacheRecipe
        (currentWffRegisteredCacheGuard state event) key state.1).1
    cases hit : state.1.2.1 key <;> simp [currentWffBlockCacheStep,hit]
  refine ⟨wire,?_,hw,length,registered.1,registered.2.1 wire wiremem,?_,
    registered.2.2,?_,cache⟩
  · rw [aes_affine_compiler_marker_stack_equation masks constants basis selected inputs rest state same width]
    exact congrArg (Option.map (fun value => (value,rest,result.2))) hw
  · rw [projection.2]; exact block.2.2.2
  · intro child member
    exact (registered.1.2.2.2 result.1 key logged).2 child (List.mem_toFinset.mpr member)

/-- The cache-hit branch allocates and registers nothing, and every selection
uses the stored tuple. The complete key contains every computed row and wire. -/
theorem aes_affine_compiler_marker_stack_hit {N : Nat} [DecidableEq AesAffineCompilerKey]
    (masks constants : List Nat) (basis : List (Nat × Option Nat))
    (selected : Nat) (inputs outputs : List String) (rest : List (CurrentWffToken N))
    (state : CurrentWffRegisteredCacheState AesAffineCompilerKey)
    (same : masks.length = constants.length) (width : basis.length = masks.length)
    (hit : state.1.2.1 (masks,constants,basis,inputs) = some outputs) :
    aesAffineCompilerMarkerStackStep masks constants basis selected inputs.length
      (inputs.reverse.map .variable ++ .leftParen::rest) state =
      outputs[selected]?.map (fun wire => (wire,rest,state)) := by
  rw [aes_affine_compiler_marker_stack_equation masks constants basis selected inputs rest state same width]
  simp [currentWffRegisteredCacheStep,hit]

/-- ONE extension satisfies the whole existing log and the complete emitted
affine block; all previous available wires retain their values. This gives
actual packed marker values, not a supplied Boolean output callback. -/
theorem aes_affine_compiler_marker_stack_joint_values [DecidableEq AesAffineCompilerKey]
    (masks constants : List Nat) (basis : List (Nat × Option Nat))
    (atoms : List (AesAffineFrozenKey × AesAffinePythonValue))
    (inputsIdentity : Nat) (outputIdentity : Nat → Nat) (inputs : List String)
    (state : CurrentWffRegisteredCacheState AesAffineCompilerKey)
    (same : masks.length = constants.length) (width : basis.length = masks.length)
    (invariant : CurrentWffRegisteredCacheInvariant aesAffineCompilerCacheRecipe
      (fun key => key.2.2.2.toFinset) state)
    (available : inputs.toFinset ⊆ state.1.2.2.2)
    (assignment : String → Bool)
    (satisfied : CurrentWffBlockCacheSatisfied aesAffineCompilerCacheRecipe assignment state.1)
    (typed : ∀ entry ∈ atoms, AesAffineTypedFormula entry.2)
    (children : inputs.map assignment = atoms.map
      (fun entry => aesAffineActualFormulaValue assignment entry.2)) :
    let key : AesAffineCompilerKey := (masks,constants,basis,inputs)
    let result := currentWffRegisteredCacheStep aesAffineCompilerCacheRecipe (key,inputs) state
    ∃ extended : String → Bool,
      (∀ wire ∈ state.1.2.2.2, extended wire = assignment wire) ∧
      CurrentWffBlockCacheSatisfied aesAffineCompilerCacheRecipe extended result.2.1 ∧
      result.1.map extended = (aesAffinePythonPackedOutputs masks constants basis atoms
        inputsIdentity outputIdentity).map (aesAffineActualFormulaValue assignment) := by
  let key : AesAffineCompilerKey := (masks,constants,basis,inputs)
  let event : CurrentWffRegisteredCacheEvent AesAffineCompilerKey := (key,inputs)
  have projection := current_wff_registered_cache_step_projection aesAffineCompilerCacheRecipe event state
  obtain ⟨extended,hs,frame,values⟩ := current_wff_block_cache_step_extension
    aesAffineCompilerCacheRecipe aes_affine_compiler_cache_recipe_local
    (currentWffRegisteredCacheGuard state event) key state.1 invariant.1 available assignment satisfied
  have keyframe := aes_affine_compiler_cache_recipe_local.2 key extended assignment
    (fun wire member => frame wire (available member))
  refine ⟨extended,frame,?_,?_⟩
  · rw [projection.2]; exact hs
  · rw [projection.1,values,keyframe]
    exact aes_affine_compiler_cache_recipe_actual_packets assignment masks constants basis atoms
      inputsIdentity outputIdentity inputs same width typed children

end CryptoQUBO
