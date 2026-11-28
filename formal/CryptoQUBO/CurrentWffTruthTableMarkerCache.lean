module
public import CryptoQUBO.CurrentWffRegisteredCache
public import CryptoQUBO.CurrentCnfNussleinMetadataEvaluation
public import Mathlib.Data.Int.Bitwise
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Source fallback marker key: tag, COMPLETE tuple(formulae), ordered inputs.
-- The requested output index is deliberately absent from the cache key.
-- Integer masks include Python's negative masks; inputs may repeat or alias.
def CurrentWffTruthTableKey := Nat × List Int × List String

attribute [reducible] CurrentWffTruthTableKey

def currentWffTruthTableRecipe : CurrentWffCacheRecipe CurrentWffTruthTableKey :=
  (fun key => key.2.2.toFinset, fun key => key.2.1.length,
    fun assignment key => key.2.1.map
      (fun mask => mask.testBit (cnfNaryMetadataIndex key.2.2 assignment)))

def currentWffTruthTableEvent (key : CurrentWffTruthTableKey) :
    CurrentWffRegisteredCacheEvent CurrentWffTruthTableKey := (key,key.2.2)

-- The six source branches with specialized payloads do not use this decoder.
def CurrentWffTruthTableFallbackTag (code : Nat) : Prop :=
  code ≠ 18 ∧ code ≠ 19 ∧ code ≠ 20 ∧ code ≠ 21 ∧ code ≠ 22 ∧ code ≠ 23

attribute [reducible] CurrentWffTruthTableFallbackTag

-- Explicit standard decidability, without changing either source data definition.
def currentWffTruthTableKeyDecidableEq : DecidableEq CurrentWffTruthTableKey :=
  inferInstanceAs (DecidableEq (Nat × List Int × List String))

attribute [instance_reducible] currentWffTruthTableKeyDecidableEq

def currentWffTruthTableFallbackTagDecidable (code : Nat) :
    Decidable (CurrentWffTruthTableFallbackTag code) :=
  inferInstanceAs (Decidable
    (code ≠ 18 ∧ code ≠ 19 ∧ code ≠ 20 ∧ code ≠ 21 ∧ code ≠ 22 ∧ code ≠ 23))

attribute [instance_reducible] currentWffTruthTableFallbackTagDecidable

-- Successful source result only. An absent selected element is explicit None;
-- no default output, empty-name wire, or successful exception path is invented.
def currentWffTruthTableMarker (key : CurrentWffTruthTableKey) (index : Nat)
    (state : CurrentWffRegisteredCacheState CurrentWffTruthTableKey) :
    Option (String × CurrentWffRegisteredCacheState CurrentWffTruthTableKey) :=
  if CurrentWffTruthTableFallbackTag key.1 then
    let result := currentWffRegisteredCacheStep currentWffTruthTableRecipe
      (currentWffTruthTableEvent key) state
    result.1[index]?.map (fun wire => (wire,result.2))
  else none

theorem current_wff_truth_table_recipe_local :
    CurrentWffCacheRecipeLocal currentWffTruthTableRecipe := by
  constructor
  · intro assignment key
    exact List.length_map _
  · intro key assignment extended frame
    have same : key.2.2.map assignment = key.2.2.map extended := by
      exact List.map_congr_left (fun wire member => frame wire (List.mem_toFinset.mpr member))
    have index : cnfNaryMetadataIndex key.2.2 assignment =
        cnfNaryMetadataIndex key.2.2 extended := by
      simpa only [cnfNaryMetadataIndex,List.foldl_map] using
        congrArg (fun bits : List Bool => bits.foldl (fun acc bit => 2*acc+bit.toNat) 0) same
    simp only [currentWffTruthTableRecipe,index]

-- All outputs are allocated and registered as ONE block before index selection.
-- Availability concerns input names only; no cache truth/provider is assumed.
theorem current_wff_truth_table_marker_full_block
    (key : CurrentWffTruthTableKey) (valid : CurrentWffTruthTableFallbackTag key.1)
    (state : CurrentWffRegisteredCacheState CurrentWffTruthTableKey)
    (invariant : CurrentWffRegisteredCacheInvariant currentWffTruthTableRecipe
      (fun other => other.2.2.toFinset) state)
    (available : key.2.2.toFinset ⊆ state.1.2.2.2) :
    let result := currentWffRegisteredCacheStep currentWffTruthTableRecipe
      (currentWffTruthTableEvent key) state
    result.1.length = key.2.1.length ∧
      CurrentWffRegisteredCacheInvariant currentWffTruthTableRecipe
        (fun other => other.2.2.toFinset) result.2 ∧
      (∀ wire ∈ result.1, wire ∈ result.2.2.1) ∧
      (∀ wire ∈ state.2.1, wire ∈ result.2.2.1) ∧
      state.1.2.2.2 ⊆ result.2.1.2.2.2 ∧
      (∀ index, currentWffTruthTableMarker key index state =
        result.1[index]?.map (fun wire => (wire,result.2))) ∧
      (∀ index, currentWffTruthTableMarker key index state = none ↔
        key.2.1.length ≤ index) := by
  have registered := current_wff_registered_cache_step_invariant currentWffTruthTableRecipe
    (fun other => other.2.2.toFinset) (fun _ => Finset.Subset.refl _)
    (currentWffTruthTableEvent key) state invariant rfl available
  have block := current_wff_block_cache_step_invariant currentWffTruthTableRecipe
    (currentWffRegisteredCacheGuard state (currentWffTruthTableEvent key)) key state.1
    invariant.1 available
  have projection := current_wff_registered_cache_step_projection currentWffTruthTableRecipe
    (currentWffTruthTableEvent key) state
  have width : (currentWffRegisteredCacheStep currentWffTruthTableRecipe
      (currentWffTruthTableEvent key) state).1.length = key.2.1.length := by
    rw [projection.1]
    exact block.2.2.1
  refine ⟨width,registered.1,registered.2.1,registered.2.2,?_,?_,?_⟩
  · rw [projection.2]
    exact block.2.2.2
  · intro index
    simp only [currentWffTruthTableMarker,ite_eq_left valid]
  · intro index
    simp only [currentWffTruthTableMarker,ite_eq_left valid,Option.map_eq_none_iff,
      List.getElem?_eq_none_iff,width]

-- Same code/payload/ordered-input tuple reuses the ENTIRE stored tuple for
-- every selected index and leaves the complete cache/varmap state unchanged.
theorem current_wff_truth_table_marker_cache_hit
    (key : CurrentWffTruthTableKey) (valid : CurrentWffTruthTableFallbackTag key.1)
    (state : CurrentWffRegisteredCacheState CurrentWffTruthTableKey) (outputs : List String)
    (hit : state.1.2.1 key = some outputs) (index : Nat) :
    currentWffRegisteredCacheStep currentWffTruthTableRecipe
      (currentWffTruthTableEvent key) state = (outputs,state) ∧
      currentWffTruthTableMarker key index state =
        outputs[index]?.map (fun wire => (wire,state)) := by
  constructor
  · simp only [currentWffRegisteredCacheStep,currentWffTruthTableEvent,hit]
  · simp only [currentWffTruthTableMarker,ite_eq_left valid,
      currentWffRegisteredCacheStep,currentWffTruthTableEvent,hit]

-- One final valuation simultaneously satisfies every output of every actual
-- insertion/cache hit. Empty tuples, repeated requests, shared wires and all
-- selected output positions are retained. Ready is operational availability.
theorem current_wff_truth_table_marker_joint_run
    (reserved : Finset String) (keys : List CurrentWffTruthTableKey)
    (ready : CurrentWffRegisteredCacheReady currentWffTruthTableRecipe
      (currentWffRegisteredCacheInitial reserved) (keys.map currentWffTruthTableEvent))
    (assignment : String → Bool) :
    let result := currentWffRegisteredCacheRun currentWffTruthTableRecipe
      (currentWffRegisteredCacheInitial reserved) (keys.map currentWffTruthTableEvent)
    CurrentWffRegisteredCacheInvariant currentWffTruthTableRecipe
      (fun key => key.2.2.toFinset) result.2 ∧
      (∀ outputs ∈ result.1, ∀ wire ∈ outputs, wire ∈ result.2.2.1) ∧
      ∃ extended : String → Bool,
        (∀ wire ∈ reserved, extended wire = assignment wire) ∧
        CurrentWffBlockCacheSatisfied currentWffTruthTableRecipe extended result.2.1 ∧
        List.Forall₂ (fun outputs request => outputs.map extended =
          currentWffTruthTableRecipe.2.2 extended request.2) result.1
          (currentWffRegisteredCacheRequests currentWffTruthTableRecipe
            (currentWffRegisteredCacheInitial reserved) (keys.map currentWffTruthTableEvent)) ∧
        (∀ key outputs, result.2.1.2.1 key = some outputs →
          outputs.map extended = key.2.1.map
            (fun mask => mask.testBit (cnfNaryMetadataIndex key.2.2 extended))) ∧
        ∀ key outputs, result.2.1.2.1 key = some outputs → ∀ index : Nat,
          (outputs[index]?).map extended = (key.2.1[index]?).map
            (fun mask : Int => mask.testBit (cnfNaryMetadataIndex key.2.2 extended)) := by
  have registered := current_wff_registered_cache_run_invariant currentWffTruthTableRecipe
    (fun key => key.2.2.toFinset) (fun _ => Finset.Subset.refl _)
    (currentWffRegisteredCacheInitial reserved) (keys.map currentWffTruthTableEvent)
    (current_wff_registered_cache_initial _ _ reserved) (by
      intro event member
      obtain ⟨key,_,rfl⟩ := List.mem_map.mp member
      rfl) ready
  obtain ⟨extended,frame,satisfied,requests,cached⟩ :=
    current_wff_registered_cache_empty_joint_witness currentWffTruthTableRecipe
      current_wff_truth_table_recipe_local reserved (keys.map currentWffTruthTableEvent) ready assignment
  refine ⟨registered.1,registered.2.2,extended,frame,satisfied,requests,cached,?_⟩
  intro key outputs hit index
  simpa only [currentWffTruthTableRecipe,List.getElem?_map] using
    congrArg (fun values => values[index]?) (cached key outputs hit)

end CryptoQUBO
