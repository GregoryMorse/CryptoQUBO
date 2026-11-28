module
public import CryptoQUBO.AesMixedConstructedCallerProjection
public import CryptoQUBO.CurrentWffMixedProgramEmission
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option maxRecDepth 10000
noncomputable section
namespace CryptoQUBO

/-- The ordinary part of the SAME allocation log, with every ordered output
tuple and entire key retained. This view does not reorder the source log. -/
def aesMixedOrdinaryEntries (log : List (List String × AesMixedCompilerKey)) :
    List (List String × CurrentWffMixedKey) :=
  log.filterMap (fun entry => match entry.2 with
    | .inl key => some (entry.1,key)
    | .inr _ => none)

/-- A finite dependency view for the retained relation. The input list is a
listing of the exact registered name SET, not the source insertion order.
Its predicate uses the entire ordinary cache recipe, including deferred parity
and full fallback blocks. No minimizer or QUBO correctness is assumed here. -/
def aesMixedOrdinaryRelation (entry : List String × CurrentWffMixedKey) :
    CurrentAffineRetainedRelation :=
  (entry.1,(currentWffMixedDeps entry.2).toList,fun outputBits inputBits =>
    ∃ value : String → Bool,
      entry.1.map value = outputBits ∧
      (currentWffMixedDeps entry.2).toList.map value = inputBits ∧
      entry.1.map value = currentWffMixedRecipe.2.2 value entry.2)

def aesMixedOrdinaryRelations (log : List (List String × AesMixedCompilerKey)) :
    List CurrentAffineRetainedRelation :=
  (aesMixedOrdinaryEntries log).map aesMixedOrdinaryRelation

/-- Exact source registration suffices for semantic locality, including all
six constant/selector binary opcodes. The larger allocation scope is not used
as an extra protection set by the projector. -/
theorem aes_mixed_ordinary_registered_local (key : CurrentWffMixedKey)
    (value other : String → Bool)
    (frame : ∀ name ∈ currentWffMixedDeps key, value name = other name) :
    currentWffMixedRecipe.2.2 value key = currentWffMixedRecipe.2.2 other key := by
  cases key with
  | inr table => exact current_wff_truth_table_recipe_local.2 table value other frame
  | inl old =>
    apply congrArg (fun bit : Bool => [bit])
    cases old with
    | inr logical => exact current_wff_logical_key_value_local logical value other frame
    | inl scalar =>
      cases scalar with
      | constant bit => rfl
      | negative name =>
        change (!value name) = !other name
        rw [frame name (by simp [currentWffMixedDeps,currentWffScalarLogicalRegisteredDeps,
          currentWffScalarRegisteredInputs])]
      | binary code left right =>
        change currentWffOpcodeValue code (value left) (value right) =
          currentWffOpcodeValue code (other left) (other right)
        fin_cases code <;>
          simp only [currentWffMixedDeps,currentWffScalarLogicalRegisteredDeps,
            currentWffScalarRegisteredInputs,
            Nat.reduceLT,ite_true,ite_false,List.toFinset_cons,List.toFinset_nil,
            Finset.mem_insert] at frame <;>
          simp only [currentWffOpcodeValue] <;>
          first | rfl | rw [frame left (by simp),frame right (by simp)] |
            rw [frame left (by simp)] | rw [frame right (by simp)]

theorem aes_mixed_ordinary_entries_mem
    (log : List (List String × AesMixedCompilerKey))
    (outputs : List String) (key : CurrentWffMixedKey) :
    (outputs,key) ∈ aesMixedOrdinaryEntries log ↔ (outputs,Sum.inl key) ∈ log := by
  constructor
  · intro member
    obtain ⟨⟨wires,tag⟩,inside,decoded⟩ := List.mem_filterMap.mp member
    cases tag with
    | inr affine => simp at decoded
    | inl ordinary =>
      have same : (wires,ordinary) = (outputs,key) := Option.some.inj decoded
      cases same
      exact inside
  · intro member
    exact List.mem_filterMap.mpr ⟨(outputs,Sum.inl key),member,rfl⟩

/-- Both directions use the same output and exact dependency values. The
existential in the finite relation cannot change any relevant source name. -/
theorem aes_mixed_ordinary_relation_truth
    (entry : List String × CurrentWffMixedKey) (value : String → Bool) :
    (aesMixedOrdinaryRelation entry).2.2 (entry.1.map value)
      ((currentWffMixedDeps entry.2).toList.map value) ↔
      entry.1.map value = currentWffMixedRecipe.2.2 value entry.2 := by
  constructor
  · rintro ⟨other,outputs,inputs,satisfied⟩
    have same := aes_mixed_ordinary_registered_local entry.2 other value (by
      intro name member
      exact List.map_inj_left.mp inputs name (Finset.mem_toList.mpr member))
    exact outputs.symm.trans (satisfied.trans same)
  · intro satisfied
    exact ⟨value,rfl,rfl,satisfied⟩

/-- Actual scalar/AND/OR rows, deferred MULTIXOR/MULTIXNOR and complete fallback
minimizer rows are retained together. Width and the real fallback minimizer
contract stay explicit; this theorem supplies no fabricated implementation. -/
theorem aes_mixed_ordinary_relation_source
    (minimize : Nat → List Nat → List (List (List Int)))
    (entry : List String × CurrentWffMixedKey)
    (width : entry.1.length = currentWffMixedRecipe.2.1 entry.2)
    (result : CurrentWffMixedEntryMinimizerResult minimize entry) (value : String → Bool) :
    (aesMixedOrdinaryRelation entry).2.2 (entry.1.map value)
      ((currentWffMixedDeps entry.2).toList.map value) ↔
      ((currentWffMixedEntryNamedRows minimize entry).all
        (fun row => currentWffNamedClauseTruth row value) = true ∧
        currentWffMixedEntryDeferred entry value = true) :=
  (aes_mixed_ordinary_relation_truth entry value).trans
    (current_wff_mixed_entry_named_deferred_relation minimize entry width result value).symm

/-- The ENTIRE ordinary log is bound, rather than a separately supplied list
of unrelated retained predicates. Every ordinary output/dependency is protected. -/
theorem aes_mixed_ordinary_relations_truth
    (log : List (List String × AesMixedCompilerKey)) (value : String → Bool) :
    currentAffineRetainedTruth (aesMixedOrdinaryRelations log) value ↔
      ∀ outputs key, (outputs,Sum.inl key) ∈ log →
        outputs.map value = currentWffMixedRecipe.2.2 value key := by
  simp only [currentAffineRetainedTruth,aesMixedOrdinaryRelations,List.forall_mem_map]
  constructor
  · intro all outputs key member
    exact (aes_mixed_ordinary_relation_truth (outputs,key) value).mp
      (all (outputs,key) ((aes_mixed_ordinary_entries_mem log outputs key).mpr member))
  · intro all entry member
    exact (aes_mixed_ordinary_relation_truth entry value).mpr
      (all entry.1 entry.2 ((aes_mixed_ordinary_entries_mem log entry.1 entry.2).mp member))

/-- Project ALL extracted affine groups while retaining EVERY ordinary cache
entry and any extra source relations. ONE witness reconstructs the ENTIRE mixed
cache, all retained relations, and every outside/protected name. The finite data
shape of all affine entries is explicit; no traversal or source run is invented. -/
theorem aes_mixed_entire_cache_reverse_projection {k : Nat} {α β : Type}
    [LinearOrder α] [LinearOrder β]
    (variableScore : List (Nat × (Finset String × Bool)) → String → α)
    (pivotScore : List (Nat × (Finset String × Bool)) → String →
      (Nat × (Finset String × Bool)) → β)
    (order : LinearOrder String) (preferences : Nat → Option String)
    (state : CurrentWffBlockCacheState AesMixedCompilerKey)
    (inputWidth : Fin k → Nat) (outputs : Fin k → Fin 32 → String)
    (inputs : (c : Fin k) → Fin (inputWidth c) → String)
    (computedMasks : Fin k → Fin 32 → Nat)
    (computedConstants : Fin k → Fin 32 → Bool)
    (shape : aesMixedAffineGroups state.1 = List.ofFn (fun c : Fin k =>
      (List.ofFn (outputs c),(List.ofFn (computedMasks c),
        List.ofFn (fun i => aesPythonBoolToNat (computedConstants c i)),
        aesPythonMixReverseBasisTuple,List.ofFn (inputs c)))))
    (referenced protectedNames : List String)
    (extraRelations : List CurrentAffineRetainedRelation) :
    let relations := aesMixedOrdinaryRelations state.1 ++ extraRelations
    let before := (List.ofFn (fun c : Fin k => currentAffineSourceExpandedRows
      (outputs c) (inputs c) (computedMasks c) (computedConstants c)
      aesSourceMixForwardMasks)).flatten
    let groups := (aesMixedAffineGroups state.1).map Prod.fst
    let hidden := currentAffineRetainedHidden groups referenced protectedNames relations
    let result := currentAffineSparseRun variableScore pivotScore hidden.toFinset
      (currentAffineSparseInit before)
    ∀ value : String → Bool,
      (currentAffineRetainedTruth relations value ∧
        currentAffineProjectedTruth (currentAffineProjectedReturn order preferences result.2) value) ↔
      ∃ original, (∀ name, name ∉ hidden → original name = value name) ∧
        (∀ name, name ∈ protectedNames → original name = value name) ∧
        currentAffineRetainedTruth extraRelations original ∧
        CurrentWffBlockCacheSatisfied aesMixedCompilerRecipe original state := by
  intro relations before groups hidden result value
  have complete := (aes_mixed_extracted_reverse_stream_complete variableScore pivotScore
    order preferences state.1 inputWidth outputs inputs computedMasks computedConstants
    shape referenced protectedNames (aesMixedOrdinaryRelations state.1 ++ extraRelations)).2 value
  rw [complete]
  apply exists_congr
  intro original
  have retained : currentAffineRetainedTruth
      (aesMixedOrdinaryRelations state.1 ++ extraRelations) original ↔
      (∀ wires key, (wires,Sum.inl key) ∈ state.1 →
        wires.map original = currentWffMixedRecipe.2.2 original key) ∧
      currentAffineRetainedTruth extraRelations original := by
    rw [currentAffineRetainedTruth,List.forall_mem_append]
    exact and_congr (aes_mixed_ordinary_relations_truth state.1 original) Iff.rfl
  rw [retained,aes_mixed_affine_groups_cache_truth]
  exact and_congr_right (fun _ => and_congr_right (fun _ => by tauto))

end CryptoQUBO
