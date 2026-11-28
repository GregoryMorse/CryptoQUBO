module
public import CryptoQUBO.AesMixedParityProjection
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Actual v6 preprocessing retains one true constant marker for EACH empty
contradictory row and sends only nonempty rows to sparse elimination. Empty
false rows disappear; no contradiction or duplicate marker is discarded. -/
theorem current_affine_v6_initial_empty_rows_truth
    (rows : List (Finset String × Bool)) (value : String → Bool) :
    (currentAffineProjectedTruth
        ((rows.filter (fun row => decide (row.1 = ∅) && row.2)).map
          (fun _ => CurrentAffineProjectedOpcode.constant true)) value ∧
      currentAffineSystemTruth (rows.filter (fun row => decide (row.1 ≠ ∅))) value) ↔
      currentAffineSystemTruth rows value := by
  constructor
  · rintro ⟨markers,nonempty⟩ row member
    by_cases empty : row.1 = ∅
    · have zero : row.2 = false := by
        cases bit : row.2 with
        | false => rfl
        | true =>
          have impossible := markers (.constant true) (List.mem_map.mpr
            ⟨row,List.mem_filter.mpr ⟨member,by simp [empty,bit]⟩,rfl⟩)
          cases impossible
      simpa only [currentAffineRowTruth,empty,currentXorSetParity,Finset.fold_empty] using zero.symm
    · exact nonempty row (List.mem_filter.mpr ⟨member,by simp [empty]⟩)
  · intro all
    constructor
    · intro marker member
      obtain ⟨row,filtered,rfl⟩ := List.mem_map.mp member
      obtain ⟨member,test⟩ := List.mem_filter.mp filtered
      have parts : row.1 = ∅ ∧ row.2 = true := by
        simpa only [Bool.and_eq_true,decide_eq_true_eq] using test
      have impossible := all row member
      change currentXorSetParity row.1 value = row.2 at impossible
      rw [parts.1,parts.2] at impossible
      exact impossible.symm
    · intro row member
      exact all row (List.mem_filter.mp member).1

/-- Complete initial v6 filtering/constant-marker scheduling for the SAME
ordinary-parity/affine allocation-log rows. Project only the filtered rows,
then append their emitted opcodes after every initial contradiction marker.
ONE witness reconstructs the ENTIRE mixed cache and all outside/protected
names. Full log DATA shape, actual source reference/protection derivation and
caller/QUBO/physical interfaces remain explicit, separate obligations. -/
theorem aes_mixed_v6_filtered_cache_reverse_projection {k : Nat} {α β : Type}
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
    let raw := aesMixedJointSourceRows state.1
    let markers := (raw.filter (fun row => decide (row.1 = ∅) && row.2)).map
      (fun _ => CurrentAffineProjectedOpcode.constant true)
    let before := raw.filter (fun row => decide (row.1 ≠ ∅))
    let relations := aesMixedNonparityRelations state.1 ++ extraRelations
    let groups := (aesMixedAffineGroups state.1).map Prod.fst
    let hidden := currentAffineRetainedHidden groups referenced protectedNames relations
    let result := currentAffineSparseRun variableScore pivotScore hidden.toFinset
      (currentAffineSparseInit before)
    let emitted := markers ++ currentAffineProjectedReturn order preferences result.2
    ∀ value : String → Bool,
      (currentAffineRetainedTruth relations value ∧ currentAffineProjectedTruth emitted value) ↔
      ∃ original, (∀ name, name ∉ hidden → original name = value name) ∧
        (∀ name, name ∈ protectedNames → original name = value name) ∧
        currentAffineRetainedTruth extraRelations original ∧
        CurrentWffBlockCacheSatisfied aesMixedCompilerRecipe original state := by
  intro raw markers before relations groups hidden result emitted value
  have projection := current_affine_protected_projector_complete variableScore pivotScore order
    preferences groups referenced protectedNames relations before value
  dsimp only at projection
  have marker_frame (original : String → Bool) :
      currentAffineProjectedTruth markers original ↔ currentAffineProjectedTruth markers value := by
    simp only [markers,currentAffineProjectedTruth,List.forall_mem_map,currentAffineProjectedOpcodeTruth]
  have split_relations (original : String → Bool) : currentAffineRetainedTruth relations original ↔
      currentAffineRetainedTruth (aesMixedNonparityRelations state.1) original ∧
      currentAffineRetainedTruth extraRelations original := by
    exact List.forall_mem_append
  constructor
  · rintro ⟨retained,emission⟩
    have constants : currentAffineProjectedTruth markers value := by
      intro opcode member
      exact emission opcode (List.mem_append_left _ member)
    have projected : currentAffineProjectedTruth
        (currentAffineProjectedReturn order preferences result.2) value := by
      intro opcode member
      exact emission opcode (List.mem_append_right _ member)
    obtain ⟨original,frame,keptProtected,retained,rows⟩ := projection.mp ⟨retained,projected⟩
    have raw_truth := (current_affine_v6_initial_empty_rows_truth raw original).mp
      ⟨(marker_frame original).mpr constants,rows⟩
    have partition := (split_relations original).mp retained
    exact ⟨original,frame,keptProtected,partition.2,
      (aes_mixed_joint_source_cache_truth state inputWidth outputs inputs computedMasks
        computedConstants shape original).mp ⟨partition.1,raw_truth⟩⟩
  · rintro ⟨original,frame,keptProtected,extra,cache⟩
    have partition := (aes_mixed_joint_source_cache_truth state inputWidth outputs inputs
      computedMasks computedConstants shape original).mpr cache
    obtain ⟨constants,rows⟩ := (current_affine_v6_initial_empty_rows_truth raw original).mpr partition.2
    have retained := (split_relations original).mpr ⟨partition.1,extra⟩
    obtain ⟨retained,projected⟩ := projection.mpr ⟨original,frame,keptProtected,retained,rows⟩
    refine ⟨retained,?_⟩
    intro opcode member
    rcases List.mem_append.mp member with initial | final
    · exact (marker_frame original).mp constants opcode initial
    · exact projected opcode final

end CryptoQUBO
