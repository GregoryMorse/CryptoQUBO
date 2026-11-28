module
public import CryptoQUBO.AesMixColumnsSeparatedInitialization
public import CryptoQUBO.CurrentAffineProjectedSerialization
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Compose the exact AES reverse basis with the total corrected scheduler and
serializer. Constants and aliased names are arbitrary. No successful elimination
trace or per-row reconstruction valuation is supplied. -/
theorem aes_source_mix_reverse_total_projected_rows {α β : Type} [LinearOrder α] [LinearOrder β]
    (variableScore : List (Nat × (Finset String × Bool)) → String → α)
    (pivotScore : List (Nat × (Finset String × Bool)) → String →
      (Nat × (Finset String × Bool)) → β)
    (order : LinearOrder String) (preferences : Nat → Option String)
    (groups : List (List String)) (referenced protectedNames : List String)
    (relations : List CurrentAffineRetainedRelation)
    (outputs inputs : Fin 32 → String) (constants : Fin 32 → Bool)
    (value : String → Bool) :
    let before := currentAffineSourceExpandedRows outputs inputs
      (fun i => aesSourceMixInverseMasks i) constants aesSourceMixForwardMasks
    let hidden := currentAffineRetainedHidden groups referenced protectedNames relations
    let result := currentAffineSparseRun variableScore pivotScore hidden.toFinset (currentAffineSparseInit before)
    (currentAffineRetainedTruth relations value ∧
      currentAffineProjectedTruth (currentAffineProjectedReturn order preferences result.2) value) ↔
    ∃ original, (∀ name, name ∉ hidden → original name = value name) ∧
      (∀ name, name ∈ protectedNames → original name = value name) ∧
      currentAffineRetainedTruth relations original ∧
      currentAffineSystemTruth
        (List.ofFn (currentAffineSourceRows outputs inputs (fun i => aesSourceMixInverseMasks i) constants)) original := by
  have complete := current_affine_protected_projector_complete variableScore pivotScore
    order preferences groups referenced protectedNames relations
    (currentAffineSourceExpandedRows outputs inputs (fun i => aesSourceMixInverseMasks i)
      constants aesSourceMixForwardMasks) value
  dsimp only at complete ⊢
  rw [complete]
  simp_rw [aes_source_mix_reverse_expansion]

/-- Actual zero offsets specialize the total source projector to the complete
inverse graph, including all outside/protected names and retained predicates. -/
theorem aes_source_mix_reverse_total_projected_graph {α β : Type} [LinearOrder α] [LinearOrder β]
    (variableScore : List (Nat × (Finset String × Bool)) → String → α)
    (pivotScore : List (Nat × (Finset String × Bool)) → String →
      (Nat × (Finset String × Bool)) → β)
    (order : LinearOrder String) (preferences : Nat → Option String)
    (groups : List (List String)) (referenced protectedNames : List String)
    (relations : List CurrentAffineRetainedRelation)
    (outputs inputs : Fin 32 → String) (value : String → Bool) :
    let before := currentAffineSourceExpandedRows outputs inputs
      (fun i => aesSourceMixInverseMasks i) (fun _ => false) aesSourceMixForwardMasks
    let hidden := currentAffineRetainedHidden groups referenced protectedNames relations
    let result := currentAffineSparseRun variableScore pivotScore hidden.toFinset (currentAffineSparseInit before)
    (currentAffineRetainedTruth relations value ∧
      currentAffineProjectedTruth (currentAffineProjectedReturn order preferences result.2) value) ↔
    ∃ original, (∀ name, name ∉ hidden → original name = value name) ∧
      (∀ name, name ∈ protectedNames → original name = value name) ∧
      currentAffineRetainedTruth relations original ∧
      ∀ i, original (outputs i) =
        xagApplyLinearRows aesMixInverseSourceRows (fun j => original (inputs j)) i := by
  have complete := aes_source_mix_reverse_total_projected_rows variableScore pivotScore
    order preferences groups referenced protectedNames relations outputs inputs (fun _ => false) value
  dsimp only at complete ⊢
  rw [complete]
  simp_rw [aes_source_mix_original_graph]

/-- Run one source projector on all four columns. Cross-column aliases are
unrestricted; ONE valuation simultaneously reconstructs every original column.
The theorem concerns source equations, not physical state mutation or energies. -/
theorem aes_source_mix_four_column_total_projected_graph {α β : Type} [LinearOrder α] [LinearOrder β]
    (variableScore : List (Nat × (Finset String × Bool)) → String → α)
    (pivotScore : List (Nat × (Finset String × Bool)) → String →
      (Nat × (Finset String × Bool)) → β)
    (order : LinearOrder String) (preferences : Nat → Option String)
    (groups : List (List String)) (referenced protectedNames : List String)
    (relations : List CurrentAffineRetainedRelation)
    (outputs inputs : Fin 4 → Fin 32 → String) (value : String → Bool) :
    let before := (List.ofFn (fun column : Fin 4 => currentAffineSourceExpandedRows
      (outputs column) (inputs column) (fun i => aesSourceMixInverseMasks i)
      (fun _ => false) aesSourceMixForwardMasks)).flatten
    let hidden := currentAffineRetainedHidden groups referenced protectedNames relations
    let result := currentAffineSparseRun variableScore pivotScore hidden.toFinset (currentAffineSparseInit before)
    (currentAffineRetainedTruth relations value ∧
      currentAffineProjectedTruth (currentAffineProjectedReturn order preferences result.2) value) ↔
    ∃ original, (∀ name, name ∉ hidden → original name = value name) ∧
      (∀ name, name ∈ protectedNames → original name = value name) ∧
      currentAffineRetainedTruth relations original ∧
      ∀ column i, original (outputs column i) =
        xagApplyLinearRows aesMixInverseSourceRows (fun j => original (inputs column j)) i := by
  have graph (original : String → Bool) :
      currentAffineSystemTruth
        ((List.ofFn (fun column : Fin 4 => currentAffineSourceExpandedRows
          (outputs column) (inputs column) (fun i => aesSourceMixInverseMasks i)
          (fun _ => false) aesSourceMixForwardMasks)).flatten) original ↔
      ∀ column i, original (outputs column i) =
        xagApplyLinearRows aesMixInverseSourceRows (fun j => original (inputs column j)) i := by
    rw [← aes_source_mix_four_column_graph]
    constructor
    · intro all column row member
      exact all row (List.mem_flatten.mpr ⟨_,List.mem_ofFn.mpr ⟨column,rfl⟩,member⟩)
    · intro all row member
      obtain ⟨rows,inside,member⟩ := List.mem_flatten.mp member
      obtain ⟨column,rfl⟩ := List.mem_ofFn.mp inside
      exact all column row member
  have complete := current_affine_protected_projector_complete variableScore pivotScore
    order preferences groups referenced protectedNames relations
    ((List.ofFn (fun column : Fin 4 => currentAffineSourceExpandedRows
      (outputs column) (inputs column) (fun i => aesSourceMixInverseMasks i)
      (fun _ => false) aesSourceMixForwardMasks)).flatten) value
  dsimp only at complete ⊢
  rw [complete]
  simp_rw [graph]

end CryptoQUBO
