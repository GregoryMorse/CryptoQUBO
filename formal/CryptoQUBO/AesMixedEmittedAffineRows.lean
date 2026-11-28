module
public import CryptoQUBO.AesMixedConstructedPacketValues
public import CryptoQUBO.AesMixColumnsProtectedComposition
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped symmDiff

/-- Boolean source offsets remain Boolean after actual row flattening and
serialization. The original integer-offset implementation is unchanged. -/
theorem aes_affine_serialized_boolean_constants [DecidableEq AesAffineFrozenKey]
    (keys : List AesAffineFrozenKey) (inputCount : Nat)
    (supports : List (Finset AesAffineFrozenKey)) (constants : List Bool)
    (sourceMasks : List Nat) (sourceConstants : List Bool) :
    let rows := aesAffinePythonFlattenRows inputCount supports constants sourceMasks
      (sourceConstants.map aesPythonBoolToNat)
    ∀ constant ∈ (aesAffinePythonSerializeRows keys rows).2,
      ∃ bit : Bool, constant = aesPythonBoolToNat bit := by
  have loop (mask : Nat) (indices : List Nat) :
      ∀ support : Finset AesAffineFrozenKey, ∀ bit : Bool,
        ∃ result : Bool, (aesAffinePythonRowLoop supports constants mask indices
          (support, aesPythonBoolToNat bit)).2 = aesPythonBoolToNat result := by
    induction indices with
    | nil => intro support bit; exact ⟨bit,rfl⟩
    | cons index rest ih =>
      intro support bit
      by_cases skip : mask &&& (1 <<< index) = 0
      · simpa only [aesAffinePythonRowLoop,skip,ite_true] using ih support bit
      · simpa only [aesAffinePythonRowLoop,skip,ite_false,← aes_affine_bool_nat_xor] using
          ih (support ∆ supports.getD index ∅) (Bool.xor bit (constants.getD index false))
  dsimp only [aesAffinePythonSerializeRows]
  intro constant member
  obtain ⟨row,inside,rfl⟩ := List.mem_map.mp member
  obtain ⟨source,sourceMember,rfl⟩ := List.mem_map.mp inside
  have original := (List.of_mem_zip sourceMember).2
  obtain ⟨bit,_,offset⟩ := List.mem_map.mp original
  simpa only [← offset] using loop source.1 (List.range inputCount) ∅ bit

/-- Exact whole-block SOLMAP recipe and the named equations fed to source
expansion agree for arbitrary widths, masks, Boolean offsets and aliases.
The basis payload is retained verbatim; neither side assumes its rank. -/
theorem aes_affine_compiler_block_source_rows {n m : Nat}
    (outputs : Fin n → String) (inputs : Fin m → String)
    (masks : Fin n → Nat) (constants : Fin n → Bool)
    (basis : List (Nat × Option Nat)) (value : String → Bool) :
    (List.ofFn outputs).map value = aesAffineCompilerCacheRecipe.2.2 value
      (List.ofFn masks,List.ofFn (fun i => aesPythonBoolToNat (constants i)),basis,List.ofFn inputs) ↔
    currentAffineSystemTruth (List.ofFn (currentAffineSourceRows outputs inputs masks constants)) value := by
  have recipe : aesAffineCompilerCacheRecipe.2.2 value
      (List.ofFn masks,List.ofFn (fun i => aesPythonBoolToNat (constants i)),basis,List.ofFn inputs) =
      List.ofFn (fun i => Bool.xor (constants i)
        (xagSupportParity (currentAffineMaskSupport m (masks i)) (fun j => value (inputs j)))) := by
    simp only [aesAffineCompilerCacheRecipe,List.length_ofFn,List.map_ofFn]
    apply List.ext_getElem
    · simp only [List.length_map,List.length_range,List.length_ofFn]
    · intro index leftBound rightBound
      have bound : index < n := by simpa only [List.length_ofFn] using rightBound
      simp only [List.getElem_map,List.getElem_range,List.getElem_ofFn,
        List.getD_eq_getElem?_getD,List.getElem?_ofFn,dite_eq_left bound,Option.getD_some]
      exact aes_python_affine_bool_row (fun j => value (inputs j)) (masks ⟨index,bound⟩)
        (constants ⟨index,bound⟩)
  rw [recipe,List.map_ofFn,List.ofFn_inj]
  simp only [funext_iff,currentAffineSystemTruth,List.mem_ofFn,forall_exists_index,
    forall_apply_eq_imp_iff,← current_affine_row_error_false]
  apply forall_congr'
  intro i
  rw [currentAffineSourceRows,current_affine_source_state_error]
  simp only [currentXorListParity,List.foldr_cons,List.foldr_nil,Bool.xor_false,Function.comp_apply]
  cases value (outputs i) <;>
    cases xagSupportParity (currentAffineMaskSupport m (masks i)) (fun j => value (inputs j)) <;>
    cases constants i <;> decide

/-- The actual reverse basis acts on the COMPUTED flattened masks and offsets,
with any number of ordered compiled atom inputs. The total corrected scheduler
and serializer preserve exactly the whole cached block recipe, with ONE
reconstruction and every outside/protected name. No successful trace or
pointwise row witnesses are supplied. This is an equation, not energy, result. -/
theorem aes_affine_computed_reverse_projected_cache {m : Nat} {α β : Type}
    [LinearOrder α] [LinearOrder β]
    (variableScore : List (Nat × (Finset String × Bool)) → String → α)
    (pivotScore : List (Nat × (Finset String × Bool)) → String →
      (Nat × (Finset String × Bool)) → β)
    (order : LinearOrder String) (preferences : Nat → Option String)
    (groups : List (List String)) (referenced protectedNames : List String)
    (relations : List CurrentAffineRetainedRelation)
    (outputs : Fin 32 → String) (inputs : Fin m → String)
    (computedMasks : Fin 32 → Nat) (computedConstants : Fin 32 → Bool)
    (value : String → Bool) :
    let key : AesAffineCompilerKey := (List.ofFn computedMasks,
      List.ofFn (fun i => aesPythonBoolToNat (computedConstants i)),aesPythonMixReverseBasisTuple,List.ofFn inputs)
    let before := currentAffineSourceExpandedRows outputs inputs computedMasks computedConstants
      aesSourceMixForwardMasks
    let hidden := currentAffineRetainedHidden groups referenced protectedNames relations
    let result := currentAffineSparseRun variableScore pivotScore hidden.toFinset (currentAffineSparseInit before)
    (currentAffineRetainedTruth relations value ∧
      currentAffineProjectedTruth (currentAffineProjectedReturn order preferences result.2) value) ↔
    ∃ original, (∀ name, name ∉ hidden → original name = value name) ∧
      (∀ name, name ∈ protectedNames → original name = value name) ∧
      currentAffineRetainedTruth relations original ∧
      (List.ofFn outputs).map original = aesMixedCompilerRecipe.2.2 original (.inr key) := by
  have graph (original : String → Bool) :
      currentAffineSystemTruth (currentAffineSourceExpandedRows outputs inputs computedMasks computedConstants
        aesSourceMixForwardMasks) original ↔
      (List.ofFn outputs).map original = aesAffineCompilerCacheRecipe.2.2 original
        (List.ofFn computedMasks,List.ofFn (fun i => aesPythonBoolToNat (computedConstants i)),
          aesPythonMixReverseBasisTuple,List.ofFn inputs) := by
    rw [current_affine_source_system_basis]
    exact (current_affine_basis_transform_correct _ _ _ aes_source_mix_reverse_basis_inverse original).trans
      (aes_affine_compiler_block_source_rows outputs inputs computedMasks computedConstants
        aesPythonMixReverseBasisTuple original).symm
  have complete := current_affine_protected_projector_complete variableScore pivotScore
    order preferences groups referenced protectedNames relations
    (currentAffineSourceExpandedRows outputs inputs computedMasks computedConstants aesSourceMixForwardMasks) value
  dsimp only at complete ⊢
  rw [complete]
  simp_rw [graph]
  rfl

end CryptoQUBO
