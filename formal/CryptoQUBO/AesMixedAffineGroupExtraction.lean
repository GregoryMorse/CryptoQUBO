module
public import CryptoQUBO.AesMixedEmittedAffineRows
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option maxRecDepth 10000
namespace CryptoQUBO

/-- The tag23 part of the actual allocation log. Complete payloads and ordered
input/output tuples are retained; ordinary mixed entries are accounted below. -/
def aesMixedAffineGroups (log : List (List String × AesMixedCompilerKey)) :
    List (List String × AesAffineCompilerKey) :=
  log.filterMap (fun entry => match entry.2 with
    | .inl _ => none
    | .inr key => some (entry.1,key))

theorem aes_mixed_affine_groups_mem
    (log : List (List String × AesMixedCompilerKey))
    (outputs : List String) (key : AesAffineCompilerKey) :
    (outputs,key) ∈ aesMixedAffineGroups log ↔ (outputs,Sum.inr key) ∈ log := by
  constructor
  · intro member
    obtain ⟨⟨wires,tag⟩,inside,decoded⟩ := List.mem_filterMap.mp member
    cases tag with
    | inl old => simp at decoded
    | inr affine =>
      have same : (wires,affine) = (outputs,key) := Option.some.inj decoded
      cases same
      exact inside
  · intro member
    exact List.mem_filterMap.mpr ⟨(outputs,Sum.inr key),member,rfl⟩

/-- Exact decomposition of the ENTIRE existing cache truth. No ordinary
scalar/logical/fallback entry is discarded when affine groups are extracted. -/
theorem aes_mixed_affine_groups_cache_truth
    (state : CurrentWffBlockCacheState AesMixedCompilerKey) (value : String → Bool) :
    CurrentWffBlockCacheSatisfied aesMixedCompilerRecipe value state ↔
      (∀ outputs key, (outputs,Sum.inl key) ∈ state.1 →
        outputs.map value = currentWffMixedRecipe.2.2 value key) ∧
      (∀ outputs key, (outputs,key) ∈ aesMixedAffineGroups state.1 →
        outputs.map value = aesAffineCompilerCacheRecipe.2.2 value key) := by
  constructor
  · intro satisfied
    exact ⟨fun outputs key member => satisfied outputs (.inl key) member,
      fun outputs key member => satisfied outputs (.inr key)
        ((aes_mixed_affine_groups_mem state.1 outputs key).mp member)⟩
  · rintro ⟨ordinary,affine⟩ outputs key member
    cases key with
    | inl old => exact ordinary outputs old member
    | inr packet =>
      exact affine outputs packet ((aes_mixed_affine_groups_mem state.1 outputs packet).mpr member)

/-- Both cache hit and fresh allocation return a genuine member of the source
log, with its full width and actual registered input/output names. -/
theorem aes_mixed_affine_step_group [DecidableEq AesMixedCompilerKey]
    (state : CurrentWffRegisteredCacheState AesMixedCompilerKey)
    (key : AesAffineCompilerKey)
    (invariant : CurrentWffRegisteredCacheInvariant aesMixedCompilerRecipe aesMixedCompilerDeps state)
    (available : key.2.2.2.toFinset ⊆ state.1.2.2.2) :
    let result := currentWffRegisteredCacheStep aesMixedCompilerRecipe
      (aesMixedCompilerEvent (.inr key)) state
    (result.1,key) ∈ aesMixedAffineGroups result.2.1.1 ∧
      result.1.length = key.1.length ∧
      (∀ wire ∈ result.1, wire ∈ result.2.2.1) ∧
      (∀ wire ∈ key.2.2.2, wire ∈ result.2.2.1) := by
  let event := aesMixedCompilerEvent (.inr key)
  let result := currentWffRegisteredCacheStep aesMixedCompilerRecipe event state
  have block := current_wff_block_cache_step_invariant aesMixedCompilerRecipe
    (currentWffRegisteredCacheGuard state event) event.1 state.1 invariant.1 available
  have projection := current_wff_registered_cache_step_projection aesMixedCompilerRecipe event state
  have logged : (result.1,Sum.inr key) ∈ result.2.1.1 := by
    rw [projection.1,projection.2]
    exact block.2.1
  have post := current_wff_registered_cache_step_invariant aesMixedCompilerRecipe aesMixedCompilerDeps
    aes_mixed_compiler_deps_scope event state invariant (aes_mixed_compiler_event_faithful (.inr key)) available
  have registered := post.1.2.2.2 result.1 (.inr key) logged
  refine ⟨(aes_mixed_affine_groups_mem _ _ _).mpr logged,?_,registered.1,?_⟩
  · rw [projection.1]
    exact block.2.2.1
  · intro wire member
    exact registered.2 wire (List.mem_toFinset.mpr member)

/-- An actual finite source run derives ONE valuation for every extracted
affine group AND every retained mixed entry, from the empty cache. Operational
run evidence is explicit; no successful cache/provider or group truth is supplied. -/
theorem aes_mixed_source_run_extracted_groups [DecidableEq AesMixedCompilerKey] {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (node : Fin N) (reserved : Finset String)
    (covered : ∀ id wire, original id = .variable wire → wire ∈ reserved)
    (n : Nat) (after : AesMixedSourceState N)
    (run : AesMixedSourceRun original n (aesMixedSourceInitial node reserved) after)
    (assignment : String → Bool) :
    AesMixedSourceAvailable original after ∧
      CurrentWffRegisteredCacheInvariant aesMixedCompilerRecipe aesMixedCompilerDeps after.2.2.2.2.1 ∧
      AesMixedSourceProgramHistory reserved after ∧
      ∃ extended : String → Bool,
        (∀ wire ∈ reserved, extended wire = assignment wire) ∧
        (∀ outputs key, (outputs,Sum.inl key) ∈ after.2.2.2.2.1.1.1 →
          outputs.map extended = currentWffMixedRecipe.2.2 extended key) ∧
        (∀ outputs key, (outputs,key) ∈ aesMixedAffineGroups after.2.2.2.2.1.1.1 →
          outputs.length = key.1.length ∧
          outputs.map extended = aesAffineCompilerCacheRecipe.2.2 extended key ∧
          (∀ wire ∈ outputs, wire ∈ after.2.2.2.2.1.2.1) ∧
          (∀ wire ∈ key.2.2.2, wire ∈ after.2.2.2.2.1.2.1)) := by
  obtain ⟨available,invariant,history,_,extended,frame,whole,_,_⟩ :=
    aes_mixed_source_initial_run_joint_witness original node reserved covered n after run assignment
  have satisfied : CurrentWffBlockCacheSatisfied aesMixedCompilerRecipe extended after.2.2.2.2.1.1 := by
    intro outputs key member
    have semantics : aesMixedCompilerRecipe.2.2 extended key = aesMixedSourceValues extended key := by
      cases key with
      | inr affine => rfl
      | inl old =>
        cases old with
        | inl scalarLogical => rfl
        | inr table =>
          change table.2.1.map (fun mask => mask.testBit (cnfNaryMetadataIndex table.2.2 extended)) =
            table.2.1.map (fun mask : Int => decide
              (Int.land mask (1 <<< (currentWffTruthTableSourceIndex table.2.2 extended : Int)) ≠ 0))
          apply List.map_congr_left
          intro mask _
          rw [current_wff_truth_table_source_shift_index]
          exact current_wff_truth_table_source_mask_branch mask
            (currentWffTruthTableSourceIndex table.2.2 extended)
    exact (whole outputs key member).trans semantics.symm
  obtain ⟨ordinary,affine⟩ := (aes_mixed_affine_groups_cache_truth _ extended).mp satisfied
  refine ⟨available,invariant,history,extended,frame,ordinary,?_⟩
  intro outputs key member
  have logged := (aes_mixed_affine_groups_mem _ outputs key).mp member
  have width := invariant.1.1 outputs (.inr key) logged
  have registered := invariant.2.2.2 outputs (.inr key) logged
  exact ⟨width.1,affine outputs key member,registered.1,
    fun wire inside => registered.2 wire (List.mem_toFinset.mpr inside)⟩

/-- Extract actual finite vectors from the serialized constructor packet.
Boolean offsets follow from real row flattening with the original AES zero
offsets, rather than a supplied offset certificate. All values use this SAME
computed packet; original inverse masks are never substituted for its payload. -/
theorem aes_affine_inverse_packet_computed_vectors [DecidableEq AesAffineFrozenKey]
    (heap : Nat → List AesAffinePythonValue) (roots : Fin 32 → AesAffinePythonValue)
    (inputsIdentity : Nat) (outputIdentity : Nat → Nat)
    (typed : ∀ i, AesAffineTypedFormula (roots i))
    (stable : ∀ i, AesAffineStableHeap heap (roots i))
    (symbolic : aesAffinePythonBooleanInputs (List.ofFn roots) = none) :
    ∃ final : AesAffineInputsState,
      aesAffineKeyedInputs aesAffineSeparatedFreeze (List.ofFn roots) (([],[]),[]) = some final ∧
      (final.2.map Prod.fst).Nodup ∧ final.1.1.length = 32 ∧ final.1.2.length = 32 ∧
      (∀ entry ∈ final.2, AesAffineTypedFormula entry.2 ∧
        entry.1 = aesAffineSeparatedFreeze entry.2 ∧ AesAffineStableHeap heap entry.2) ∧
      let rows := aesAffinePythonFlattenRows 32 final.1.1 final.1.2
        aesPythonMixInverseMaskTuple aesPythonMixZeroTuple
      let encoded := aesAffinePythonSerializeRows (final.2.map Prod.fst) rows
      ∃ computedMasks : Fin 32 → Nat, ∃ computedConstants : Fin 32 → Bool,
        encoded.1 = List.ofFn computedMasks ∧
        encoded.2 = List.ofFn (fun i => aesPythonBoolToNat (computedConstants i)) ∧
        encoded.1.length = 32 ∧ encoded.1.length = encoded.2.length ∧
        aesPythonMixReverseBasisTuple.length = encoded.1.length ∧
        aesAffineSeparatedFullCall (List.ofFn roots) aesPythonMixInverseMaskTuple aesPythonMixZeroTuple
          aesPythonMixReverseBasisTuple inputsIdentity outputIdentity = some
          (aesAffinePythonPackedOutputs encoded.1 encoded.2 aesPythonMixReverseBasisTuple
            final.2 inputsIdentity outputIdentity) ∧
        ∀ assignment : String → Bool,
          (aesAffinePythonPackedOutputs encoded.1 encoded.2 aesPythonMixReverseBasisTuple
            final.2 inputsIdentity outputIdentity).map (aesAffineActualFormulaValue assignment) =
          List.ofFn (xagApplyLinearRows aesMixInverseSourceRows
            (fun i => aesAffineActualFormulaValue assignment (roots i))) := by
  have typedList : ∀ term ∈ List.ofFn roots, AesAffineTypedFormula term := by
    intro term member
    obtain ⟨i,rfl⟩ := List.mem_ofFn.mp member
    exact typed i
  have stableList : ∀ term ∈ List.ofFn roots, AesAffineStableHeap heap term := by
    intro term member
    obtain ⟨i,rfl⟩ := List.mem_ofFn.mp member
    exact stable i
  obtain ⟨final,run,unique,supports,offsets,representatives,rowsLength,masksLength,same,width,returned,_⟩ :=
    aes_affine_actual_symbolic_packet_data heap (List.ofFn roots) aesPythonMixInverseMaskTuple
      aesPythonMixZeroTuple aesPythonMixReverseBasisTuple inputsIdentity outputIdentity typedList stableList
      (aes_python_mix_caller_lengths.2.1.trans aes_python_mix_caller_lengths.2.2.2.symm)
      (aes_python_mix_caller_lengths.2.2.1.trans aes_python_mix_caller_lengths.2.1.symm) symbolic
  let rows := aesAffinePythonFlattenRows 32 final.1.1 final.1.2
    aesPythonMixInverseMaskTuple aesPythonMixZeroTuple
  let encoded := aesAffinePythonSerializeRows (final.2.map Prod.fst) rows
  have count : encoded.1.length = 32 := masksLength.trans aes_python_mix_caller_lengths.2.1
  have countConstants : encoded.2.length = 32 := same.symm.trans count
  have booleanOffsets : ∀ constant ∈ encoded.2, ∃ bit : Bool, constant = aesPythonBoolToNat bit := by
    have exactOffsets := aes_affine_serialized_boolean_constants (final.2.map Prod.fst) 32
      final.1.1 final.1.2 aesPythonMixInverseMaskTuple (List.replicate 32 false)
    have zeros : (List.replicate 32 false).map aesPythonBoolToNat = aesPythonMixZeroTuple := by
      simp [aesPythonMixZeroTuple,aesPythonBoolToNat]
    simpa only [zeros,encoded,rows] using exactOffsets
  let computedMasks : Fin 32 → Nat := fun i => encoded.1.getD i.val 0
  let computedConstants : Fin 32 → Bool := fun i => decide (encoded.2.getD i.val 0 ≠ 0)
  have maskVector : encoded.1 = List.ofFn computedMasks := by
    apply List.ext_getElem
    · simp only [count,List.length_ofFn]
    · intro index leftBound rightBound
      simp only [List.getElem_ofFn,computedMasks,List.getD_eq_getElem _ _ leftBound]
  have offsetVector : encoded.2 = List.ofFn (fun i => aesPythonBoolToNat (computedConstants i)) := by
    apply List.ext_getElem
    · simp only [countConstants,List.length_ofFn]
    · intro index leftBound rightBound
      obtain ⟨bit,bitValue⟩ := booleanOffsets encoded.2[index] (List.getElem_mem leftBound)
      have normalize (constant : Nat) (bit : Bool) (equal : constant = aesPythonBoolToNat bit) :
          constant = aesPythonBoolToNat (decide (constant ≠ 0)) := by
        subst constant
        cases bit <;> rfl
      simp only [List.getElem_ofFn,computedConstants,List.getD_eq_getElem _ _ leftBound]
      exact normalize _ bit bitValue
  refine ⟨final,run,unique,by simpa only [List.length_ofFn] using supports,
    by simpa only [List.length_ofFn] using offsets,representatives,
    computedMasks,computedConstants,maskVector,offsetVector,count,same,width,returned,?_⟩
  intro assignment
  obtain ⟨observed,actual,_,_,values⟩ := aes_affine_mix_inverse_typed_call heap assignment roots
    inputsIdentity outputIdentity typed stable
  have identical : observed = aesAffinePythonPackedOutputs encoded.1 encoded.2 aesPythonMixReverseBasisTuple
      final.2 inputsIdentity outputIdentity := Option.some.inj (actual.symm.trans returned)
  simpa only [identical] using values

end CryptoQUBO
