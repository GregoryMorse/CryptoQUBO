module
public import CryptoQUBO.AesMixColumnsActualRunValues
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Actual packed tag23 outputs belong to the SAME input grammar. Both source
length guards and every output index are checked from the constructed data. -/
theorem aes_affine_packed_outputs_typed (masks constants : List Nat)
    (basis : List (Nat × Option Nat)) (atoms : List (AesAffineFrozenKey × AesAffinePythonValue))
    (inputsIdentity : Nat) (outputIdentity : Nat → Nat)
    (same : masks.length = constants.length) (width : basis.length = masks.length)
    (typed : ∀ entry ∈ atoms, AesAffineTypedFormula entry.2) :
    ∀ output ∈ aesAffinePythonPackedOutputs masks constants basis atoms inputsIdentity outputIdentity,
      AesAffineTypedFormula output := by
  have numericMasks : aesAffineNumericSequence (aesAffinePythonNatTuple masks) =
      some (masks.map Int.ofNat) := by
    simpa [aesAffinePythonNatTuple,List.map_map,Function.comp_def] using
      aes_affine_value_numeric_sequence_of_ints (masks.map Int.ofNat)
  have numericConstants : aesAffineNumericSequence (aesAffinePythonNatTuple constants) =
      some (constants.map Int.ofNat) := by
    simpa [aesAffinePythonNatTuple,List.map_map,Function.comp_def] using
      aes_affine_value_numeric_sequence_of_ints (constants.map Int.ofNat)
  intro output member
  obtain ⟨index,inside,rfl⟩ := List.mem_map.mp member
  have bound := List.mem_range.mp inside
  let specification := AesAffinePythonValue.tuple
    [aesAffinePythonNatTuple masks,aesAffinePythonNatTuple constants,aesAffinePythonBasisTuple basis]
  let args := AesAffinePythonValue.list inputsIdentity (atoms.map Prod.snd)
  refine .marker _ specification args 23 index (atoms.map Prod.snd) rfl rfl ?_ ?_
  · refine .affine _ _ _ _ _ _ (masks.map Int.ofNat) (constants.map Int.ofNat)
      (basis.map (fun row => .tuple [.integer (Int.ofNat row.1),
        match row.2 with | none => .none | some pivot => .integer (Int.ofNat pivot)]))
      rfl numericMasks numericConstants rfl ?_ ?_ ?_
    · simpa only [List.length_map] using same
    · simpa only [List.length_map] using width
    · simpa only [List.length_map] using bound
  · intro child member
    obtain ⟨entry,inside,rfl⟩ := List.mem_map.mp member
    exact typed entry inside

/-- Every successful actual constructor output stays typed. This is a data
preservation lemma;the concrete caller below DERIVES its successful call. -/
theorem aes_affine_full_call_outputs_typed [DecidableEq AesAffineFrozenKey]
    (inputs outputs : List AesAffinePythonValue) (masks constants : List Nat)
    (basis : List (Nat × Option Nat)) (inputsIdentity : Nat) (outputIdentity : Nat → Nat)
    (typed : ∀ term ∈ inputs, AesAffineTypedFormula term)
    (returned : aesAffineSeparatedFullCall inputs masks constants basis inputsIdentity outputIdentity =
      some outputs) : ∀ output ∈ outputs, AesAffineTypedFormula output := by
  by_cases same : masks.length = constants.length
  · by_cases width : basis.length = masks.length
    · simp only [aesAffineSeparatedFullCall,aesAffineKeyedFullCall,same,width,ne_eq,
        not_true_eq_false,ite_false] at returned
      cases detected : aesAffinePythonBooleanInputs inputs with
      | some bits =>
        simp only [detected,aesPythonAffineBoolCall,same,width,ne_eq,not_true_eq_false,
          ite_false,Option.map_some,Option.some.injEq] at returned
        subst outputs
        intro output member
        obtain ⟨bit,_,rfl⟩ := List.mem_map.mp member
        exact .boolean bit
      | none =>
        simp only [detected] at returned
        cases run : aesAffineKeyedInputs aesAffineSeparatedFreeze inputs (([],[]),[]) with
        | none => simp [run] at returned
        | some final =>
          simp only [run,bind,Option.bind,pure,Option.some.injEq] at returned
          subst outputs
          have representatives := aes_affine_keyed_inputs_typed aesAffineSeparatedFreeze inputs
            (([],[]),[]) final typed (by simp) run
          apply aes_affine_packed_outputs_typed _ _ basis final.2 inputsIdentity outputIdentity _ _ representatives
          · simp only [aesAffinePythonSerializeRows,List.length_map]
          · simpa only [aesAffinePythonSerializeRows,List.length_map,aesAffinePythonFlattenRows,
              List.length_zip,same,Nat.min_self] using width
    · have wrong : basis.length ≠ constants.length := by omega
      simp [aesAffineSeparatedFullCall,aesAffineKeyedFullCall,same,wrong] at returned
  · simp [aesAffineSeparatedFullCall,aesAffineKeyedFullCall,same] at returned

/-- Exact inverse masks,zero32 offsets and reversed forward basis at the real
source call. Arbitrary typed raw formulas,names,aliases and signed numerical
payloads are allowed. Only their actual name-based values enter the map. -/
theorem aes_affine_mix_inverse_typed_call [DecidableEq AesAffineFrozenKey]
    (heap : Nat → List AesAffinePythonValue) (assignment : String → Bool)
    (roots : Fin 32 → AesAffinePythonValue) (inputsIdentity : Nat) (outputIdentity : Nat → Nat)
    (typed : ∀ index, AesAffineTypedFormula (roots index))
    (stable : ∀ index, AesAffineStableHeap heap (roots index)) :
    ∃ outputs : List AesAffinePythonValue,
      aesAffineSeparatedFullCall (List.ofFn roots) aesPythonMixInverseMaskTuple
        aesPythonMixZeroTuple aesPythonMixReverseBasisTuple inputsIdentity outputIdentity = some outputs ∧
      outputs.length = 32 ∧ (∀ output ∈ outputs, AesAffineTypedFormula output) ∧
      outputs.map (aesAffineActualFormulaValue assignment) =
        List.ofFn (xagApplyLinearRows aesMixInverseSourceRows
          (fun index => aesAffineActualFormulaValue assignment (roots index))) := by
  have allTyped : ∀ term ∈ List.ofFn roots, AesAffineTypedFormula term := by
    intro term member
    obtain ⟨index,rfl⟩ := List.mem_ofFn.mp member
    exact typed index
  have allStable : ∀ term ∈ List.ofFn roots, AesAffineStableHeap heap term := by
    intro term member
    obtain ⟨index,rfl⟩ := List.mem_ofFn.mp member
    exact stable index
  have lengths := aes_python_mix_caller_lengths
  obtain ⟨outputs,returned,values⟩ := aes_affine_typed_full_call_values heap assignment (List.ofFn roots)
    aesPythonMixInverseMaskTuple aesPythonMixZeroTuple aesPythonMixReverseBasisTuple
    inputsIdentity outputIdentity allTyped allStable
    (lengths.2.1.trans lengths.2.2.2.symm) (lengths.2.2.1.trans lengths.2.1.symm)
  have rows : (aesPythonMixInverseMaskTuple.zip aesPythonMixZeroTuple).map (fun row =>
      aesPythonAffineBoolRow ((List.ofFn roots).map (aesAffineActualFormulaValue assignment)) row.1 row.2) =
      List.ofFn (xagApplyLinearRows aesMixInverseSourceRows
        (fun index => aesAffineActualFormulaValue assignment (roots index))) := by
    rw [aes_python_mix_mask_globals.2,List.map_ofFn]
    change ((List.ofFn (fun index : Fin 32 => aesSourceMixInverseMasks index.val)).zip
      (List.ofFn (fun _ : Fin 32 => aesPythonBoolToNat false))).map _ = _
    have zipped : (List.ofFn (fun index : Fin 32 => aesSourceMixInverseMasks index.val)).zip
        (List.ofFn (fun _ : Fin 32 => aesPythonBoolToNat false)) =
        List.ofFn (fun index : Fin 32 => (aesSourceMixInverseMasks index.val,aesPythonBoolToNat false)) := by
      apply List.ext_getElem (by simp)
      intro index firstBound secondBound
      simp only [List.getElem_zip,List.getElem_ofFn]
    rw [zipped,List.map_ofFn]
    apply congrArg (fun values : Fin 32 → Bool => List.ofFn values)
    funext index
    change aesPythonAffineBoolRow
      (List.ofFn (fun i => aesAffineActualFormulaValue assignment (roots i)))
      (aesSourceMixInverseMasks index.val) (aesPythonBoolToNat false) = _
    rw [aes_python_affine_bool_row,aes_source_mix_inverse_mask_support index,Bool.false_xor]
    rfl
  have actual := values.trans rows
  have count := congrArg List.length actual
  simp only [List.length_map,List.length_ofFn] at count
  exact ⟨outputs,returned,count,aes_affine_full_call_outputs_typed _ _ _ _ _ _ _ allTyped returned,actual⟩

/-- Value readback commutes with the actual four source byte slices. This
codec preserves actual raw leaves and does not claim mutable-container identity. -/
theorem aes_affine_actual_byte_slices (assignment : String → Bool)
    (outputs : List AesAffinePythonValue) :
    (aesSourceByteSlices outputs).map (List.map (aesAffineActualFormulaValue assignment)) =
      aesSourceByteSlices (outputs.map (aesAffineActualFormulaValue assignment)) := by
  simp [aesSourceByteSlices,List.map_take,List.map_drop]

/-- Every32-element returned list is sliced into four bytes of eight elements;
flattening recovers every original raw formula in order. -/
theorem aes_affine_returned_byte_shape (outputs : List AesAffinePythonValue) (count : outputs.length = 32) :
    (aesSourceByteSlices outputs).length = 4 ∧
      (∀ byte ∈ aesSourceByteSlices outputs, byte.length = 8) ∧
      (aesSourceByteSlices outputs).flatten = outputs := by
  let roots : Fin 32 → AesAffinePythonValue := fun index => outputs.getD index.val .none
  have representation : List.ofFn roots = outputs := by
    apply List.ext_getElem (by simp [count])
    intro index firstBound secondBound
    simp only [List.getElem_ofFn]
    exact List.getD_eq_getElem outputs .none secondBound
  rw [← representation]
  refine ⟨?_,?_,aes_source_byte_slices_flatten roots⟩
  · simp [aesSourceByteSlices]
  · rw [aes_source_byte_slices]
    intro byte member
    obtain ⟨index,rfl⟩ := List.mem_ofFn.mp member
    simp

/-- Actual source single-column flatten/call/slice payload,with the exact
inverse globals. The returned root grammar and all4x8 output byte shapes are
DERIVED. Its actual values equal the accepted expanded inverse program.
Physical allocation and outer-state mutation are distinct source contracts. -/
theorem aes_affine_mix_column_typed_caller [DecidableEq AesAffineFrozenKey]
    (heap : Nat → List AesAffinePythonValue) (assignment : String → Bool)
    (column : Fin 4 → Fin 8 → AesAffinePythonValue)
    (inputsIdentity : Nat) (outputIdentity : Nat → Nat)
    (typed : ∀ byte bit, AesAffineTypedFormula (column byte bit))
    (stable : ∀ byte bit, AesAffineStableHeap heap (column byte bit)) :
    ∃ outputs : List AesAffinePythonValue,
      aesAffineSeparatedFullCall (List.ofFn (fun byte => List.ofFn (column byte))).flatten
        aesPythonMixInverseMaskTuple aesPythonMixZeroTuple aesPythonMixReverseBasisTuple
        inputsIdentity outputIdentity = some outputs ∧
      outputs.length = 32 ∧
      (∀ byte ∈ aesSourceByteSlices outputs, byte.length = 8 ∧
        ∀ output ∈ byte, AesAffineTypedFormula output) ∧
      outputs.map (aesAffineActualFormulaValue assignment) =
        (aesPythonInverseExpandedList (List.ofFn (fun byte =>
          List.ofFn (fun bit => aesAffineActualFormulaValue assignment (column byte bit))))).flatten ∧
      (aesSourceByteSlices outputs).map (List.map (aesAffineActualFormulaValue assignment)) =
        aesSourceByteSlices (List.ofFn (xagApplyLinearRows aesMixInverseSourceRows
          (fun index => aesAffineActualFormulaValue assignment (aesSourceFlatten column index)))) := by
  have allTyped : ∀ index, AesAffineTypedFormula (aesSourceFlatten column index) := by
    intro index
    exact typed _ _
  have allStable : ∀ index, AesAffineStableHeap heap (aesSourceFlatten column index) := by
    intro index
    exact stable _ _
  obtain ⟨outputs,returned,count,postTyped,actual⟩ := aes_affine_mix_inverse_typed_call heap assignment
    (aesSourceFlatten column) inputsIdentity outputIdentity allTyped allStable
  have flatten : (List.ofFn (fun byte => List.ofFn (column byte))).flatten =
      List.ofFn (aesSourceFlatten column) := by rfl
  have shape := aes_affine_returned_byte_shape outputs count
  refine ⟨outputs,flatten ▸ returned,count,?_,?_,?_⟩
  · intro byte member
    refine ⟨shape.2.1 byte member,?_⟩
    intro output inside
    apply postTyped output
    rw [← shape.2.2]
    exact List.mem_flatten.mpr ⟨byte,member,inside⟩
  · have expanded := aes_python_inverse_list_all_inputs
      (fun index => aesAffineActualFormulaValue assignment (aesSourceFlatten column index))
    exact actual.trans expanded.symm
  · rw [aes_affine_actual_byte_slices,actual]

end CryptoQUBO
