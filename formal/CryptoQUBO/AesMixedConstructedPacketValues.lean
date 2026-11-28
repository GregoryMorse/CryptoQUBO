module
public import CryptoQUBO.AesMixedSourceHeapValues
public import CryptoQUBO.AesMixColumnsTypedCaller
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- One actual source dictionary and computed packet work for ALL assignments.
The packet masks/constants are obtained by flattening and serializing the
actual source rows; they are not replaced by the original mask arguments.
Typed stable input data derive the constructor execution and width guards. -/
theorem aes_affine_actual_symbolic_packet_data [DecidableEq AesAffineFrozenKey]
    (heap : Nat → List AesAffinePythonValue) (inputs : List AesAffinePythonValue)
    (masks constants : List Nat) (basis : List (Nat × Option Nat))
    (inputsIdentity : Nat) (outputIdentity : Nat → Nat)
    (typed : ∀ term ∈ inputs, AesAffineTypedFormula term)
    (stable : ∀ term ∈ inputs, AesAffineStableHeap heap term)
    (same : masks.length = constants.length) (width : basis.length = masks.length)
    (symbolic : aesAffinePythonBooleanInputs inputs = none) :
    ∃ final : AesAffineInputsState,
      aesAffineKeyedInputs aesAffineSeparatedFreeze inputs (([],[]),[]) = some final ∧
      (final.2.map Prod.fst).Nodup ∧
      final.1.1.length = inputs.length ∧ final.1.2.length = inputs.length ∧
      (∀ entry ∈ final.2, AesAffineTypedFormula entry.2 ∧
        entry.1 = aesAffineSeparatedFreeze entry.2 ∧ AesAffineStableHeap heap entry.2) ∧
      let rows := aesAffinePythonFlattenRows inputs.length final.1.1 final.1.2 masks constants
      let encoded := aesAffinePythonSerializeRows (final.2.map Prod.fst) rows
      let outputs := aesAffinePythonPackedOutputs encoded.1 encoded.2 basis final.2 inputsIdentity outputIdentity
      rows.length = masks.length ∧ encoded.1.length = masks.length ∧
      encoded.1.length = encoded.2.length ∧ basis.length = encoded.1.length ∧
      aesAffineSeparatedFullCall inputs masks constants basis inputsIdentity outputIdentity = some outputs ∧
      ∀ assignment : String → Bool,
        outputs.map (aesAffineActualFormulaValue assignment) =
          (masks.zip constants).map (fun row =>
            aesPythonAffineBoolRow (inputs.map (aesAffineActualFormulaValue assignment)) row.1 row.2) := by
  obtain ⟨final,run,unique,supports,offsets,representatives,_,_⟩ :=
    aes_affine_typed_inputs_actual_row_values heap (fun _ => false) inputs typed stable
  let rows := aesAffinePythonFlattenRows inputs.length final.1.1 final.1.2 masks constants
  let encoded := aesAffinePythonSerializeRows (final.2.map Prod.fst) rows
  let outputs := aesAffinePythonPackedOutputs encoded.1 encoded.2 basis final.2 inputsIdentity outputIdentity
  have rowLength : rows.length = masks.length := by
    simp only [rows,aesAffinePythonFlattenRows,List.length_map,List.length_zip,same,Nat.min_self]
  have encodedLength : encoded.1.length = masks.length := by
    simpa only [encoded,aesAffinePythonSerializeRows,List.length_map] using rowLength
  have guardSame : encoded.1.length = encoded.2.length := by
    simp only [encoded,aesAffinePythonSerializeRows,List.length_map]
  have guardWidth : basis.length = encoded.1.length := width.trans encodedLength.symm
  have call := aes_affine_keyed_full_call_symbolic aesAffineSeparatedFreeze inputs masks constants basis
    inputsIdentity outputIdentity final same width symbolic run
  have returned : aesAffineSeparatedFullCall inputs masks constants basis inputsIdentity outputIdentity = some outputs := by
    simpa only [aesAffineSeparatedFullCall,supports] using call.1
  refine ⟨final,run,unique,supports,offsets,?_,rowLength,encodedLength,guardSame,guardWidth,returned,?_⟩
  · intro entry member
    exact ⟨(representatives entry member).1,(representatives entry member).2.1,
      (representatives entry member).2.2.1⟩
  · intro assignment
    obtain ⟨observed,actual,values⟩ := aes_affine_typed_symbolic_full_call_values heap assignment
      inputs masks constants basis inputsIdentity outputIdentity typed stable same width symbolic
    have identical : outputs = observed := Option.some.inj (returned.symm.trans actual)
    exact (congrArg (List.map (aesAffineActualFormulaValue assignment)) identical).trans values

/-- The actual source caller for an actual returned inverse packet allocates
ONE complete tuple whose values satisfy the inverse graph on the actual input
names. The same extension satisfies the entire old/new cache and preserves
EVERY current heap name's immutable raw meaning. The constructor return is a
DATA equality, derivable from the preceding total extraction theorem; no
successful caller trace or Boolean provider is supplied. -/
theorem aes_mixed_source_constructed_inverse_graph
    [DecidableEq AesAffineFrozenKey] [DecidableEq AesMixedCompilerKey] {N : Nat}
    (heap : Nat → List AesAffinePythonValue) (roots : Fin 32 → AesAffinePythonValue)
    (original : Fin N → CurrentWffHeapShape N) (raw : Fin N → AesAffinePythonValue)
    (assignment current : String → Bool) (before : AesMixedSourceState N)
    (owner : Fin N) (index : Nat) (computedMasks computedConstants : List Nat)
    (children : List (Fin N)) (wires : List String) (rest : List (CurrentWffTokenTask N))
    (atoms : List (AesAffineFrozenKey × AesAffinePythonValue))
    (inputsIdentity : Nat) (outputIdentity : Nat → Nat)
    (rootNodes : Fin 32 → Fin N) (inputNames : Fin 32 → String)
    (typed : ∀ i, AesAffineTypedFormula (roots i))
    (stable : ∀ i, AesAffineStableHeap heap (roots i))
    (returned : aesAffineSeparatedFullCall (List.ofFn roots) aesPythonMixInverseMaskTuple
      aesPythonMixZeroTuple aesPythonMixReverseBasisTuple inputsIdentity outputIdentity =
      some (aesAffinePythonPackedOutputs computedMasks computedConstants aesPythonMixReverseBasisTuple
        atoms inputsIdentity outputIdentity))
    (tasks : before.1 = .expression owner::rest) (held : before.2.1 = none)
    (read : currentWffReadHeap original before.2.2.2.1 owner =
      .marker 23 index (aesAffineCompilerPayloadCode
        (computedMasks,computedConstants,aesPythonMixReverseBasisTuple)) children)
    (reads : List.Forall₂ (fun node wire =>
      currentWffReadHeap original before.2.2.2.1 node = .variable wire) children wires)
    (binding : List.Forall₂ (fun node entry => raw node = entry.2) children atoms)
    (packet : (aesAffinePythonPackedOutputs computedMasks computedConstants aesPythonMixReverseBasisTuple
      atoms inputsIdentity outputIdentity)[index]? = some (raw owner))
    (typedAtoms : ∀ entry ∈ atoms, AesAffineTypedFormula entry.2)
    (same : computedMasks.length = computedConstants.length)
    (basisWidth : aesPythonMixReverseBasisTuple.length = computedMasks.length)
    (bound : index < computedMasks.length)
    (rootReads : ∀ i, currentWffReadHeap original before.2.2.2.1 (rootNodes i) = .variable (inputNames i))
    (rootData : ∀ i, raw (rootNodes i) = roots i)
    (invariant : CurrentWffRegisteredCacheInvariant aesMixedCompilerRecipe aesMixedCompilerDeps before.2.2.2.2.1)
    (available : AesMixedSourceAvailable original before)
    (satisfied : CurrentWffBlockCacheSatisfied aesMixedCompilerRecipe current before.2.2.2.2.1.1)
    (meaning : AesMixedSourceHeapValues original raw assignment current before) :
    let input : AesMixedCompilerInput :=
      .inr (computedMasks,computedConstants,aesPythonMixReverseBasisTuple,wires)
    let result := currentWffRegisteredCacheStep aesMixedCompilerRecipe (aesMixedCompilerEvent input) before.2.2.2.2.1
    result.1.length = 32 ∧
      ∃ selected : String, result.1[index]? = some selected ∧
        let after : AesMixedSourceState N :=
          (rest,some (.variable selected),before.2.2.1,
            Function.update before.2.2.2.1 owner (some selected),result.2,before.2.2.2.2.2++[input])
        AesMixedSourceRun original (4+2*children.length) before after ∧
        AesMixedSourceAvailable original after ∧
        CurrentWffRegisteredCacheInvariant aesMixedCompilerRecipe aesMixedCompilerDeps after.2.2.2.2.1 ∧
        ∃ extended : String → Bool,
          (∀ wire ∈ before.2.2.2.2.1.1.2.2.2, extended wire = current wire) ∧
          CurrentWffBlockCacheSatisfied aesMixedCompilerRecipe extended after.2.2.2.2.1.1 ∧
          AesMixedSourceHeapValues original raw assignment extended after ∧
          result.1.map extended = List.ofFn (xagApplyLinearRows aesMixInverseSourceRows
            (fun i => extended (inputNames i))) ∧
          (∀ i : Fin 32, extended (result.1.getD i.val "") =
            xagApplyLinearRows aesMixInverseSourceRows (fun j => extended (inputNames j)) i) ∧
          extended selected = aesAffineActualFormulaValue assignment (raw owner) := by
  obtain ⟨observed,actual,_,_,inverseValues⟩ := aes_affine_mix_inverse_typed_call heap assignment
    roots inputsIdentity outputIdentity typed stable
  have identical : observed = aesAffinePythonPackedOutputs computedMasks computedConstants
      aesPythonMixReverseBasisTuple atoms inputsIdentity outputIdentity :=
    Option.some.inj (actual.symm.trans returned)
  rw [identical] at inverseValues
  obtain ⟨selected,selection,run,postAvailable,postInvariant,extended,frame,postSatisfied,postMeaning,packetValues,selectedValue⟩ :=
    aes_mixed_source_affine_group_heap_values original raw assignment current before owner index computedMasks
      computedConstants aesPythonMixReverseBasisTuple children wires rest atoms inputsIdentity outputIdentity
      tasks held read reads binding packet typedAtoms same basisWidth bound invariant available satisfied meaning
  let input : AesMixedCompilerInput := .inr (computedMasks,computedConstants,aesPythonMixReverseBasisTuple,wires)
  let result := currentWffRegisteredCacheStep aesMixedCompilerRecipe (aesMixedCompilerEvent input) before.2.2.2.2.1
  have inputValues : ∀ i, extended (inputNames i) = aesAffineActualFormulaValue assignment (roots i) := by
    intro i
    rw [frame (inputNames i) (aes_mixed_source_read_variable_available original before available
      (rootNodes i) (inputNames i) (rootReads i))]
    exact (meaning (rootNodes i) (inputNames i) (rootReads i)).trans
      (congrArg (aesAffineActualFormulaValue assignment) (rootData i))
  have tupleValues : result.1.map extended = List.ofFn (xagApplyLinearRows aesMixInverseSourceRows
      (fun i => extended (inputNames i))) := by
    rw [packetValues,inverseValues]
    simp_rw [inputValues]
  have count : result.1.length = 32 := by
    have observed := congrArg List.length tupleValues
    simpa only [List.length_map,List.length_ofFn] using observed
  refine ⟨count,selected,selection,run,postAvailable,postInvariant,extended,frame,
    postSatisfied,postMeaning,tupleValues,?_,selectedValue⟩
  intro i
  have within : i.val < result.1.length := by simpa only [count] using i.isLt
  have point := congrArg (fun values : List Bool => values[i.val]?) tupleValues
  change extended (result.1.getD i.val "") = _
  rw [List.getD_eq_getElem _ _ within]
  simpa only [List.getElem?_map,List.getElem?_eq_getElem within,List.getElem?_ofFn,
    dite_eq_left i.isLt,Option.map_some,Option.some.injEq] using point

end CryptoQUBO
