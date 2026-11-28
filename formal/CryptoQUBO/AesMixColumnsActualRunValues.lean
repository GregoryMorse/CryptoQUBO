module
public import CryptoQUBO.AesMixColumnsActualStepValues
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- The actual source loop preserves value in one actual final dictionary.
The dictionary extension is source DATA;its values are computed from the first
stored representatives,never supplied by a Boolean atom callback. -/
theorem aes_affine_actual_keyed_run_value [DecidableEq AesAffineFrozenKey]
    (heap : Nat → List AesAffinePythonValue) (assignment : String → Bool)
    (atoms : List (AesAffineFrozenKey × AesAffinePythonValue))
    (pending : List AesAffinePythonValue) (initial final : AesAffinePendingState)
    (proper : aesAffineHeapAtoms heap aesAffineSeparatedFreeze atoms)
    (allTyped : ∀ entry ∈ atoms, AesAffineTypedFormula entry.2)
    (typed : ∀ term ∈ pending, AesAffineTypedFormula term)
    (stable : ∀ term ∈ pending, AesAffineStableHeap heap term)
    (unique : (initial.2.map Prod.fst).Nodup)
    (covered : ∀ key ∈ initial.1.1, key ∈ initial.2.map Prod.fst)
    (extension : final.2 <+: atoms)
    (success : aesAffineKeyedRun aesAffineSeparatedFreeze pending initial = some final) :
    aesAffineStateValue final (aesAffineActualDictionaryValue assignment atoms) =
      Bool.xor (aesAffineStateValue initial (aesAffineActualDictionaryValue assignment atoms))
        ((pending.map (aesAffineActualFormulaValue assignment)).foldr Bool.xor false) := by
  suffices all : ∀ n pending, aesAffinePendingWork pending = n → ∀ initial final,
      (∀ term ∈ pending, AesAffineTypedFormula term) →
      (∀ term ∈ pending, AesAffineStableHeap heap term) →
      (initial.2.map Prod.fst).Nodup →
      (∀ key ∈ initial.1.1, key ∈ initial.2.map Prod.fst) →
      final.2 <+: atoms →
      aesAffineKeyedRun aesAffineSeparatedFreeze pending initial = some final →
      aesAffineStateValue final (aesAffineActualDictionaryValue assignment atoms) =
        Bool.xor (aesAffineStateValue initial (aesAffineActualDictionaryValue assignment atoms))
          ((pending.map (aesAffineActualFormulaValue assignment)).foldr Bool.xor false) by
    exact all _ pending rfl initial final typed stable unique covered extension success
  intro n
  induction n using Nat.strong_induction_on with
  | h n ih =>
    intro pending measured initial final typed stable unique covered extension success
    cases pending with
    | nil =>
      rw [aesAffineKeyedRun] at success
      cases success
      simp
    | cons term rest =>
      rw [aesAffineKeyedRun] at success
      split at success
      · cases success
      · rename_i flip pushed key plan
        have smaller : aesAffinePendingWork (pushed ++ rest) < n := by
          rw [← measured]
          exact aes_affine_keyed_stack_work aesAffineSeparatedFreeze term rest pushed flip key plan
        have stepFrame := aes_affine_pending_step_atoms term flip key initial unique
        have frame := aes_affine_keyed_run_atoms aesAffineSeparatedFreeze (pushed ++ rest)
          (aesAffinePendingStep term flip key initial) final stepFrame.2 success
        have keyCovered : ∀ k, key = some k → k ∈ atoms.map Prod.fst := by
          intro k same
          subst key
          have member := aes_affine_pending_step_emitted_key term flip k initial covered
          obtain ⟨entry,entryMember,equal⟩ := List.mem_map.mp member
          exact List.mem_map.mpr ⟨entry,(frame.1.trans extension).subset entryMember,equal⟩
        have firstTyped := typed term (by simp)
        have firstStable := stable term (by simp)
        obtain ⟨previous,oldPlan,_⟩ := aes_affine_keyed_plan_frame aesAffineSeparatedFreeze
          term flip pushed key plan
        have pushedTyped := aes_affine_pending_plan_typed term flip pushed previous firstTyped oldPlan
        have pushedStable := aes_affine_pending_plan_heap heap term flip pushed previous firstStable oldPlan
        have nextTyped : ∀ child ∈ pushed ++ rest, AesAffineTypedFormula child := by
          intro child member
          rcases List.mem_append.mp member with fresh | later
          · exact pushedTyped child fresh
          · exact typed child (by simp [later])
        have nextStable : ∀ child ∈ pushed ++ rest, AesAffineStableHeap heap child := by
          intro child member
          rcases List.mem_append.mp member with fresh | later
          · exact pushedStable child fresh
          · exact stable child (by simp [later])
        have next := ih _ smaller (pushed ++ rest) rfl _ final nextTyped nextStable stepFrame.2
          (aes_affine_pending_step_covered term flip key initial unique covered) extension success
        have meaning := aes_affine_actual_keyed_plan_value heap assignment atoms term flip pushed key
          firstTyped firstStable proper allTyped plan keyCovered
        rw [next,aes_affine_pending_step_value,List.map_cons,List.foldr_cons,meaning,
          List.map_append,List.foldr_append,aes_affine_actual_xor_foldr_accumulator]
        simp only [Bool.xor_assoc]

/-- The source outer loop appends the actual input values in order,with one
shared actual dictionary. Aliases,cancellations and first representatives are
retained across all input calls. -/
theorem aes_affine_actual_keyed_inputs_values [DecidableEq AesAffineFrozenKey]
    (heap : Nat → List AesAffinePythonValue) (assignment : String → Bool)
    (atoms : List (AesAffineFrozenKey × AesAffinePythonValue))
    (inputs : List AesAffinePythonValue) (initial final : AesAffineInputsState)
    (proper : aesAffineHeapAtoms heap aesAffineSeparatedFreeze atoms)
    (allTyped : ∀ entry ∈ atoms, AesAffineTypedFormula entry.2)
    (typed : ∀ term ∈ inputs, AesAffineTypedFormula term)
    (stable : ∀ term ∈ inputs, AesAffineStableHeap heap term)
    (unique : (initial.2.map Prod.fst).Nodup)
    (aligned : initial.1.1.length = initial.1.2.length)
    (extension : final.2 <+: atoms)
    (success : aesAffineKeyedInputs aesAffineSeparatedFreeze inputs initial = some final) :
    aesAffineInputRowsValue final (aesAffineActualDictionaryValue assignment atoms) =
      aesAffineInputRowsValue initial (aesAffineActualDictionaryValue assignment atoms) ++
        inputs.map (aesAffineActualFormulaValue assignment) := by
  induction inputs generalizing initial with
  | nil =>
    simp only [aesAffineKeyedInputs,Option.some.injEq] at success
    subst final
    simp
  | cons input rest ih =>
    simp only [aesAffineKeyedInputs] at success
    cases run : aesAffineKeyedRun aesAffineSeparatedFreeze [input] ((∅,false),initial.2) with
    | none => simp [run] at success
    | some result =>
      simp only [run,bind,Option.bind] at success
      have firstTyped : ∀ term ∈ [input], AesAffineTypedFormula term := by
        intro term member
        have same : term = input := by simpa using member
        subst term
        exact typed input (by simp)
      have firstStable : ∀ term ∈ [input], AesAffineStableHeap heap term := by
        intro term member
        have same : term = input := by simpa using member
        subst term
        exact stable input (by simp)
      have frame := aes_affine_keyed_run_atoms aesAffineSeparatedFreeze [input]
        ((∅,false),initial.2) result unique run
      have later := aes_affine_keyed_inputs_atoms aesAffineSeparatedFreeze rest
        ((initial.1.1 ++ [result.1.1],initial.1.2 ++ [result.1.2]),result.2) final frame.2 success
      have meaning := aes_affine_actual_keyed_run_value heap assignment atoms [input]
        ((∅,false),initial.2) result proper allTyped firstTyped firstStable unique (by simp)
        (later.1.trans extension) run
      have inputValue : aesAffineStateValue result (aesAffineActualDictionaryValue assignment atoms) =
          aesAffineActualFormulaValue assignment input := by
        simpa [aes_affine_empty_state_value] using meaning
      have nextAligned : (initial.1.1 ++ [result.1.1]).length =
          (initial.1.2 ++ [result.1.2]).length := by simp [aligned]
      have next := ih _ (fun term member => typed term (by simp [member]))
        (fun term member => stable term (by simp [member])) frame.2 nextAligned success
      rw [next,aes_affine_input_rows_append _ result _ aligned,inputValue]
      simp [List.append_assoc]

/-- Typed actual inputs and a stable source heap DERIVE execution,actual
representative values,exact input rows and every flattened affine row value.
No successful run,atom valuation or Boolean evaluation certificate is supplied. -/
theorem aes_affine_typed_inputs_actual_row_values [DecidableEq AesAffineFrozenKey]
    (heap : Nat → List AesAffinePythonValue) (assignment : String → Bool)
    (inputs : List AesAffinePythonValue)
    (typed : ∀ term ∈ inputs, AesAffineTypedFormula term)
    (stable : ∀ term ∈ inputs, AesAffineStableHeap heap term) :
    ∃ final : AesAffineInputsState,
      aesAffineKeyedInputs aesAffineSeparatedFreeze inputs (([],[]),[]) = some final ∧
      (final.2.map Prod.fst).Nodup ∧
      final.1.1.length = inputs.length ∧ final.1.2.length = inputs.length ∧
      (∀ entry ∈ final.2,
        AesAffineTypedFormula entry.2 ∧ entry.1 = aesAffineSeparatedFreeze entry.2 ∧
        AesAffineStableHeap heap entry.2 ∧
        aesAffineActualDictionaryValue assignment final.2 entry.1 = aesAffineActualFormulaValue assignment entry.2 ∧
        ∀ fuel, aesAffinePythonWork entry.2 ≤ fuel →
          aesAffineWffValueFuel assignment fuel entry.2 =
            some (aesAffineActualDictionaryValue assignment final.2 entry.1)) ∧
      aesAffineInputRowsValue final (aesAffineActualDictionaryValue assignment final.2) =
        inputs.map (aesAffineActualFormulaValue assignment) ∧
      ∀ masks constants : List Nat,
        (aesAffinePythonFlattenRows inputs.length final.1.1 final.1.2 masks constants).map
          (fun row => decide (aesAffineNatRowResidual row
            (aesAffineActualDictionaryValue assignment final.2) ≠ 0)) =
        (masks.zip constants).map (fun row =>
          aesPythonAffineBoolRow (inputs.map (aesAffineActualFormulaValue assignment)) row.1 row.2) := by
  obtain ⟨final,run,unique,representatives⟩ :=
    aes_affine_typed_inputs_actual_representatives heap assignment inputs typed stable
  have proper : aesAffineHeapAtoms heap aesAffineSeparatedFreeze final.2 := by
    intro entry member
    exact ⟨(representatives entry member).2.1,(representatives entry member).2.2.1⟩
  have allTyped : ∀ entry ∈ final.2, AesAffineTypedFormula entry.2 := by
    intro entry member
    exact (representatives entry member).1
  have lengths := aes_affine_keyed_inputs_lengths aesAffineSeparatedFreeze inputs (([],[]),[]) final run
  have supports : final.1.1.length = inputs.length := by simpa using lengths.1
  have constants : final.1.2.length = inputs.length := by simpa using lengths.2
  have aligned : final.1.1.length = final.1.2.length := supports.trans constants.symm
  have values := aes_affine_actual_keyed_inputs_values heap assignment final.2 inputs (([],[]),[]) final
    proper allTyped typed stable (by simp) rfl List.prefix_rfl run
  have actual : aesAffineInputRowsValue final (aesAffineActualDictionaryValue assignment final.2) =
      inputs.map (aesAffineActualFormulaValue assignment) := by
    simpa [aesAffineInputRowsValue] using values
  refine ⟨final,run,unique,supports,constants,representatives,actual,?_⟩
  intro masks constants
  have rows := aes_affine_flattened_rows_values final (aesAffineActualDictionaryValue assignment final.2)
    masks constants aligned
  simpa only [supports,actual] using rows

/-- The raw signed dispatcher agrees with the accepted constructor row on
its explicit nonnegative mask/constant domain. Signed dispatcher semantics
outside this domain are retained;no unrestricted cast claim is inferred. -/
theorem aes_affine_actual_affine_nat_row (bits : List Bool) (mask constant : Nat) :
    aesAffineValueAffineRow bits (Int.ofNat mask) (Int.ofNat constant) =
      aesPythonAffineBoolRow bits mask constant := by
  have selected : ∀ position : Nat,
      decide (Int.land (Int.ofNat mask) (1 <<< (position : Int)) ≠ 0) =
        decide (mask &&& (1 <<< position) ≠ 0) := by
    intro position
    rw [show (1 : Int) <<< (position : Int) = Int.ofNat (1 <<< position) from
      Int.shiftLeft_natCast 1 position]
    change decide (Int.ofNat (mask &&& (1 <<< position)) ≠ 0) = _
    simp
  have boolean : ∀ bit : Bool, bit.toNat = aesPythonBoolToNat bit := by
    intro bit
    cases bit <;> rfl
  simp only [aesAffineValueAffineRow,selected,boolean,aesPythonAffineBoolRow,
    aesPythonSelectedBoolSum]
  change decide (Int.ofNat (constant ^^^ _) ≠ 0) = _
  simp

/-- Ordered parity agrees with the accepted support-set fold when actual keys
are unique. No duplicate cancellation premise is supplied by a caller. -/
theorem aes_affine_actual_nodup_list_parity [DecidableEq AesAffineFrozenKey] (keys : List AesAffineFrozenKey)
    (unique : keys.Nodup) (value : AesAffineFrozenKey → Bool) :
    (keys.map value).foldr Bool.xor false = aesAffineFrozenParity keys.toFinset value := by
  have := currentXorCommutative
  have := currentXorAssociative
  induction keys with
  | nil => rfl
  | cons key rest ih =>
    have absent : key ∉ rest.toFinset := by simpa using (List.nodup_cons.mp unique).1
    simp only [List.map_cons,List.foldr_cons,List.toFinset_cons,aesAffineFrozenParity,
      Finset.fold_insert absent]
    exact congrArg (Bool.xor (value key)) (ih unique.tail)

/-- Existing exact mask decode supplies the selected support. This connects
actual ordered atom positions to the accepted support-set parity. -/
theorem aes_affine_actual_position_mask_row [DecidableEq AesAffineFrozenKey]
    (keys : List AesAffineFrozenKey) (unique : keys.Nodup)
    (support : Finset AesAffineFrozenKey) (covered : ∀ key ∈ support, key ∈ keys)
    (value : AesAffineFrozenKey → Bool) (constant : Nat) :
    aesPythonAffineBoolRow (keys.map value) (aesAffinePythonPositionMask keys support) constant =
      decide (aesAffineNatRowResidual (support,constant) value ≠ 0) := by
  let mask := aesAffinePythonPositionMask keys support
  let positions := (List.range keys.length).filter (fun index => mask.testBit index)
  have bounded : ∀ index ∈ positions, index < keys.length := by
    intro index member
    exact List.mem_range.mp (List.mem_filter.mp member).1
  have decodedUnique : (aesAffinePythonPositionDecode keys mask).Nodup := by
    apply List.Nodup.map_on _ (List.nodup_range.filter _)
    intro first firstMember second secondMember same
    have firstBound := bounded first firstMember
    have secondBound := bounded second secondMember
    rw [List.getD_eq_getElem _ _ firstBound,List.getD_eq_getElem _ _ secondBound] at same
    exact unique.getElem_inj.mp same
  have mapped : positions.map (fun index => (keys.map value).getD index false) =
      (aesAffinePythonPositionDecode keys mask).map value := by
    simp only [aesAffinePythonPositionDecode,List.map_map,Function.comp_def]
    apply List.map_congr_left
    intro index member
    have bound := bounded index member
    have mappedBound : index < (keys.map value).length := by simpa only [List.length_map] using bound
    rw [List.getD_eq_getElem _ _ mappedBound,List.getElem_map,List.getD_eq_getElem _ _ bound]
  have selector : ∀ index : Nat, decide (mask &&& (1 <<< index) ≠ 0) = mask.testBit index := by
    intro index
    rw [Nat.shiftLeft_eq,Nat.one_mul,Nat.and_two_pow]
    cases mask.testBit index <;> simp
  have sumMod := aes_affine_bool_list_sum_mod
    (positions.map (fun index => (keys.map value).getD index false))
  have parity : (positions.map (fun index => (keys.map value).getD index false)).foldr Bool.xor false =
      aesAffineFrozenParity support value := by
    rw [mapped,aes_affine_actual_nodup_list_parity _ decodedUnique value,
      aes_affine_position_mask_decode keys unique support covered]
  rw [parity] at sumMod
  simp only [List.map_map,Function.comp_def] at sumMod
  unfold aesPythonAffineBoolRow aesPythonSelectedBoolSum
  simp only [List.length_map]
  change decide (constant ^^^ (((List.range keys.length).filter
    (fun index => decide (mask &&& (1 <<< index) ≠ 0))).map
      (fun index => aesPythonBoolToNat ((keys.map value).getD index false))).sum % 2 ≠ 0) = _
  simp only [selector]
  rw [sumMod]
  rfl

/-- Every actual packed tag23 output has the source row value on the actual
recursively evaluated representative formulas. Both length guards and every
index are derived. Allocation identities are observations,not freshness. -/
theorem aes_affine_actual_packed_output_values
    (assignment : String → Bool) (masks constants : List Nat)
    (basis : List (Nat × Option Nat)) (atoms : List (AesAffineFrozenKey × AesAffinePythonValue))
    (inputsIdentity : Nat) (outputIdentity : Nat → Nat)
    (same : masks.length = constants.length) (width : basis.length = masks.length)
    (typed : ∀ entry ∈ atoms, AesAffineTypedFormula entry.2) :
    (aesAffinePythonPackedOutputs masks constants basis atoms inputsIdentity outputIdentity).map
      (aesAffineActualFormulaValue assignment) =
      (List.range masks.length).map (fun index =>
        aesPythonAffineBoolRow (atoms.map (fun entry => aesAffineActualFormulaValue assignment entry.2))
          (masks.getD index 0) (constants.getD index 0)) := by
  have numericMasks : aesAffineNumericSequence (aesAffinePythonNatTuple masks) =
      some (masks.map Int.ofNat) := by
    simpa [aesAffinePythonNatTuple,List.map_map,Function.comp_def] using
      aes_affine_value_numeric_sequence_of_ints (masks.map Int.ofNat)
  have numericConstants : aesAffineNumericSequence (aesAffinePythonNatTuple constants) =
      some (constants.map Int.ofNat) := by
    simpa [aesAffinePythonNatTuple,List.map_map,Function.comp_def] using
      aes_affine_value_numeric_sequence_of_ints (constants.map Int.ofNat)
  unfold aesAffinePythonPackedOutputs
  simp only [List.map_map,Function.comp_def]
  apply List.map_congr_left
  intro index member
  have bound := List.mem_range.mp member
  have constantBound : index < constants.length := by omega
  let specification := AesAffinePythonValue.tuple
    [aesAffinePythonNatTuple masks,aesAffinePythonNatTuple constants,aesAffinePythonBasisTuple basis]
  let args := AesAffinePythonValue.list inputsIdentity (atoms.map Prod.snd)
  let root := AesAffinePythonValue.list (outputIdentity index)
    [.integer 23,.integer (Int.ofNat index),specification,args]
  have domain : AesAffineMarkerDomain (atoms.map Prod.snd).length 23 index specification := by
    refine .affine _ _ _ _ _ _ (masks.map Int.ofNat) (constants.map Int.ofNat)
      (basis.map (fun row => .tuple [.integer (Int.ofNat row.1),
        match row.2 with | none => .none | some pivot => .integer (Int.ofNat pivot)]))
      rfl numericMasks numericConstants rfl ?_ ?_ ?_
    · simpa only [List.length_map] using same
    · simpa only [List.length_map] using width
    · simpa only [List.length_map] using bound
  have children : ∀ child ∈ atoms.map Prod.snd, AesAffineTypedFormula child := by
    intro child inside
    obtain ⟨entry,entryMember,rfl⟩ := List.mem_map.mp inside
    exact typed entry entryMember
  have meaning := aes_affine_actual_marker_value assignment root specification args 23 index
    (atoms.map Prod.snd) rfl rfl domain children
  have lookupMasks : (masks.map Int.ofNat)[index]? = some (Int.ofNat masks[index]) := by
    simp [bound]
  have lookupConstants : (constants.map Int.ofNat)[index]? = some (Int.ofNat constants[index]) := by
    simp [constantBound]
  simp only [aesAffineMarkerValue,specification,aesAffineValueSequence,numericMasks,numericConstants,
    aesAffinePythonBasisTuple,bind,Option.bind,List.length_map,same,width,ne_eq,
    not_true_eq_false,or_self,ite_false,lookupMasks,lookupConstants,pure] at meaning
  have value := Option.some.inj meaning
  rw [aes_affine_actual_affine_nat_row] at value
  simpa only [root,specification,args,List.map_map,Function.comp_def,
    List.getD_eq_getElem _ _ bound,List.getD_eq_getElem _ _ constantBound] using value

/-- Serialized masks recover exactly the actual support-row values. All
key uniqueness/coverage assumptions are source DATA and are discharged by the
constructor theorem below;actual atom values are reconstructed from data. -/
theorem aes_affine_actual_serialized_output_values [DecidableEq AesAffineFrozenKey]
    (heap : Nat → List AesAffinePythonValue) (assignment : String → Bool)
    (atoms : List (AesAffineFrozenKey × AesAffinePythonValue))
    (rows : List (Finset AesAffineFrozenKey × Nat)) (basis : List (Nat × Option Nat))
    (inputsIdentity : Nat) (outputIdentity : Nat → Nat)
    (unique : (atoms.map Prod.fst).Nodup)
    (proper : aesAffineHeapAtoms heap aesAffineSeparatedFreeze atoms)
    (typed : ∀ entry ∈ atoms, AesAffineTypedFormula entry.2)
    (covered : ∀ row ∈ rows, ∀ key ∈ row.1, key ∈ atoms.map Prod.fst)
    (width : basis.length = rows.length) :
    let encoded := aesAffinePythonSerializeRows (atoms.map Prod.fst) rows
    (aesAffinePythonPackedOutputs encoded.1 encoded.2 basis atoms inputsIdentity outputIdentity).map
      (aesAffineActualFormulaValue assignment) =
      rows.map (fun row => decide (aesAffineNatRowResidual row
        (aesAffineActualDictionaryValue assignment atoms) ≠ 0)) := by
  have atomValues : atoms.map (fun entry => aesAffineActualFormulaValue assignment entry.2) =
      (atoms.map Prod.fst).map (aesAffineActualDictionaryValue assignment atoms) := by
    simp only [List.map_map,Function.comp_def]
    apply List.map_congr_left
    intro entry member
    have aligned := proper entry member
    have present : aesAffineSeparatedFreeze entry.2 ∈ atoms.map Prod.fst :=
      List.mem_map.mpr ⟨entry,member,aligned.1⟩
    rw [aligned.1]
    exact (aes_affine_actual_dictionary_covered heap assignment atoms entry.2
      (typed entry member) aligned.2 proper typed present).symm
  have packed := aes_affine_actual_packed_output_values assignment
    (rows.map (fun row => aesAffinePythonPositionMask (atoms.map Prod.fst) row.1))
    (rows.map Prod.snd) basis atoms inputsIdentity outputIdentity
    (by simp) (by simpa using width) typed
  rw [atomValues] at packed
  change (aesAffinePythonPackedOutputs _ _ _ _ _ _).map _ = _
  simp only [aesAffinePythonSerializeRows]
  rw [packed]
  apply List.ext_getElem
  · simp
  · intro index firstBound secondBound
    have bound : index < rows.length := by simpa using secondBound
    have maskBound : index < (rows.map (fun row =>
        aesAffinePythonPositionMask (atoms.map Prod.fst) row.1)).length := by
      simpa only [List.length_map] using bound
    have constantBound : index < (rows.map Prod.snd).length := by
      simpa only [List.length_map] using bound
    simp only [List.getElem_map,List.getElem_range]
    rw [List.getD_eq_getElem _ _ maskBound,List.getD_eq_getElem _ _ constantBound]
    simp only [List.getElem_map]
    exact aes_affine_actual_position_mask_row (atoms.map Prod.fst) unique rows[index].1
      (covered rows[index] (List.getElem_mem bound)) (aesAffineActualDictionaryValue assignment atoms)
      rows[index].2

/-- The actual corrected SYMBOLIC constructor returns actual packed formulas
with exactly the source affine row values on actual recursive input values.
Typed inputs/stable heap derive execution,representatives,key coverage and all
serialization facts. Physical caller membership/allocation remain separate. -/
theorem aes_affine_typed_symbolic_full_call_values [DecidableEq AesAffineFrozenKey]
    (heap : Nat → List AesAffinePythonValue) (assignment : String → Bool)
    (inputs : List AesAffinePythonValue) (masks constants : List Nat)
    (basis : List (Nat × Option Nat)) (inputsIdentity : Nat) (outputIdentity : Nat → Nat)
    (typed : ∀ term ∈ inputs, AesAffineTypedFormula term)
    (stable : ∀ term ∈ inputs, AesAffineStableHeap heap term)
    (same : masks.length = constants.length) (width : basis.length = masks.length)
    (symbolic : aesAffinePythonBooleanInputs inputs = none) :
    ∃ outputs : List AesAffinePythonValue,
      aesAffineSeparatedFullCall inputs masks constants basis inputsIdentity outputIdentity = some outputs ∧
      outputs.map (aesAffineActualFormulaValue assignment) =
        (masks.zip constants).map (fun row =>
          aesPythonAffineBoolRow (inputs.map (aesAffineActualFormulaValue assignment)) row.1 row.2) := by
  obtain ⟨final,run,unique,supports,offsets,representatives,actual,rowsValue⟩ :=
    aes_affine_typed_inputs_actual_row_values heap assignment inputs typed stable
  let rows := aesAffinePythonFlattenRows inputs.length final.1.1 final.1.2 masks constants
  let encoded := aesAffinePythonSerializeRows (final.2.map Prod.fst) rows
  let outputs := aesAffinePythonPackedOutputs encoded.1 encoded.2 basis final.2 inputsIdentity outputIdentity
  have shape := aes_affine_keyed_full_call_symbolic aesAffineSeparatedFreeze inputs masks constants basis
    inputsIdentity outputIdentity final same width symbolic run
  have returned : aesAffineSeparatedFullCall inputs masks constants basis inputsIdentity outputIdentity =
      some outputs := by
    simpa only [aesAffineSeparatedFullCall,supports] using shape.1
  have proper : aesAffineHeapAtoms heap aesAffineSeparatedFreeze final.2 := by
    intro entry member
    exact ⟨(representatives entry member).2.1,(representatives entry member).2.2.1⟩
  have allTyped : ∀ entry ∈ final.2, AesAffineTypedFormula entry.2 := by
    intro entry member
    exact (representatives entry member).1
  have allCovered := aes_affine_keyed_inputs_covered aesAffineSeparatedFreeze inputs (([],[]),[]) final
    (by simp) (by simp) run
  have covered : ∀ row ∈ rows, ∀ key ∈ row.1, key ∈ final.2.map Prod.fst := by
    have complete := aes_affine_flattened_rows_covered final masks constants allCovered
    simpa only [supports] using complete
  have rowLength : rows.length = masks.length := by
    simp only [rows,aesAffinePythonFlattenRows,List.length_map,List.length_zip,same,Nat.min_self]
  have values := aes_affine_actual_serialized_output_values heap assignment final.2 rows basis
    inputsIdentity outputIdentity unique proper allTyped covered (width.trans rowLength.symm)
  exact ⟨outputs,returned,values.trans (rowsValue masks constants)⟩

/-- Successful source Boolean detection contains exactly the original Bool
leaves;no numerical or textual leaf is coerced into this shortcut. -/
theorem aes_affine_actual_boolean_inputs (inputs : List AesAffinePythonValue) (bits : List Bool)
    (decoded : aesAffinePythonBooleanInputs inputs = some bits) :
    inputs = bits.map AesAffinePythonValue.boolean := by
  induction inputs generalizing bits with
  | nil =>
    have same : ([] : List Bool) = bits := by simpa [aesAffinePythonBooleanInputs] using decoded
    subst bits
    rfl
  | cons input rest ih =>
    cases input with
    | boolean bit =>
      have frame : aesAffinePythonBooleanInputs (.boolean bit :: rest) =
          (aesAffinePythonBooleanInputs rest).map (fun tailBits => bit :: tailBits) := by
        simp only [aesAffinePythonBooleanInputs,List.mapM_cons,Option.map_eq_bind,
          Function.comp_def,bind,Option.bind,pure]
      have result := frame.symm.trans decoded
      cases tail : aesAffinePythonBooleanInputs rest with
      | none => simp [tail] at result
      | some tailBits =>
        have same : bit :: tailBits = bits := by
          simpa only [tail,Option.map_some,Option.some.injEq] using result
        subst bits
        rw [ih tailBits tail]
        rfl
    | integer value => simp [aesAffinePythonBooleanInputs] at decoded
    | text name => simp [aesAffinePythonBooleanInputs] at decoded
    | none => simp [aesAffinePythonBooleanInputs] at decoded
    | tuple fields => simp [aesAffinePythonBooleanInputs] at decoded
    | list identity fields => simp [aesAffinePythonBooleanInputs] at decoded

/-- Both actual source branches have the complete affine value relation.
Root syntax and stable heap derive all symbolic execution and atom values;
Boolean detection derives its own actual leaf list. The same two source length
guards are retained. This does not assert physical caller/fresh allocation. -/
theorem aes_affine_typed_full_call_values [DecidableEq AesAffineFrozenKey]
    (heap : Nat → List AesAffinePythonValue) (assignment : String → Bool)
    (inputs : List AesAffinePythonValue) (masks constants : List Nat)
    (basis : List (Nat × Option Nat)) (inputsIdentity : Nat) (outputIdentity : Nat → Nat)
    (typed : ∀ term ∈ inputs, AesAffineTypedFormula term)
    (stable : ∀ term ∈ inputs, AesAffineStableHeap heap term)
    (same : masks.length = constants.length) (width : basis.length = masks.length) :
    ∃ outputs : List AesAffinePythonValue,
      aesAffineSeparatedFullCall inputs masks constants basis inputsIdentity outputIdentity = some outputs ∧
      outputs.map (aesAffineActualFormulaValue assignment) =
        (masks.zip constants).map (fun row =>
          aesPythonAffineBoolRow (inputs.map (aesAffineActualFormulaValue assignment)) row.1 row.2) := by
  cases decoded : aesAffinePythonBooleanInputs inputs with
  | none =>
    exact aes_affine_typed_symbolic_full_call_values heap assignment inputs masks constants basis
      inputsIdentity outputIdentity typed stable same width decoded
  | some bits =>
    have observedSyntax := aes_affine_actual_boolean_inputs inputs bits decoded
    subst inputs
    let values := (List.range masks.length).map (fun index =>
      aesPythonAffineBoolRow bits (masks.getD index 0) (constants.getD index 0))
    refine ⟨values.map AesAffinePythonValue.boolean,?_,?_⟩
    · rw [aesAffineSeparatedFullCall,aes_affine_keyed_full_call_bool]
      simp only [aesPythonAffineBoolCall,same,width,ne_eq,not_true_eq_false,ite_false,Option.map_some]
      simp only [values,same]
    · simp only [List.map_map,Function.comp_def,aes_affine_actual_boolean_value,List.map_id_fun',id_eq]
      apply List.ext_getElem
      · simp only [values,List.length_map,List.length_range,List.length_zip,same,Nat.min_self]
      · intro index firstBound secondBound
        have bound : index < masks.length := by simpa only [values,List.length_map,List.length_range] using firstBound
        have constantBound : index < constants.length := by omega
        simp only [values,List.getElem_map,List.getElem_range,List.getElem_zip,
          List.getD_eq_getElem _ _ bound,List.getD_eq_getElem _ _ constantBound]

end CryptoQUBO
