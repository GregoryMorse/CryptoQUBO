module
public import CryptoQUBO.AesMixedCallerReverseProjection
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option maxRecDepth 10000
namespace CryptoQUBO

set_option linter.unusedVariables false in
/-- Derive the actual constructor dictionary, finite computed packet and BOTH
guards, then bind that SAME packet to an actual caller in ANY valid prior
source/cache context. The selected raw cell is DATA; its successful packet
lookup follows from the derived width. No constructor return, offset vector,
source run or new cache/provider witness is supplied. Prior source invariants
are explicit, as required for composition after already compiled children.
The caller preserves the ENTIRE cache and every heap meaning with one extension
and proves the full original-input inverse graph. Exact logged target names
feed the literal stream and ONE protected target-block reconstruction. Existing
ordinary source rows must still be bound to retained relations before claiming
full-context projection, QUBO energies or physical/four-column execution. -/
theorem aes_mixed_constructed_inverse_caller_projection
    [DecidableEq AesAffineFrozenKey] [DecidableEq AesMixedCompilerKey]
    {α β : Type} [LinearOrder α] [LinearOrder β]
    (variableScore : List (Nat × (Finset String × Bool)) → String → α)
    (pivotScore : List (Nat × (Finset String × Bool)) → String →
      (Nat × (Finset String × Bool)) → β)
    (order : LinearOrder String) (preferences : Nat → Option String)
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
      ∃ computedMasks : Fin 32 → Nat, ∃ computedConstants : Fin 32 → Bool,
        let rows := aesAffinePythonFlattenRows 32 final.1.1 final.1.2
          aesPythonMixInverseMaskTuple aesPythonMixZeroTuple
        let encoded := aesAffinePythonSerializeRows (final.2.map Prod.fst) rows
        encoded.1 = List.ofFn computedMasks ∧
        encoded.2 = List.ofFn (fun i => aesPythonBoolToNat (computedConstants i)) ∧
        encoded.1.length = 32 ∧ encoded.1.length = encoded.2.length ∧
        aesPythonMixReverseBasisTuple.length = encoded.1.length ∧
        let packet := aesAffinePythonPackedOutputs (List.ofFn computedMasks)
          (List.ofFn (fun i => aesPythonBoolToNat (computedConstants i)))
          aesPythonMixReverseBasisTuple final.2 inputsIdentity outputIdentity
        packet.length = 32 ∧
        aesAffineSeparatedFullCall (List.ofFn roots) aesPythonMixInverseMaskTuple aesPythonMixZeroTuple
          aesPythonMixReverseBasisTuple inputsIdentity outputIdentity = some packet ∧
        (∀ assignment : String → Bool, packet.map (aesAffineActualFormulaValue assignment) =
          List.ofFn (xagApplyLinearRows aesMixInverseSourceRows
            (fun i => aesAffineActualFormulaValue assignment (roots i)))) ∧
        ∀ (N : Nat) (original : Fin N → CurrentWffHeapShape N) (raw : Fin N → AesAffinePythonValue)
          (assignment current : String → Bool) (before : AesMixedSourceState N)
          (owner : Fin N) (index : Nat) (children : List (Fin N)) (wires : List String)
          (rest : List (CurrentWffTokenTask N)) (rootNodes : Fin 32 → Fin N)
          (inputNames : Fin 32 → String)
          (tasks : before.1 = .expression owner::rest) (held : before.2.1 = none)
          (read : currentWffReadHeap original before.2.2.2.1 owner =
            .marker 23 index (aesAffineCompilerPayloadCode (List.ofFn computedMasks,
              List.ofFn (fun i => aesPythonBoolToNat (computedConstants i)),aesPythonMixReverseBasisTuple)) children)
          (reads : List.Forall₂ (fun node wire =>
            currentWffReadHeap original before.2.2.2.1 node = .variable wire) children wires)
          (binding : List.Forall₂ (fun node entry => raw node = entry.2) children final.2)
          (packetData : raw owner = packet.getD index (.boolean false)) (bound : index < 32)
          (rootReads : ∀ i, currentWffReadHeap original before.2.2.2.1 (rootNodes i) = .variable (inputNames i))
          (rootData : ∀ i, raw (rootNodes i) = roots i)
          (invariant : CurrentWffRegisteredCacheInvariant aesMixedCompilerRecipe aesMixedCompilerDeps before.2.2.2.2.1)
          (available : AesMixedSourceAvailable original before)
          (satisfied : CurrentWffBlockCacheSatisfied aesMixedCompilerRecipe current before.2.2.2.2.1.1)
          (meaning : AesMixedSourceHeapValues original raw assignment current before),
          let key : AesAffineCompilerKey := (List.ofFn computedMasks,
            List.ofFn (fun i => aesPythonBoolToNat (computedConstants i)),aesPythonMixReverseBasisTuple,wires)
          let input : AesMixedCompilerInput := .inr key
          let result := currentWffRegisteredCacheStep aesMixedCompilerRecipe
            (aesMixedCompilerEvent input) before.2.2.2.2.1
          result.1.length = 32 ∧ (result.1,key) ∈ aesMixedAffineGroups result.2.1.1 ∧
          (∃ selected : String, result.1[index]? = some selected ∧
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
              extended selected = aesAffineActualFormulaValue assignment (raw owner)) ∧
          ∀ (referenced protectedNames : List String) (relations : List CurrentAffineRetainedRelation)
            (value : String → Bool),
            let outputs := fun i : Fin 32 => result.1.getD i.val ""
            let inputs := fun i : Fin wires.length => wires.getD i.val ""
            let beforeRows := currentAffineSourceExpandedRows outputs inputs computedMasks computedConstants
              aesSourceMixForwardMasks
            let hidden := currentAffineRetainedHidden [result.1] referenced protectedNames relations
            let projected := currentAffineSparseRun variableScore pivotScore hidden.toFinset (currentAffineSparseInit beforeRows)
            (currentAffineProjectedTruth
              (aesAffineReverseSourceOpcodes outputs inputs computedMasks computedConstants) value ↔
              result.1.map value = aesMixedCompilerRecipe.2.2 value (.inr key)) ∧
            ((currentAffineRetainedTruth relations value ∧
              currentAffineProjectedTruth (currentAffineProjectedReturn order preferences projected.2) value) ↔
              ∃ reconstruction, (∀ name, name ∉ hidden → reconstruction name = value name) ∧
                (∀ name, name ∈ protectedNames → reconstruction name = value name) ∧
                currentAffineRetainedTruth relations reconstruction ∧
                result.1.map reconstruction = aesMixedCompilerRecipe.2.2 reconstruction (.inr key)) := by
  obtain ⟨final,run,unique,supports,offsets,representatives,computedMasks,computedConstants,
    maskData,offsetData,count,same,width,returned,values⟩ :=
    aes_affine_inverse_packet_computed_vectors heap roots inputsIdentity outputIdentity typed stable symbolic
  let packet := aesAffinePythonPackedOutputs (List.ofFn computedMasks)
    (List.ofFn (fun i => aesPythonBoolToNat (computedConstants i)))
    aesPythonMixReverseBasisTuple final.2 inputsIdentity outputIdentity
  rw [maskData,offsetData] at returned values
  have packetLength : packet.length = 32 := by
    have lengths := congrArg List.length (values (fun _ => false))
    simpa only [List.length_map,List.length_ofFn] using lengths
  refine ⟨final,run,unique,supports,offsets,representatives,computedMasks,computedConstants,
    maskData,offsetData,count,same,width,packetLength,returned,values,?_⟩
  intro N original raw assignment current before owner index children wires rest rootNodes inputNames
    tasks held read reads binding packetData bound rootReads rootData invariant available satisfied meaning
  have within : index < packet.length := by simpa only [packetLength] using bound
  have selectedPacket : packet[index]? = some (raw owner) := by
    rw [List.getElem?_eq_getElem within,packetData,List.getD_eq_getElem _ _ within]
  have caller := aes_mixed_source_constructed_inverse_graph heap roots original raw assignment current
    before owner index (List.ofFn computedMasks)
    (List.ofFn (fun i => aesPythonBoolToNat (computedConstants i))) children wires rest final.2
    inputsIdentity outputIdentity rootNodes inputNames typed stable returned tasks held read reads binding
    selectedPacket (fun entry member => (representatives entry member).1)
    (by simp only [List.length_ofFn]) (by rfl) (by simpa only [List.length_ofFn] using bound)
    rootReads rootData invariant available satisfied meaning
  have coverage (nodes : List (Fin N)) (names : List String)
      (pairs : List.Forall₂ (fun node wire =>
        currentWffReadHeap original before.2.2.2.1 node = .variable wire) nodes names) :
      ∀ wire ∈ names, wire ∈ before.2.2.2.2.1.1.2.2.2 := by
    induction pairs with
    | nil => simp
    | @cons node wire nodes names equal tail ih =>
      intro name member
      rcases List.mem_cons.mp member with same | inside
      · subst name
        exact aes_mixed_source_read_variable_available original before available node wire equal
      · exact ih name inside
  have inputAvailable : wires.toFinset ⊆ before.2.2.2.2.1.1.2.2.2 := by
    intro wire member
    exact coverage children wires reads wire (List.mem_toFinset.mp member)
  have logged := aes_mixed_affine_step_group before.2.2.2.2.1
    (List.ofFn computedMasks,List.ofFn (fun i => aesPythonBoolToNat (computedConstants i)),
      aesPythonMixReverseBasisTuple,wires) invariant inputAvailable
  refine ⟨caller.1,logged.1,caller.2,?_⟩
  intro referenced protectedNames relations value
  let key : AesAffineCompilerKey := (List.ofFn computedMasks,
    List.ofFn (fun i => aesPythonBoolToNat (computedConstants i)),aesPythonMixReverseBasisTuple,wires)
  let result := currentWffRegisteredCacheStep aesMixedCompilerRecipe
    (aesMixedCompilerEvent (.inr key)) before.2.2.2.2.1
  let outputs := fun i : Fin 32 => result.1.getD i.val ""
  let inputs := fun i : Fin wires.length => wires.getD i.val ""
  have tuple {n : Nat} (names : List String) (length : names.length = n) :
      List.ofFn (fun i : Fin n => names.getD i.val "") = names := by
    apply List.ext_getElem
    · simpa only [List.length_ofFn] using length.symm
    · intro index leftBound rightBound
      simp only [List.getElem_ofFn]
      exact List.getD_eq_getElem _ _ rightBound
  have outTuple : List.ofFn outputs = result.1 := tuple _ caller.1
  have inTuple : List.ofFn inputs = wires := tuple _ rfl
  have stream := aes_affine_reverse_source_stream_cache outputs inputs computedMasks computedConstants value
  rw [outTuple,inTuple] at stream
  have projected := aes_affine_computed_reverse_projected_cache variableScore pivotScore order preferences
    [result.1] referenced protectedNames relations outputs inputs computedMasks computedConstants value
  dsimp only at projected ⊢
  rw [outTuple,inTuple] at projected
  exact ⟨stream,projected⟩

end CryptoQUBO
