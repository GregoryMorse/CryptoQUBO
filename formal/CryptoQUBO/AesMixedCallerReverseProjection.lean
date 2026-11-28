module
public import CryptoQUBO.AesMixedReverseSourceStream
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option maxRecDepth 10000
namespace CryptoQUBO

/-- Derive the actual initial allocation log, rather than supplying extracted
group shape. Child-variable reads create no cache entries. This fresh allocation
has one whole affine block and no ordinary entries, for any complete key. -/
theorem aes_mixed_initial_affine_step_log [DecidableEq AesMixedCompilerKey]
    (reserved : Finset String) (key : AesAffineCompilerKey) :
    let result := currentWffRegisteredCacheStep aesMixedCompilerRecipe
      (aesMixedCompilerEvent (.inr key)) (currentWffRegisteredCacheInitial reserved)
    result.2.1.1 = [(result.1,Sum.inr key)] ∧
      aesMixedAffineGroups result.2.1.1 = [(result.1,key)] ∧
      ∀ value : String → Bool,
        CurrentWffBlockCacheSatisfied aesMixedCompilerRecipe value result.2.1 ↔
        result.1.map value = aesAffineCompilerCacheRecipe.2.2 value key := by
  dsimp only
  have logged : (currentWffRegisteredCacheStep aesMixedCompilerRecipe
      (aesMixedCompilerEvent (.inr key)) (currentWffRegisteredCacheInitial reserved)).2.1.1 =
      [((currentWffRegisteredCacheStep aesMixedCompilerRecipe
        (aesMixedCompilerEvent (.inr key)) (currentWffRegisteredCacheInitial reserved)).1,Sum.inr key)] := rfl
  refine ⟨logged,?_,?_⟩
  · rw [logged]
    rfl
  · intro value
    constructor
    · intro satisfied
      exact satisfied _ (.inr key) (by rw [logged]; exact List.mem_singleton_self _)
    · intro equation outputs tag member
      rw [logged] at member
      have equal := List.mem_singleton.mp member
      cases equal
      exact equation

/-- Actual registered allocation determines the emitted names and extracted
group DATA. Compose its full computed block with the existing ENTIRE stream
and total projector. No supplied group shape, successful projection trace or
truth provider appears. The initial cache contains exactly this local block. -/
theorem aes_mixed_initial_reverse_stream_projection
    [DecidableEq AesMixedCompilerKey] {α β : Type} [LinearOrder α] [LinearOrder β]
    (variableScore : List (Nat × (Finset String × Bool)) → String → α)
    (pivotScore : List (Nat × (Finset String × Bool)) → String →
      (Nat × (Finset String × Bool)) → β)
    (order : LinearOrder String) (preferences : Nat → Option String)
    (reserved : Finset String) (wires : List String)
    (computedMasks : Fin 32 → Nat) (computedConstants : Fin 32 → Bool)
    (available : wires.toFinset ⊆ reserved) :
    let key : AesAffineCompilerKey := (List.ofFn computedMasks,
      List.ofFn (fun i => aesPythonBoolToNat (computedConstants i)),aesPythonMixReverseBasisTuple,wires)
    let result := currentWffRegisteredCacheStep aesMixedCompilerRecipe
      (aesMixedCompilerEvent (.inr key)) (currentWffRegisteredCacheInitial reserved)
    result.1.length = 32 ∧ result.2.1.1 = [(result.1,Sum.inr key)] ∧
    ∀ (referenced protectedNames : List String) (relations : List CurrentAffineRetainedRelation)
      (value : String → Bool),
      let outputs := fun i : Fin 32 => result.1.getD i.val ""
      let inputs := fun i : Fin wires.length => wires.getD i.val ""
      let before := currentAffineSourceExpandedRows outputs inputs computedMasks computedConstants
        aesSourceMixForwardMasks
      let stream := aesAffineReverseSourceOpcodes outputs inputs computedMasks computedConstants
      let groups := (aesMixedAffineGroups result.2.1.1).map Prod.fst
      let hidden := currentAffineRetainedHidden groups referenced protectedNames relations
      let projected := currentAffineSparseRun variableScore pivotScore hidden.toFinset (currentAffineSparseInit before)
      (currentAffineProjectedTruth stream value ↔
        CurrentWffBlockCacheSatisfied aesMixedCompilerRecipe value result.2.1) ∧
      ((currentAffineRetainedTruth relations value ∧
        currentAffineProjectedTruth (currentAffineProjectedReturn order preferences projected.2) value) ↔
        ∃ original, (∀ name, name ∉ hidden → original name = value name) ∧
          (∀ name, name ∈ protectedNames → original name = value name) ∧
          currentAffineRetainedTruth relations original ∧
          CurrentWffBlockCacheSatisfied aesMixedCompilerRecipe original result.2.1) := by
  let key : AesAffineCompilerKey := (List.ofFn computedMasks,
    List.ofFn (fun i => aesPythonBoolToNat (computedConstants i)),aesPythonMixReverseBasisTuple,wires)
  let result := currentWffRegisteredCacheStep aesMixedCompilerRecipe
    (aesMixedCompilerEvent (.inr key)) (currentWffRegisteredCacheInitial reserved)
  have initial := current_wff_registered_cache_initial aesMixedCompilerRecipe aesMixedCompilerDeps reserved
  have registered := aes_mixed_affine_step_group (currentWffRegisteredCacheInitial reserved) key initial available
  have count : result.1.length = 32 := by
    simpa only [key,List.length_ofFn] using registered.2.1
  have log := aes_mixed_initial_affine_step_log reserved key
  have tuple {n : Nat} (names : List String) (length : names.length = n) :
      List.ofFn (fun i : Fin n => names.getD i.val "") = names := by
    apply List.ext_getElem
    · simpa only [List.length_ofFn] using length.symm
    · intro index leftBound rightBound
      have bound : index < n := by simpa only [List.length_ofFn] using leftBound
      simp only [List.getElem_ofFn]
      exact List.getD_eq_getElem _ _ rightBound
  let outputs := fun i : Fin 32 => result.1.getD i.val ""
  let inputs := fun i : Fin wires.length => wires.getD i.val ""
  have outTuple : List.ofFn outputs = result.1 := tuple _ count
  have inTuple : List.ofFn inputs = wires := tuple _ rfl
  have shape : aesMixedAffineGroups result.2.1.1 = List.ofFn (fun _ : Fin 1 =>
      (List.ofFn outputs,(List.ofFn computedMasks,
        List.ofFn (fun i => aesPythonBoolToNat (computedConstants i)),
        aesPythonMixReverseBasisTuple,List.ofFn inputs))) := by
    rw [log.2.1,outTuple,inTuple]
    rfl
  have cache (value : String → Bool) :
      (∀ names packet, (names,packet) ∈ aesMixedAffineGroups result.2.1.1 →
        names.map value = aesAffineCompilerCacheRecipe.2.2 value packet) ↔
      CurrentWffBlockCacheSatisfied aesMixedCompilerRecipe value result.2.1 := by
    rw [log.2.1,log.2.2 value]
    constructor
    · intro all
      exact all _ _ (List.mem_singleton_self _)
    · intro all names packet member
      have equal := List.mem_singleton.mp member
      cases equal
      exact all
  refine ⟨count,log.1,?_⟩
  intro referenced protectedNames relations value
  have joint := aes_mixed_extracted_reverse_stream_complete variableScore pivotScore order preferences
    result.2.1.1 (fun _ : Fin 1 => wires.length) (fun _ => outputs) (fun _ => inputs)
    (fun _ => computedMasks) (fun _ => computedConstants) shape referenced protectedNames relations
  dsimp only at joint ⊢
  simp only [List.ofFn_const,List.replicate_succ,List.replicate_zero,List.flatten_cons,
    List.flatten_nil,List.append_nil] at joint
  constructor
  · exact (joint.1 value).trans (cache value)
  · rw [joint.2 value]
    simp_rw [cache]
    rfl

/-- The actual local source caller derives its run, complete log, whole-cache
semantics and protected reconstruction together. Ordered variable-child reads,
the raw atom bindings and selected raw packet are DATA, as in the existing
source caller. Availability is derived. There is no supplied run, group shape,
cache truth or provider. The computed payload is retained verbatim; prior
constructor results supply these data when instantiated on the AES packet.
Ordinary recursive child compilation, four-column mutation and energies remain
separate obligations. -/
theorem aes_mixed_source_initial_reverse_caller_projection
    [DecidableEq AesMixedCompilerKey] {N : Nat} {α β : Type}
    [LinearOrder α] [LinearOrder β]
    (variableScore : List (Nat × (Finset String × Bool)) → String → α)
    (pivotScore : List (Nat × (Finset String × Bool)) → String →
      (Nat × (Finset String × Bool)) → β)
    (order : LinearOrder String) (preferences : Nat → Option String)
    (original : Fin N → CurrentWffHeapShape N) (raw : Fin N → AesAffinePythonValue)
    (identities : Fin N → Nat) (assignment : String → Bool) (reserved : Finset String)
    (owner : Fin N) (index : Nat) (computedMasks : Fin 32 → Nat)
    (computedConstants : Fin 32 → Bool) (children : List (Fin N)) (wires : List String)
    (atoms : List (AesAffineFrozenKey × AesAffinePythonValue))
    (inputsIdentity : Nat) (outputIdentity : Nat → Nat)
    (names : ∀ id wire, original id = .variable wire → raw id = .list (identities id) [.text wire])
    (covered : ∀ id wire, original id = .variable wire → wire ∈ reserved)
    (read : original owner = .marker 23 index (aesAffineCompilerPayloadCode
      (List.ofFn computedMasks,List.ofFn (fun i => aesPythonBoolToNat (computedConstants i)),
        aesPythonMixReverseBasisTuple)) children)
    (reads : List.Forall₂ (fun node wire => original node = .variable wire) children wires)
    (binding : List.Forall₂ (fun node entry => raw node = entry.2) children atoms)
    (packet : (aesAffinePythonPackedOutputs (List.ofFn computedMasks)
      (List.ofFn (fun i => aesPythonBoolToNat (computedConstants i))) aesPythonMixReverseBasisTuple
      atoms inputsIdentity outputIdentity)[index]? = some (raw owner))
    (typed : ∀ entry ∈ atoms, AesAffineTypedFormula entry.2)
    (bound : index < 32) :
    let key : AesAffineCompilerKey := (List.ofFn computedMasks,
      List.ofFn (fun i => aesPythonBoolToNat (computedConstants i)),aesPythonMixReverseBasisTuple,wires)
    let before := aesMixedSourceInitial owner reserved
    let result := currentWffRegisteredCacheStep aesMixedCompilerRecipe
      (aesMixedCompilerEvent (.inr key)) before.2.2.2.2.1
    result.1.length = 32 ∧ result.2.1.1 = [(result.1,Sum.inr key)] ∧
    (∃ selected : String, result.1[index]? = some selected ∧
      let after : AesMixedSourceState N :=
        ([],some (.variable selected),[],Function.update (fun _ => none) owner (some selected),result.2,[.inr key])
      AesMixedSourceRun original (4+2*children.length) before after ∧
      AesMixedSourceAvailable original after ∧
      CurrentWffRegisteredCacheInvariant aesMixedCompilerRecipe aesMixedCompilerDeps after.2.2.2.2.1 ∧
      ∃ extended : String → Bool,
        (∀ wire ∈ reserved, extended wire = assignment wire) ∧
        CurrentWffBlockCacheSatisfied aesMixedCompilerRecipe extended after.2.2.2.2.1.1 ∧
        AesMixedSourceHeapValues original raw assignment extended after ∧
        result.1.map extended = (aesAffinePythonPackedOutputs key.1 key.2.1 key.2.2.1 atoms
          inputsIdentity outputIdentity).map (aesAffineActualFormulaValue assignment) ∧
        extended selected = aesAffineActualFormulaValue assignment (raw owner)) ∧
    ∀ (referenced protectedNames : List String) (relations : List CurrentAffineRetainedRelation)
      (value : String → Bool),
      let outputs := fun i : Fin 32 => result.1.getD i.val ""
      let inputs := fun i : Fin wires.length => wires.getD i.val ""
      let rows := currentAffineSourceExpandedRows outputs inputs computedMasks computedConstants aesSourceMixForwardMasks
      let hidden := currentAffineRetainedHidden ((aesMixedAffineGroups result.2.1.1).map Prod.fst)
        referenced protectedNames relations
      let projected := currentAffineSparseRun variableScore pivotScore hidden.toFinset (currentAffineSparseInit rows)
      (currentAffineProjectedTruth
        (aesAffineReverseSourceOpcodes outputs inputs computedMasks computedConstants) value ↔
        CurrentWffBlockCacheSatisfied aesMixedCompilerRecipe value result.2.1) ∧
      ((currentAffineRetainedTruth relations value ∧
        currentAffineProjectedTruth (currentAffineProjectedReturn order preferences projected.2) value) ↔
        ∃ reconstruction, (∀ name, name ∉ hidden → reconstruction name = value name) ∧
          (∀ name, name ∈ protectedNames → reconstruction name = value name) ∧
          currentAffineRetainedTruth relations reconstruction ∧
          CurrentWffBlockCacheSatisfied aesMixedCompilerRecipe reconstruction result.2.1) := by
  have coverage (nodes : List (Fin N)) (names : List String)
      (pairs : List.Forall₂ (fun node wire => original node = .variable wire) nodes names) :
      ∀ wire ∈ names, wire ∈ reserved := by
    induction pairs with
    | nil => simp
    | @cons node wire nodes rest same tail ih =>
      intro name member
      rcases List.mem_cons.mp member with equal | inside
      · subst name
        exact covered node wire same
      · exact ih name inside
  have available : wires.toFinset ⊆ reserved := by
    intro wire member
    exact coverage children wires reads wire (List.mem_toFinset.mp member)
  have caller := aes_mixed_source_initial_affine_heap_values original raw identities assignment reserved
    owner index (List.ofFn computedMasks) (List.ofFn (fun i => aesPythonBoolToNat (computedConstants i)))
    aesPythonMixReverseBasisTuple children wires atoms inputsIdentity outputIdentity names covered
    read reads binding packet typed (by simp only [List.length_ofFn]) (by rfl)
    (by simpa only [List.length_ofFn] using bound)
  have projected := aes_mixed_initial_reverse_stream_projection variableScore pivotScore order preferences
    reserved wires computedMasks computedConstants available
  exact ⟨projected.1,projected.2.1,caller,projected.2.2⟩

end CryptoQUBO
