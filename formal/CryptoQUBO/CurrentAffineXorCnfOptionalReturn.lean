module
public import CryptoQUBO.CurrentAffineXorMapEmission
public import CryptoQUBO.CurrentAffineCnfOptionalWireReturn
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_affine_stored_simplified_mixed_cnf_truth {α β : Type} [LinearOrder α] [LinearOrder β]
    (variableScore : List (Nat × (Finset String × Bool)) → String → α)
    (pivotScore : List (Nat × (Finset String × Bool)) → String → (Nat × (Finset String × Bool)) → β)
    (order : LinearOrder String) (key : String → String × String)
    (preferences : Nat → Option String) (fixedPoint : Bool)
    (groups : List (List String)) (referenced protectedNames : List String)
    (entries : List CurrentAffineStoredMap) (encoded : ∀ entry∈entries,CurrentAffineStoredMapEncoded entry)
    (before : List (Finset String × Bool))
    (vm : Nat → Option String) (rows : List (List Int))
    (hprotected : ∀ row∈rows,∀ lit∈row,(vm lit.natAbs).getD ""∈protectedNames)
    (value : String → Bool) :
    let relations := currentAffineStoredMapRelations entries
    let hidden := currentAffineRetainedHidden groups referenced protectedNames relations
    let result := currentAffineSparseRun variableScore pivotScore hidden.toFinset (currentAffineSparseInit before)
    let maps := currentAffineStoredSimplifiedMaps order key preferences fixedPoint entries result.2
    ((∀ map∈maps,MixedSourceSatisfied value map) ∧
      (∀ row∈rows,cnfSignedTruth row (fun index => value ((vm index).getD ""))=true)) ↔
      CurrentAffineCnfOriginalRelation hidden protectedNames relations before vm rows value := by
  dsimp only
  have projection := current_affine_stored_simplifier_protected_complete variableScore pivotScore order key
    preferences fixedPoint groups referenced protectedNames entries encoded before value
  constructor
  · rintro ⟨simplified,cnf⟩
    obtain ⟨original,frame,protectedFrame,retained,affine⟩ := projection.mp simplified
    refine ⟨original,frame,protectedFrame,retained,affine,?_⟩
    intro row member
    rw [current_cnf_signed_truth_frame (fun index => (vm index).getD "") row protectedNames
      original value (hprotected row member) protectedFrame]
    exact cnf row member
  · rintro ⟨original,frame,protectedFrame,retained,affine,cnf⟩
    refine ⟨projection.mpr ⟨original,frame,protectedFrame,retained,affine⟩,?_⟩
    intro row member
    rw [←current_cnf_signed_truth_frame (fun index => (vm index).getD "") row protectedNames
      original value (hprotected row member) protectedFrame]
    exact cnf row member

/-- ALL existing caller conclusions, including offsets and the tagged finite witness,
    for the ACTUAL simplified emitted map stream. -/
theorem current_affine_stored_cnf_original_full_return {α β : Type} [LinearOrder α] [LinearOrder β]
    (variableScore : List (Nat × (Finset String × Bool)) → String → α)
    (pivotScore : List (Nat × (Finset String × Bool)) → String → (Nat × (Finset String × Bool)) → β)
    (order : LinearOrder String) (key : String → String × String)
    (preferences : Nat → Option String) (fixedPoint : Bool)
    (groups : List (List String)) (referenced protectedNames : List String)
    (entries : List CurrentAffineStoredMap) (encoded : ∀ entry∈entries,CurrentAffineStoredMapEncoded entry)
    (before : List (Finset String × Bool))
    {N : Nat} (names : Fin N ↪o String) (used : List String) (vm : Nat → Option String) (rows : List (List Int))
    (hprotected : ∀ row∈rows,∀ lit∈row,(vm lit.natAbs).getD ""∈protectedNames)
    (result : ((String × String) → Option Int) × Int ×
      (Nat → Option String) × (String → Option PesTaggedMetadata)) :
    let relations := currentAffineStoredMapRelations entries
    let hidden := currentAffineRetainedHidden groups referenced protectedNames relations
    let projected := (currentAffineSparseRun variableScore pivotScore hidden.toFinset (currentAffineSparseInit before)).2
    let maps := currentAffineStoredSimplifiedMaps order key preferences fixedPoint entries projected
    CnfSourceResidualReturnCorrect names used vm maps rows result →
      CurrentAffineCnfOriginalReturnCorrect names used vm rows hidden protectedNames relations before result := by
  dsimp only
  intro caller
  exact current_affine_cnf_original_full_return names used vm _ rows _ protectedNames _ before result caller
    (current_affine_stored_simplified_mixed_cnf_truth variableScore pivotScore order key preferences fixedPoint
      groups referenced protectedNames entries encoded before vm rows hprotected)

theorem current_cnf_python_affine_stored_optional_original_return_total {St : Type} {α β : Type} [LinearOrder α] [LinearOrder β]
    (variableScore : List (Nat × (Finset String × Bool)) → String → α)
    (pivotScore : List (Nat × (Finset String × Bool)) → String →
      (Nat × (Finset String × Bool)) → β)
    (order : LinearOrder String) (key : String → String × String)
    (preferences : Nat → Option String) (fixedPoint : Bool)
    (affineGroups : List (List String)) (referenced : List String)
    (before : List (Finset String × Bool))
    (limit : Option Nat) (hl : ∀ bound,limit=some bound → 3≤bound)
    (incoming : List String) (bindings : List (Nat × String))
    (entries : List CurrentAffineStoredMap)
    (encoded : ∀ entry∈entries,CurrentAffineStoredMapEncoded entry)
    (hretainedProviders : ∀ map∈currentAffineStoredMaps entries,MixedSourceProvider map)
    (trie : Bool) (orders : Nat → LinearOrder Int) (first second setOrder : LinearOrder Nat)
    (formmaps : List (Finset Nat)) (raw : List (List Int))
    (hn : ∀ row∈raw,∀ lit∈row,lit≠0)
    (hbound : ∀ row∈raw,∀ lit∈row,lit.natAbs∈bindings.map Prod.fst)
    (fixed : List (List Int) → St → List Nat → CurrentCnfPythonFixedReturn × St)
    (joint : List (List Int) → St → Option CurrentCnfPythonJointPacket × St)
    (state finalState : St) (events : List (List CurrentCnfPythonCacheBackendEvent))
    (results : List CurrentCnfPythonWireGroupEntry) (last : CurrentCnfPythonWireCache)
    (hcache : currentCnfPythonOptionalWireSourceRun trie orders first second setOrder formmaps raw
      fixed joint state = some (some results,last,finalState,events)) :
    let protectedNames := currentCnfPythonAffineProtectedNames orders first raw bindings
    let relations := currentAffineStoredMapRelations entries
    let hidden := currentAffineRetainedHidden affineGroups referenced protectedNames relations
    let projected := (currentAffineSparseRun variableScore pivotScore hidden.toFinset (currentAffineSparseInit before)).2
    let preMaps := currentAffineStoredSimplifiedMaps order key preferences fixedPoint entries projected
    let used := cnfSourceBindingUsed incoming bindings preMaps
    let vm := cnfSourceBindingMap bindings
    let oldKeys := bindings.map Prod.fst
    let rows := (cnfPythonNormalizeIntegers orders first raw).map CnfPythonFrozenClause.iteration
    let groups := (currentCnfPythonOptionalSourceGroups trie orders first second setOrder formmaps raw).getD []
    let maps := preMaps++results.map (currentCnfPythonWireEntryMap vm)
    let residual := cnfFormmapRemoveGroup rows groups.flatten
    let base := cnfCallerSourceBase residual oldKeys
    let longRows := cnfSourceResidualLongRows residual
    let shortRows := cnfSourceResidualShortRows residual
    ∃ operations : List MixedPreludeOperation,
      mixedSourceOperations limit (cnfPreludeEmptyState used) maps=some operations ∧
      ∃ variableKeys : List Nat,variableKeys.Nodup ∧
        (∀ key,(mixedSourceCnfNumericRun base limit hl used vm operations longRows).2 key≠none ↔ key∈variableKeys) ∧
        ∃ (N : Nat) (names : Fin N ↪o String),
          (∀ name∈mixedSourceCnfFullUsed base limit hl used vm operations longRows shortRows variableKeys,
            ∃ i,names i=name) ∧
          CurrentAffineCnfOriginalReturnCorrect names used vm raw hidden protectedNames relations before
            (mixedSourceCnfFullReturn base limit hl used vm operations longRows shortRows variableKeys) := by
  dsimp only
  let protectedNames := currentCnfPythonAffineProtectedNames orders first raw bindings
  let relations := currentAffineStoredMapRelations entries
  let hidden := currentAffineRetainedHidden affineGroups referenced protectedNames relations
  let projected := (currentAffineSparseRun variableScore pivotScore hidden.toFinset (currentAffineSparseInit before)).2
  let preMaps := currentAffineStoredSimplifiedMaps order key preferences fixedPoint entries projected
  have providers : ∀ map∈preMaps,MixedSourceProvider map :=
    current_affine_stored_simplified_maps_providers order key preferences fixedPoint entries projected hretainedProviders
  obtain ⟨operations,execution,variableKeys,distinct,domain,N,names,coverage,caller⟩ :=
    current_cnf_python_optional_wire_source_raw_return_total limit hl incoming bindings preMaps providers
      trie orders first second setOrder formmaps raw hn hbound fixed joint state finalState events results last hcache
  refine ⟨operations,execution,variableKeys,distinct,domain,N,names,coverage,?_⟩
  exact current_affine_stored_cnf_original_full_return variableScore pivotScore order key preferences fixedPoint
    affineGroups referenced protectedNames entries encoded before names (cnfSourceBindingUsed incoming bindings preMaps)
    (cnfSourceBindingMap bindings) raw (current_cnf_python_affine_protected_coverage orders first raw bindings hbound)
    _ caller


end CryptoQUBO
