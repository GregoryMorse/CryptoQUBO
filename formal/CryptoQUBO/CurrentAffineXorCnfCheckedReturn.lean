module
public import CryptoQUBO.CurrentAffineXorCnfOptionalReturn
public import CryptoQUBO.CurrentAffineCnfRetainedBackend
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Checked replies DERIVE providers for the SAME stored maps. Raw ordered
    marker splits are retained through an exact encoding/equality guard. -/
theorem current_cnf_python_affine_stored_checked_optional_original_return_total {St : Type} {α β : Type} [LinearOrder α] [LinearOrder β]
    (variableScore : List (Nat × (Finset String × Bool)) → String → α)
    (pivotScore : List (Nat × (Finset String × Bool)) → String →
      (Nat × (Finset String × Bool)) → β)
    (order : LinearOrder String) (key : String → String × String)
    (preferences : Nat → Option String) (fixedPoint : Bool)
    (affineGroups : List (List String)) (referenced : List String)
    (before : List (Finset String × Bool))
    (limit : Option Nat) (hl : ∀ bound,limit=some bound → 3≤bound)
    (incoming : List String) (bindings : List (Nat × String))
    (replies : List CurrentCnfRetainedBackendReply)
    (hretained : ∀ reply∈replies,CurrentCnfRetainedBackendAccepted reply)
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
    ∃ retainedMaps : List MixedSourceMap,
      List.Forall₂ CurrentCnfRetainedBackendMatches replies retainedMaps ∧
      retainedMaps.flatMap mixedSourceWires=replies.flatMap currentCnfRetainedBackendWires ∧
      (∀ value,(∀ map∈retainedMaps,MixedSourceSatisfied value map) ↔
        ∀ reply∈replies,CurrentCnfRetainedBackendTruth value reply) ∧
      ∀ entries : List CurrentAffineStoredMap,
        currentAffineStoredMaps entries=retainedMaps →
        (∀ entry∈entries,CurrentAffineStoredMapEncoded entry) →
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
  obtain ⟨retainedMaps,matching,providers⟩ := current_cnf_retained_backend_family_providers replies hretained
  have semantics := current_cnf_retained_backend_family_semantics replies retainedMaps matching
  refine ⟨retainedMaps,matching,semantics.1,semantics.2,?_⟩
  intro entries same encoded
  have storedProviders : ∀ map∈currentAffineStoredMaps entries,MixedSourceProvider map := by
    rw [same]
    exact providers
  exact current_cnf_python_affine_stored_optional_original_return_total variableScore pivotScore order key
    preferences fixedPoint affineGroups referenced before limit hl incoming bindings entries encoded storedProviders
    trie orders first second setOrder formmaps raw hn hbound fixed joint state finalState events results last hcache

end CryptoQUBO
