module
public import CryptoQUBO.CurrentAffineRawMarkerPacket
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- SAME raw ordered marker packets and SAME checked numeric payloads DERIVE
    both inventory guards for the ENTIRE accepted optional caller return.
    Host container/metadata realization and positive optimization remain separate. -/
theorem current_cnf_python_affine_raw_checked_optional_original_return_total {St γ : Type} {α β : Type} [LinearOrder α] [LinearOrder β]
    (variableScore : List (Nat × (Finset String × Bool)) → String → α)
    (pivotScore : List (Nat × (Finset String × Bool)) → String →
      (Nat × (Finset String × Bool)) → β)
    (order : LinearOrder String) (key : String → String × String)
    (preferences : Nat → Option String) (fixedPoint : Bool)
    (affineGroups : List (List String)) (referenced : List String)
    (before : List (Finset String × Bool))
    (limit : Option Nat) (hl : ∀ bound,limit=some bound → 3≤bound)
    (incoming : List String) (bindings : List (Nat × String))
    (packets : List (CurrentAffineRawCheckedMarker γ))
    (hretained : ∀ reply∈packets.map currentAffineRawMarkerReply,CurrentCnfRetainedBackendAccepted reply)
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
      List.Forall₂ CurrentCnfRetainedBackendMatches (packets.map currentAffineRawMarkerReply) retainedMaps ∧
      retainedMaps.flatMap mixedSourceWires=(packets.map currentAffineRawMarkerReply).flatMap currentCnfRetainedBackendWires ∧
      (∀ value,(∀ map∈retainedMaps,MixedSourceSatisfied value map) ↔
        ∀ reply∈packets.map currentAffineRawMarkerReply,CurrentCnfRetainedBackendTruth value reply) ∧
    let entries := currentAffineRawMarkerAttach packets retainedMaps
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
  obtain ⟨retainedMaps,matching,wires,semantics,caller⟩ :=
    current_cnf_python_affine_stored_checked_optional_original_return_total variableScore pivotScore order key
      preferences fixedPoint affineGroups referenced before limit hl incoming bindings
      (packets.map currentAffineRawMarkerReply) hretained trie orders first second setOrder formmaps raw hn hbound
      fixed joint state finalState events results last hcache
  have packetExact := current_affine_raw_marker_attach_exact packets retainedMaps matching
  exact ⟨retainedMaps,matching,wires,semantics,
    caller (currentAffineRawMarkerAttach packets retainedMaps) packetExact.1 packetExact.2⟩

end CryptoQUBO
