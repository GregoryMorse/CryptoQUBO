module
public import CryptoQUBO.CurrentAffineCnfOriginalReturn
public import CryptoQUBO.CurrentCnfPythonOptionalWireReturn
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Source protected-set membership: read successful varmap lookups in the
-- ACTUAL first normalized input. Duplicate names/keys and wire aliases remain.
def currentCnfPythonAffineProtectedNames (orders : Nat → LinearOrder Int)
    (first : LinearOrder Nat) (raw : List (List Int)) (bindings : List (Nat × String)) : List String :=
  (cnfPythonNormalizeIntegers orders first raw).flatMap (fun object =>
    object.iteration.filterMap (fun lit => cnfSourceBindingMap bindings lit.natAbs))

theorem current_cnf_python_normalized_literal_coverage (orders : Nat → LinearOrder Int)
    (first : LinearOrder Nat) (raw : List (List Int)) (row : List Int) (hr : row∈raw)
    (lit : Int) (hl : lit∈row) :
    ∃ object∈cnfPythonNormalizeIntegers orders first raw,lit∈object.iteration := by
  have inventory := (current_cnf_python_integer_normalization_inventory orders first raw).1
  have key := inventory.mem_iff.mpr
    ((current_cnf_normalization_key_member raw row.toFinset).mpr ⟨row,hr,rfl⟩)
  change row.toFinset∈(cnfPythonNormalizeIntegers orders first raw).map cnfPythonFrozenKey at key
  obtain ⟨object,member,same⟩ := List.mem_map.mp key
  have belongs : lit∈cnfPythonFrozenKey object := by
    rw [same]
    exact List.mem_toFinset.mpr hl
  exact ⟨object,member,List.mem_toFinset.mp belongs⟩

theorem current_cnf_python_affine_protected_coverage (orders : Nat → LinearOrder Int)
    (first : LinearOrder Nat) (raw : List (List Int)) (bindings : List (Nat × String))
    (hbound : ∀ row∈raw,∀ lit∈row,lit.natAbs∈bindings.map Prod.fst) :
    ∀ row∈raw,∀ lit∈row,(cnfSourceBindingMap bindings lit.natAbs).getD ""∈
      currentCnfPythonAffineProtectedNames orders first raw bindings := by
  intro row hr lit hl
  obtain ⟨object,member,belongs⟩ := current_cnf_python_normalized_literal_coverage orders first raw row hr lit hl
  have nonempty : cnfSourceBindingMap bindings lit.natAbs≠none :=
    ((current_cnf_source_binding_guards [] bindings []).1 lit.natAbs).mpr (hbound row hr lit hl)
  cases lookup : cnfSourceBindingMap bindings lit.natAbs with
  | none => exact False.elim (nonempty lookup)
  | some name =>
    change name∈currentCnfPythonAffineProtectedNames orders first raw bindings
    unfold currentCnfPythonAffineProtectedNames
    exact List.mem_flatMap.mpr ⟨object,member,List.mem_filterMap.mpr ⟨lit,belongs,lookup⟩⟩

theorem current_cnf_python_affine_optional_wire_original_return_total {St : Type} {α β : Type} [LinearOrder α] [LinearOrder β]
    (variableScore : List (Nat × (Finset String × Bool)) → String → α)
    (pivotScore : List (Nat × (Finset String × Bool)) → String →
      (Nat × (Finset String × Bool)) → β)
    (order : LinearOrder String) (preferences : Nat → Option String)
    (affineGroups : List (List String)) (referenced : List String)
    (before : List (Finset String × Bool))
    (limit : Option Nat) (hl : ∀ bound,limit=some bound → 3≤bound)
    (incoming : List String) (bindings : List (Nat × String))
    (retainedMaps : List MixedSourceMap)
    (hretainedProviders : ∀ map∈retainedMaps,MixedSourceProvider map)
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
    let relations := currentAffineMixedRetainedRelations retainedMaps
    let hidden := currentAffineRetainedHidden affineGroups referenced protectedNames relations
    let projected := currentAffineProjectedReturn order preferences
      (currentAffineSparseRun variableScore pivotScore hidden.toFinset (currentAffineSparseInit before)).2
    let preMaps := retainedMaps++currentAffineOpcodeMaps projected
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
  let relations := currentAffineMixedRetainedRelations retainedMaps
  let hidden := currentAffineRetainedHidden affineGroups referenced protectedNames relations
  let projected := currentAffineProjectedReturn order preferences
    (currentAffineSparseRun variableScore pivotScore hidden.toFinset (currentAffineSparseInit before)).2
  let preMaps := retainedMaps++currentAffineOpcodeMaps projected
  have providers : ∀ map∈preMaps,MixedSourceProvider map := by
    intro map member
    rcases List.mem_append.mp member with retained | affine
    · exact hretainedProviders map retained
    · exact (current_affine_opcode_maps_complete projected (fun _ => false)).1 map affine
  obtain ⟨operations,execution,variableKeys,distinct,domain,N,names,coverage,caller⟩ :=
    current_cnf_python_optional_wire_source_raw_return_total limit hl incoming bindings preMaps providers
      trie orders first second setOrder formmaps raw hn hbound fixed joint state finalState events results last hcache
  refine ⟨operations,execution,variableKeys,distinct,domain,N,names,coverage,?_⟩
  exact current_affine_protected_cnf_derived_retained_full_return variableScore pivotScore order preferences
    affineGroups referenced protectedNames retainedMaps before names (cnfSourceBindingUsed incoming bindings preMaps)
    (cnfSourceBindingMap bindings) raw (current_cnf_python_affine_protected_coverage orders first raw bindings hbound)
    _ caller

end CryptoQUBO
