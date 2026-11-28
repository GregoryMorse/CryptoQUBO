module
public import CryptoQUBO.AesMixedAffineGroupExtraction
public import CryptoQUBO.CurrentAffineRawMarkerCnfReturn
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Actual serialized inverse groups may have different deduplicated input
widths and nonzero Boolean offsets. All ordered wire/mask/basis data is retained. -/
def AesComputedInverseGroup := (Fin 32 → String) ×
  (Σ m : Nat, (Fin m → String) × (Fin 32 → Nat) × (Fin 32 → Bool))

def aesComputedInverseGroupOutputs (group : AesComputedInverseGroup) : List String :=
  List.ofFn group.1

def aesComputedInverseGroupKey (group : AesComputedInverseGroup) : AesAffineCompilerKey :=
  (List.ofFn group.2.2.2.1,
    List.ofFn (fun i => aesPythonBoolToNat (group.2.2.2.2 i)),
    aesPythonMixReverseBasisTuple,List.ofFn group.2.2.1)

def aesComputedInverseGroupRows (group : AesComputedInverseGroup) : List (Finset String × Bool) :=
  currentAffineSourceExpandedRows group.1 group.2.2.1 group.2.2.2.1 group.2.2.2.2
    aesSourceMixForwardMasks

def aesComputedInverseGroupsRows (groups : List AesComputedInverseGroup) : List (Finset String × Bool) :=
  groups.flatMap aesComputedInverseGroupRows

def AesComputedInverseGroupsTruth (groups : List AesComputedInverseGroup) (value : String → Bool) : Prop :=
  ∀ group∈groups,(aesComputedInverseGroupOutputs group).map value =
    aesAffineCompilerCacheRecipe.2.2 value (aesComputedInverseGroupKey group)

theorem aes_computed_inverse_group_rows_truth (group : AesComputedInverseGroup) (value : String → Bool) :
    currentAffineSystemTruth (aesComputedInverseGroupRows group) value ↔
      (aesComputedInverseGroupOutputs group).map value =
        aesAffineCompilerCacheRecipe.2.2 value (aesComputedInverseGroupKey group) := by
  rw [aesComputedInverseGroupRows,current_affine_source_system_basis]
  exact (current_affine_basis_transform_correct _ _ _ aes_source_mix_reverse_basis_inverse value).trans
    (aes_affine_compiler_block_source_rows group.1 group.2.2.1 group.2.2.2.1 group.2.2.2.2
      aesPythonMixReverseBasisTuple value).symm

theorem aes_computed_inverse_groups_rows_truth (groups : List AesComputedInverseGroup)
    (value : String → Bool) :
    currentAffineSystemTruth (aesComputedInverseGroupsRows groups) value ↔
      AesComputedInverseGroupsTruth groups value := by
  constructor
  · intro all group member
    apply (aes_computed_inverse_group_rows_truth group value).mp
    intro row inside
    exact all row (List.mem_flatMap.mpr ⟨group,member,inside⟩)
  · intro all row member
    obtain ⟨group,inside,rowInside⟩ := List.mem_flatMap.mp member
    exact ((aes_computed_inverse_group_rows_truth group value).mpr (all group inside)) row rowInside

/-- Exact ordered extraction,not a supplied semantic provider. Every ordinary
mixed entry remains in the other conjunct of the ENTIRE cache relation. -/
theorem aes_computed_inverse_groups_entire_cache
    (state : CurrentWffBlockCacheState AesMixedCompilerKey) (groups : List AesComputedInverseGroup)
    (extracted : aesMixedAffineGroups state.1 =
      groups.map (fun group => (aesComputedInverseGroupOutputs group,aesComputedInverseGroupKey group)))
    (value : String → Bool) :
    CurrentWffBlockCacheSatisfied aesMixedCompilerRecipe value state ↔
      (∀ outputs key,(outputs,Sum.inl key)∈state.1 →
        outputs.map value=currentWffMixedRecipe.2.2 value key) ∧
      AesComputedInverseGroupsTruth groups value := by
  rw [aes_mixed_affine_groups_cache_truth]
  constructor
  · rintro ⟨ordinary,affine⟩
    refine ⟨ordinary,?_⟩
    intro group member
    apply affine (aesComputedInverseGroupOutputs group) (aesComputedInverseGroupKey group)
    rw [extracted]
    exact List.mem_map.mpr ⟨group,member,rfl⟩
  · rintro ⟨ordinary,affine⟩
    refine ⟨ordinary,?_⟩
    intro outputs key member
    rw [extracted] at member
    obtain ⟨group,inside,equal⟩ := List.mem_map.mp member
    cases equal
    exact affine group inside

/-- An actual finite source run supplies one simultaneous valuation for all
computed rows and all ordinary cache entries. No per-group truth is assumed. -/
theorem aes_computed_inverse_source_run_groups [DecidableEq AesMixedCompilerKey] {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (node : Fin N) (reserved : Finset String)
    (covered : ∀ id wire,original id = .variable wire → wire∈reserved)
    (n : Nat) (after : AesMixedSourceState N)
    (run : AesMixedSourceRun original n (aesMixedSourceInitial node reserved) after)
    (groups : List AesComputedInverseGroup)
    (extracted : aesMixedAffineGroups after.2.2.2.2.1.1.1 =
      groups.map (fun group => (aesComputedInverseGroupOutputs group,aesComputedInverseGroupKey group)))
    (assignment : String → Bool) :
    AesMixedSourceAvailable original after ∧
      CurrentWffRegisteredCacheInvariant aesMixedCompilerRecipe aesMixedCompilerDeps after.2.2.2.2.1 ∧
      AesMixedSourceProgramHistory reserved after ∧
      ∃ extended : String → Bool,
        (∀ wire∈reserved,extended wire=assignment wire) ∧
        (∀ outputs key,(outputs,Sum.inl key)∈after.2.2.2.2.1.1.1 →
          outputs.map extended=currentWffMixedRecipe.2.2 extended key) ∧
        currentAffineSystemTruth (aesComputedInverseGroupsRows groups) extended := by
  obtain ⟨available,invariant,history,extended,frame,ordinary,affine⟩ :=
    aes_mixed_source_run_extracted_groups original node reserved covered n after run assignment
  refine ⟨available,invariant,history,extended,frame,ordinary,?_⟩
  apply (aes_computed_inverse_groups_rows_truth groups extended).mpr
  intro group member
  have logged : (aesComputedInverseGroupOutputs group,aesComputedInverseGroupKey group) ∈
      aesMixedAffineGroups after.2.2.2.2.1.1.1 := by
    rw [extracted]
    exact List.mem_map.mpr ⟨group,member,rfl⟩
  exact (affine _ _ logged).2.1

/-- One reconstruction preserves every computed group,retained marker,
background row,and original signed CNF clause. -/
def AesComputedInverseCnfOriginalRelation (hidden protectedNames : List String)
    (relations : List CurrentAffineRetainedRelation) (groups : List AesComputedInverseGroup)
    (extraRows : List (Finset String × Bool)) (vm : Nat → Option String)
    (rows : List (List Int)) (value : String → Bool) : Prop :=
  ∃ original : String → Bool,
    (∀ name,name∉hidden → original name=value name) ∧
    (∀ name,name∈protectedNames → original name=value name) ∧
    currentAffineRetainedTruth relations original ∧
    (AesComputedInverseGroupsTruth groups original ∧ currentAffineSystemTruth extraRows original) ∧
    ∀ row∈rows,cnfSignedTruth row (fun key => original ((vm key).getD ""))=true

theorem aes_computed_inverse_cnf_original_relation
    (hidden protectedNames : List String) (relations : List CurrentAffineRetainedRelation)
    (groups : List AesComputedInverseGroup) (extraRows : List (Finset String × Bool))
    (vm : Nat → Option String) (rows : List (List Int)) (value : String → Bool) :
    CurrentAffineCnfOriginalRelation hidden protectedNames relations
      (aesComputedInverseGroupsRows groups++extraRows) vm rows value ↔
      AesComputedInverseCnfOriginalRelation hidden protectedNames relations groups extraRows vm rows value := by
  unfold CurrentAffineCnfOriginalRelation AesComputedInverseCnfOriginalRelation
  apply exists_congr
  intro original
  have append : currentAffineSystemTruth (aesComputedInverseGroupsRows groups++extraRows) original ↔
      currentAffineSystemTruth (aesComputedInverseGroupsRows groups) original ∧
        currentAffineSystemTruth extraRows original := List.forall_mem_append
  rw [append,aes_computed_inverse_groups_rows_truth]

def AesComputedInverseCnfReturnCorrect {N : Nat} (names : Fin N ↪o String)
    (used : List String) (vm : Nat → Option String) (rows : List (List Int))
    (hidden protectedNames : List String) (relations : List CurrentAffineRetainedRelation)
    (groups : List AesComputedInverseGroup) (extraRows : List (Finset String × Bool))
    (result : ((String × String) → Option Int) × Int ×
      (Nat → Option String) × (String → Option PesTaggedMetadata)) : Prop :=
  ∀ value : String → Bool,
    ((∃ x : String → Bool,(∀ name∈used,x name=value name) ∧
      pesNamedFiniteEnergy names (cnfSourceReturnedStore result) x=0) ↔
      AesComputedInverseCnfOriginalRelation hidden protectedNames relations groups extraRows vm rows value) ∧
    (∀ x : String → Bool,0≤pesNamedFiniteEnergy names (cnfSourceReturnedStore result) x) ∧
    (AesComputedInverseCnfOriginalRelation hidden protectedNames relations groups extraRows vm rows value →
      ∃ x : String → Bool,(∀ name∈used,x name=value name) ∧
        cnfPreludeTaggedConsistent result.2.2.2 x ∧
        pesNamedFiniteEnergy names (cnfSourceReturnedStore result) x=0)

theorem aes_computed_inverse_cnf_return_from_original {N : Nat} (names : Fin N ↪o String)
    (used : List String) (vm : Nat → Option String) (rows : List (List Int))
    (hidden protectedNames : List String) (relations : List CurrentAffineRetainedRelation)
    (groups : List AesComputedInverseGroup) (extraRows : List (Finset String × Bool))
    (result : ((String × String) → Option Int) × Int ×
      (Nat → Option String) × (String → Option PesTaggedMetadata))
    (caller : CurrentAffineCnfOriginalReturnCorrect names used vm rows hidden protectedNames relations
      (aesComputedInverseGroupsRows groups++extraRows) result) :
    AesComputedInverseCnfReturnCorrect names used vm rows hidden protectedNames relations groups extraRows result := by
  intro value
  obtain ⟨zero,nonnegative,witness⟩ := caller value
  have relation := aes_computed_inverse_cnf_original_relation hidden protectedNames relations
    groups extraRows vm rows value
  exact ⟨zero.trans relation,nonnegative,fun accepted => witness (relation.mpr accepted)⟩

theorem aes_computed_inverse_raw_checked_optional_source_return_total {St γ : Type} {α β : Type} [LinearOrder α] [LinearOrder β]
    (variableScore : List (Nat × (Finset String × Bool)) → String → α)
    (pivotScore : List (Nat × (Finset String × Bool)) → String →
      (Nat × (Finset String × Bool)) → β)
    (order : LinearOrder String) (key : String → String × String)
    (preferences : Nat → Option String) (fixedPoint : Bool)
    (referenced : List String)
    (computedGroups : List AesComputedInverseGroup) (extraRows : List (Finset String × Bool))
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
    let before := aesComputedInverseGroupsRows computedGroups++extraRows
    ∃ retainedMaps : List MixedSourceMap,
      List.Forall₂ CurrentCnfRetainedBackendMatches (packets.map currentAffineRawMarkerReply) retainedMaps ∧
      retainedMaps.flatMap mixedSourceWires=(packets.map currentAffineRawMarkerReply).flatMap currentCnfRetainedBackendWires ∧
      (∀ value,(∀ map∈retainedMaps,MixedSourceSatisfied value map) ↔
        ∀ reply∈packets.map currentAffineRawMarkerReply,CurrentCnfRetainedBackendTruth value reply) ∧
    let entries := currentAffineRawMarkerAttach packets retainedMaps
    let protectedNames := currentCnfPythonAffineProtectedNames orders first raw bindings
    let relations := currentAffineStoredMapRelations entries
    let hidden := currentAffineRetainedHidden (computedGroups.map aesComputedInverseGroupOutputs) referenced protectedNames relations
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
          AesComputedInverseCnfReturnCorrect names used vm raw hidden protectedNames relations computedGroups extraRows
            (mixedSourceCnfFullReturn base limit hl used vm operations longRows shortRows variableKeys) := by
  have full := current_cnf_python_affine_raw_checked_optional_original_return_total
    variableScore pivotScore order key preferences fixedPoint (computedGroups.map aesComputedInverseGroupOutputs) referenced
    (aesComputedInverseGroupsRows computedGroups++extraRows) limit hl incoming bindings
    packets hretained trie orders first second setOrder formmaps raw hn hbound
    fixed joint state finalState events results last hcache
  dsimp only at full ⊢
  obtain ⟨retainedMaps,matching,wires,semantics,operations,execution,variableKeys,distinct,domain,
    N,names,coverage,caller⟩ := full
  refine ⟨retainedMaps,matching,wires,semantics,operations,execution,variableKeys,distinct,domain,
    N,names,coverage,?_⟩
  exact aes_computed_inverse_cnf_return_from_original names _ _ raw _ _ _ computedGroups extraRows _ caller

end CryptoQUBO
