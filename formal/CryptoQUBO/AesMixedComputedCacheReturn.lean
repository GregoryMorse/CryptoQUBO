module
public import CryptoQUBO.AesComputedInverseGroupsReturn
public import CryptoQUBO.AesMixedNormalizedCnfProjection
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Reuse the exact emitted-CNF/cache theorem with an arbitrary finite list of
computed packets. The actual mixed log order of ALL parity and affine rows is
unchanged; grouping packets here does not reorder the sparse solver input. -/
theorem aes_mixed_computed_ordered_emitted_cache_truth
    (minimize : Nat → List Nat → List (List (List Int)))
    (state : CurrentWffBlockCacheState AesMixedCompilerKey)
    (width : ∀ entry ∈ aesMixedOrdinaryEntries state.1,
      entry.1.length = currentWffMixedRecipe.2.1 entry.2)
    (results : ∀ entry ∈ aesMixedOrdinaryEntries state.1,
      CurrentWffMixedEntryMinimizerResult minimize entry)
    (groups : List AesComputedInverseGroup)
    (extracted : aesMixedAffineGroups state.1 = groups.map (fun group =>
      (aesComputedInverseGroupOutputs group,aesComputedInverseGroupKey group)))
    (value : String → Bool) :
    ((currentWffMixedProgramNamedRows minimize (aesMixedOrdinaryEntries state.1)).all
        (fun row => currentWffNamedClauseTruth row value) = true ∧
      currentAffineSystemTruth (aesMixedJointSourceRows state.1) value) ↔
      CurrentWffBlockCacheSatisfied aesMixedCompilerRecipe value state := by
  have shape : aesMixedAffineGroups state.1 = List.ofFn (fun c : Fin groups.length =>
      (aesComputedInverseGroupOutputs (groups.get c),aesComputedInverseGroupKey (groups.get c))) := by
    have mapped : List.ofFn (fun c : Fin groups.length =>
        (aesComputedInverseGroupOutputs (groups.get c),aesComputedInverseGroupKey (groups.get c))) =
        groups.map (fun group => (aesComputedInverseGroupOutputs group,aesComputedInverseGroupKey group)) := by
      calc
        _ = (List.ofFn groups.get).map (fun group =>
          (aesComputedInverseGroupOutputs group,aesComputedInverseGroupKey group)) := List.map_ofFn.symm
        _ = _ := congrArg (List.map (fun group =>
          (aesComputedInverseGroupOutputs group,aesComputedInverseGroupKey group))) (List.ofFn_get groups)
    exact extracted.trans mapped.symm
  exact aes_mixed_emitted_cnf_cache_truth minimize state width results
    (fun c => (groups.get c).2.1) (fun c => (groups.get c).1)
    (fun c => (groups.get c).2.2.1) (fun c => (groups.get c).2.2.2.1)
    (fun c => (groups.get c).2.2.2.2) shape value

/-- Derive literal coverage from the SAME registered mixed log. The ordinary
dependency set is used only for registration, never as a first-miss wire order. -/
theorem aes_mixed_computed_registered_cnf_coverage
    (minimize : Nat → List Nat → List (List (List Int)))
    (state : CurrentWffRegisteredCacheState AesMixedCompilerKey)
    (invariant : CurrentWffRegisteredCacheInvariant aesMixedCompilerRecipe aesMixedCompilerDeps state)
    (results : ∀ entry ∈ aesMixedOrdinaryEntries state.1.1,
      CurrentWffMixedEntryMinimizerResult minimize entry)
    (row : List (Bool × String))
    (member : row ∈ currentWffMixedProgramNamedRows minimize (aesMixedOrdinaryEntries state.1.1))
    (literal : Bool × String) (inside : literal ∈ row) : literal.2 ∈ state.2.1 := by
  obtain ⟨⟨outputs,key⟩,logged,rowMember⟩ := List.mem_flatMap.mp member
  have actual := (aes_mixed_ordinary_entries_mem state.1.1 outputs key).mp logged
  have registration := invariant.2.2.2 outputs (.inl key) actual
  have width := (invariant.1.1 outputs (.inl key) actual).1
  cases key with
  | inl old =>
    have one : outputs.length = 1 := width
    obtain ⟨output,rfl⟩ := List.length_eq_one_iff.mp one
    rcases current_wff_key_named_rows_coverage output old row rowMember literal inside with same | dep
    · exact same ▸ registration.1 output (by simp)
    · exact registration.2 literal.2 dep
  | inr table =>
    have names := current_wff_truth_table_named_rows_coverage minimize table outputs width
      (results (outputs,.inr table) logged table rfl) row rowMember literal inside
    rcases List.mem_append.mp names with input | output
    · exact registration.2 literal.2 (List.mem_toFinset.mpr input)
    · exact registration.1 literal.2 output

/-- Both signed polarities have a real nonzero dictionary index, derived from
registration. No zero-default binding or supplied numeric guard is accepted. -/
theorem aes_mixed_computed_numeric_cnf_guards
    (minimize : Nat → List Nat → List (List (List Int)))
    (state : CurrentWffRegisteredCacheState AesMixedCompilerKey)
    (invariant : CurrentWffRegisteredCacheInvariant aesMixedCompilerRecipe aesMixedCompilerDeps state)
    (results : ∀ entry ∈ aesMixedOrdinaryEntries state.1.1,
      CurrentWffMixedEntryMinimizerResult minimize entry) :
    let raw := (currentWffMixedProgramNamedRows minimize (aesMixedOrdinaryEntries state.1.1)).map
      (List.map (currentWffNumericLiteral state.2.2))
    (∀ row ∈ raw,∀ literal ∈ row,literal ≠ 0) ∧
      ∀ row ∈ raw,∀ literal ∈ row,
        literal.natAbs ∈ (currentWffVarmapBindings state.2.1).map Prod.fst := by
  intro raw
  have guard : ∀ row ∈ raw,∀ literal ∈ row,literal ≠ 0 ∧
      literal.natAbs ∈ (currentWffVarmapBindings state.2.1).map Prod.fst := by
    intro row member literal inside
    obtain ⟨named,namedMember,rfl⟩ := List.mem_map.mp member
    obtain ⟨source,sourceMember,rfl⟩ := List.mem_map.mp inside
    have bound := aes_emitted_numeric_literal_binding_roundtrip state.2 invariant.2.1 source
      (aes_mixed_computed_registered_cnf_coverage minimize state invariant results
        named namedMember source sourceMember)
    refine ⟨bound.1,?_⟩
    apply ((current_cnf_source_binding_guards [] (currentWffVarmapBindings state.2.1) []).1 _).mp
    rw [bound.2]
    exact Option.some_ne_none _
  exact ⟨fun row member literal inside => (guard row member literal inside).1,
    fun row member literal inside => (guard row member literal inside).2⟩

/-- Exact signed numeric CNF truth, without changing the named assignment,
literal multiplicities, clause order, aliases or empty clauses. -/
theorem aes_mixed_computed_numeric_cnf_truth
    (minimize : Nat → List Nat → List (List (List Int)))
    (state : CurrentWffRegisteredCacheState AesMixedCompilerKey)
    (invariant : CurrentWffRegisteredCacheInvariant aesMixedCompilerRecipe aesMixedCompilerDeps state)
    (results : ∀ entry ∈ aesMixedOrdinaryEntries state.1.1,
      CurrentWffMixedEntryMinimizerResult minimize entry)
    (value : String → Bool) :
    (∀ row ∈ (currentWffMixedProgramNamedRows minimize (aesMixedOrdinaryEntries state.1.1)).map
      (List.map (currentWffNumericLiteral state.2.2)),
      cnfSignedTruth row (fun key => value
        ((cnfSourceBindingMap (currentWffVarmapBindings state.2.1) key).getD "")) = true) ↔
    (currentWffMixedProgramNamedRows minimize (aesMixedOrdinaryEntries state.1.1)).all
      (fun row => currentWffNamedClauseTruth row value) = true := by
  have exactRow (row : List (Bool × String))
      (member : row ∈ currentWffMixedProgramNamedRows minimize (aesMixedOrdinaryEntries state.1.1)) :=
    (current_wff_numeric_clause_bridge state.2 invariant.2.1 row
      (aes_mixed_computed_registered_cnf_coverage minimize state invariant results row member) value).2
  constructor
  · intro numeric
    apply List.all_eq_true.mpr
    intro row member
    exact (exactRow row member).symm.trans
      (numeric (row.map (currentWffNumericLiteral state.2.2)) (List.mem_map.mpr ⟨row,member,rfl⟩))
  · intro named row member
    obtain ⟨source,sourceMember,rfl⟩ := List.mem_map.mp member
    exact (exactRow source sourceMember).trans (List.all_eq_true.mp named source sourceMember)

def AesMixedComputedCacheOriginalRelation
    (state : CurrentWffBlockCacheState AesMixedCompilerKey)
    (hidden protectedNames : List String) (relations : List CurrentAffineRetainedRelation)
    (value : String → Bool) : Prop :=
  ∃ original : String → Bool,
    (∀ name,name ∉ hidden → original name = value name) ∧
    (∀ name,name ∈ protectedNames → original name = value name) ∧
    currentAffineRetainedTruth relations original ∧
    CurrentWffBlockCacheSatisfied aesMixedCompilerRecipe original state

/-- One reconstruction satisfies the ENTIRE original mixed cache. Actual
interleaved sparse input is kept verbatim,including empty contradictory rows.
No ordinary entry is misclassified as a checked retained-QUBO packet. -/
theorem aes_mixed_computed_cnf_original_cache_relation
    (minimize : Nat → List Nat → List (List (List Int)))
    (state : CurrentWffRegisteredCacheState AesMixedCompilerKey)
    (invariant : CurrentWffRegisteredCacheInvariant aesMixedCompilerRecipe aesMixedCompilerDeps state)
    (results : ∀ entry ∈ aesMixedOrdinaryEntries state.1.1,
      CurrentWffMixedEntryMinimizerResult minimize entry)
    (groups : List AesComputedInverseGroup)
    (extracted : aesMixedAffineGroups state.1.1 = groups.map (fun group =>
      (aesComputedInverseGroupOutputs group,aesComputedInverseGroupKey group)))
    (hidden protectedNames : List String) (relations : List CurrentAffineRetainedRelation)
    (value : String → Bool) :
    CurrentAffineCnfOriginalRelation hidden protectedNames relations (aesMixedJointSourceRows state.1.1)
      (cnfSourceBindingMap (currentWffVarmapBindings state.2.1))
      ((currentWffMixedProgramNamedRows minimize (aesMixedOrdinaryEntries state.1.1)).map
        (List.map (currentWffNumericLiteral state.2.2))) value ↔
      AesMixedComputedCacheOriginalRelation state.1 hidden protectedNames relations value := by
  unfold CurrentAffineCnfOriginalRelation AesMixedComputedCacheOriginalRelation
  apply exists_congr
  intro original
  rw [aes_mixed_computed_numeric_cnf_truth minimize state invariant results original]
  have width : ∀ entry ∈ aesMixedOrdinaryEntries state.1.1,
      entry.1.length = currentWffMixedRecipe.2.1 entry.2 := by
    intro entry member
    exact (invariant.1.1 entry.1 (.inl entry.2)
      ((aes_mixed_ordinary_entries_mem state.1.1 entry.1 entry.2).mp member)).1
  have cache := aes_mixed_computed_ordered_emitted_cache_truth minimize state.1 width results
    groups extracted original
  exact and_congr_right (fun _ => and_congr_right (fun _ => and_congr_right (fun _ => by
    rw [and_comm]
    exact cache)))

def AesMixedComputedCacheReturnCorrect {N : Nat} (names : Fin N ↪o String)
    (used : List String) (state : CurrentWffBlockCacheState AesMixedCompilerKey)
    (hidden protectedNames : List String) (relations : List CurrentAffineRetainedRelation)
    (result : ((String × String) → Option Int) × Int ×
      (Nat → Option String) × (String → Option PesTaggedMetadata)) : Prop :=
  ∀ value : String → Bool,
    ((∃ x : String → Bool,(∀ name ∈ used,x name = value name) ∧
      pesNamedFiniteEnergy names (cnfSourceReturnedStore result) x = 0) ↔
      AesMixedComputedCacheOriginalRelation state hidden protectedNames relations value) ∧
    (∀ x : String → Bool,0 ≤ pesNamedFiniteEnergy names (cnfSourceReturnedStore result) x) ∧
    (AesMixedComputedCacheOriginalRelation state hidden protectedNames relations value →
      ∃ x : String → Bool,(∀ name ∈ used,x name = value name) ∧
        cnfPreludeTaggedConsistent result.2.2.2 x ∧
        pesNamedFiniteEnergy names (cnfSourceReturnedStore result) x = 0)

theorem aes_mixed_computed_cnf_return_from_original {N : Nat} (names : Fin N ↪o String)
    (used : List String)
    (minimize : Nat → List Nat → List (List (List Int)))
    (state : CurrentWffRegisteredCacheState AesMixedCompilerKey)
    (invariant : CurrentWffRegisteredCacheInvariant aesMixedCompilerRecipe aesMixedCompilerDeps state)
    (results : ∀ entry ∈ aesMixedOrdinaryEntries state.1.1,
      CurrentWffMixedEntryMinimizerResult minimize entry)
    (groups : List AesComputedInverseGroup)
    (extracted : aesMixedAffineGroups state.1.1 = groups.map (fun group =>
      (aesComputedInverseGroupOutputs group,aesComputedInverseGroupKey group)))
    (hidden protectedNames : List String) (relations : List CurrentAffineRetainedRelation)
    (result : ((String × String) → Option Int) × Int ×
      (Nat → Option String) × (String → Option PesTaggedMetadata))
    (caller : CurrentAffineCnfOriginalReturnCorrect names used
      (cnfSourceBindingMap (currentWffVarmapBindings state.2.1))
      ((currentWffMixedProgramNamedRows minimize (aesMixedOrdinaryEntries state.1.1)).map
        (List.map (currentWffNumericLiteral state.2.2))) hidden protectedNames relations
      (aesMixedJointSourceRows state.1.1) result) :
    AesMixedComputedCacheReturnCorrect names used state.1 hidden protectedNames relations result := by
  intro value
  obtain ⟨zero,nonnegative,witness⟩ := caller value
  have relation := aes_mixed_computed_cnf_original_cache_relation minimize state invariant results
    groups extracted hidden protectedNames relations value
  exact ⟨zero.trans relation,nonnegative,fun accepted => witness (relation.mpr accepted)⟩

/-- Full checked optional caller,using the SAME source ordered mixed rows and
actual numeric ordinary CNF. Registration derives both numeric input guards.
All checked-packet/backend/cache executions remain explicit; no physical host
execution,whole AES mode,or first-miss provider order is inferred from them. -/
theorem aes_mixed_computed_raw_checked_optional_cache_return_total {St γ : Type} {α β : Type}
    [LinearOrder α] [LinearOrder β]
    (variableScore : List (Nat × (Finset String × Bool)) → String → α)
    (pivotScore : List (Nat × (Finset String × Bool)) → String →
      (Nat × (Finset String × Bool)) → β)
    (order : LinearOrder String) (key : String → String × String)
    (preferences : Nat → Option String) (fixedPoint : Bool)
    (minimize : Nat → List Nat → List (List (List Int)))
    (cacheState : CurrentWffRegisteredCacheState AesMixedCompilerKey)
    (invariant : CurrentWffRegisteredCacheInvariant aesMixedCompilerRecipe aesMixedCompilerDeps cacheState)
    (minimizers : ∀ entry ∈ aesMixedOrdinaryEntries cacheState.1.1,
      CurrentWffMixedEntryMinimizerResult minimize entry)
    (computedGroups : List AesComputedInverseGroup)
    (extracted : aesMixedAffineGroups cacheState.1.1 = computedGroups.map (fun group =>
      (aesComputedInverseGroupOutputs group,aesComputedInverseGroupKey group)))
    (referenced : List String)
    (limit : Option Nat) (hl : ∀ bound,limit = some bound → 3 ≤ bound)
    (incoming : List String) (packets : List (CurrentAffineRawCheckedMarker γ))
    (hretained : ∀ reply ∈ packets.map currentAffineRawMarkerReply,CurrentCnfRetainedBackendAccepted reply)
    (trie : Bool) (orders : Nat → LinearOrder Int) (first second setOrder : LinearOrder Nat)
    (formmaps : List (Finset Nat))
    (fixed : List (List Int) → St → List Nat → CurrentCnfPythonFixedReturn × St)
    (joint : List (List Int) → St → Option CurrentCnfPythonJointPacket × St)
    (state finalState : St) (events : List (List CurrentCnfPythonCacheBackendEvent))
    (results : List CurrentCnfPythonWireGroupEntry) (last : CurrentCnfPythonWireCache)
    (hcache : currentCnfPythonOptionalWireSourceRun trie orders first second setOrder formmaps
      ((currentWffMixedProgramNamedRows minimize (aesMixedOrdinaryEntries cacheState.1.1)).map
        (List.map (currentWffNumericLiteral cacheState.2.2)))
      fixed joint state = some (some results,last,finalState,events)) :
    let raw := (currentWffMixedProgramNamedRows minimize (aesMixedOrdinaryEntries cacheState.1.1)).map
      (List.map (currentWffNumericLiteral cacheState.2.2))
    let bindings := currentWffVarmapBindings cacheState.2.1
    let before := aesMixedJointSourceRows cacheState.1.1
    ∃ retainedMaps : List MixedSourceMap,
      List.Forall₂ CurrentCnfRetainedBackendMatches (packets.map currentAffineRawMarkerReply) retainedMaps ∧
      retainedMaps.flatMap mixedSourceWires = (packets.map currentAffineRawMarkerReply).flatMap currentCnfRetainedBackendWires ∧
      (∀ value,(∀ map ∈ retainedMaps,MixedSourceSatisfied value map) ↔
        ∀ reply ∈ packets.map currentAffineRawMarkerReply,CurrentCnfRetainedBackendTruth value reply) ∧
    let entries := currentAffineRawMarkerAttach packets retainedMaps
    let protectedNames := currentCnfPythonAffineProtectedNames orders first raw bindings
    let relations := currentAffineStoredMapRelations entries
    let hidden := currentAffineRetainedHidden ((aesMixedAffineGroups cacheState.1.1).map Prod.fst)
      referenced protectedNames relations
    let projected := (currentAffineSparseRun variableScore pivotScore hidden.toFinset (currentAffineSparseInit before)).2
    let preMaps := currentAffineStoredSimplifiedMaps order key preferences fixedPoint entries projected
    let used := cnfSourceBindingUsed incoming bindings preMaps
    let vm := cnfSourceBindingMap bindings
    let oldKeys := bindings.map Prod.fst
    let rows := (cnfPythonNormalizeIntegers orders first raw).map CnfPythonFrozenClause.iteration
    let groups := (currentCnfPythonOptionalSourceGroups trie orders first second setOrder formmaps raw).getD []
    let maps := preMaps ++ results.map (currentCnfPythonWireEntryMap vm)
    let residual := cnfFormmapRemoveGroup rows groups.flatten
    let base := cnfCallerSourceBase residual oldKeys
    let longRows := cnfSourceResidualLongRows residual
    let shortRows := cnfSourceResidualShortRows residual
    ∃ operations : List MixedPreludeOperation,
      mixedSourceOperations limit (cnfPreludeEmptyState used) maps = some operations ∧
      ∃ variableKeys : List Nat,variableKeys.Nodup ∧
        (∀ key,(mixedSourceCnfNumericRun base limit hl used vm operations longRows).2 key ≠ none ↔ key ∈ variableKeys) ∧
        ∃ (N : Nat) (names : Fin N ↪o String),
          (∀ name ∈ mixedSourceCnfFullUsed base limit hl used vm operations longRows shortRows variableKeys,
            ∃ i,names i = name) ∧
          AesMixedComputedCacheReturnCorrect names used cacheState.1 hidden protectedNames relations
            (mixedSourceCnfFullReturn base limit hl used vm operations longRows shortRows variableKeys) := by
  have guards := aes_mixed_computed_numeric_cnf_guards minimize cacheState invariant minimizers
  have full := current_cnf_python_affine_raw_checked_optional_original_return_total
    variableScore pivotScore order key preferences fixedPoint
    ((aesMixedAffineGroups cacheState.1.1).map Prod.fst) referenced (aesMixedJointSourceRows cacheState.1.1)
    limit hl incoming (currentWffVarmapBindings cacheState.2.1) packets hretained
    trie orders first second setOrder formmaps _ guards.1 guards.2
    fixed joint state finalState events results last hcache
  dsimp only at full ⊢
  obtain ⟨retainedMaps,matching,wires,semantics,operations,execution,variableKeys,distinct,domain,
    N,names,coverage,caller⟩ := full
  refine ⟨retainedMaps,matching,wires,semantics,operations,execution,variableKeys,distinct,domain,
    N,names,coverage,?_⟩
  exact aes_mixed_computed_cnf_return_from_original names _ minimize cacheState invariant minimizers
    computedGroups extracted _ _ _ _ caller

end CryptoQUBO
