module
public import CryptoQUBO.AesMixedEmittedCnfProjection
public import CryptoQUBO.CurrentCnfPythonIntegerNormalization
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Exact set-comprehension membership for the actual normalized numeric CNF.
Both normalizer iteration orders, every literal and every successful dictionary
lookup remain present. Missing bindings are skipped, not replaced by a name. -/
theorem aes_normalized_cnf_protected_membership
    (orders : Nat → LinearOrder Int) (outerOrder : LinearOrder Nat)
    (raw : List (List Int)) (bindings : List (Nat × String)) (name : String) :
    name ∈ (cnfPythonNormalizeIntegers orders outerOrder raw).flatMap (fun object =>
      object.iteration.filterMap (fun literal => cnfSourceBindingMap bindings literal.natAbs)) ↔
      ∃ row ∈ raw, ∃ literal ∈ row, cnfSourceBindingMap bindings literal.natAbs = some name := by
  have inventory := (current_cnf_python_integer_normalization_inventory orders outerOrder raw).1
  constructor
  · intro member
    obtain ⟨object,objectMember,inside⟩ := List.mem_flatMap.mp member
    obtain ⟨literal,litMember,lookup⟩ := List.mem_filterMap.mp inside
    have key := inventory.mem_iff.mp (List.mem_map.mpr ⟨object,objectMember,rfl⟩)
    obtain ⟨row,rowMember,same⟩ := (current_cnf_normalization_key_member raw
      (cnfPythonFrozenKey object)).mp key
    have belongs : literal ∈ row.toFinset := by
      rw [same]
      exact List.mem_toFinset.mpr litMember
    exact ⟨row,rowMember,literal,List.mem_toFinset.mp belongs,lookup⟩
  · rintro ⟨row,rowMember,literal,litMember,lookup⟩
    have key := inventory.mem_iff.mpr
      ((current_cnf_normalization_key_member raw row.toFinset).mpr ⟨row,rowMember,rfl⟩)
    obtain ⟨object,objectMember,same⟩ := List.mem_map.mp key
    have belongs : literal ∈ object.iteration := by
      apply List.mem_toFinset.mp
      change literal ∈ cnfPythonFrozenKey object
      rw [same]
      exact List.mem_toFinset.mpr litMember
    exact List.mem_flatMap.mpr ⟨object,objectMember,List.mem_filterMap.mpr ⟨literal,belongs,lookup⟩⟩

/-- Actual signed emission followed by natAbs and the source inverse dictionary
returns the SAME name. Positive indices and both literal polarities are proved;
the zero default cannot occur on covered names. -/
theorem aes_emitted_numeric_literal_binding_roundtrip
    (state : CurrentWffVarmapState) (invariant : CurrentWffVarmapInvariant state)
    (literal : Bool × String) (covered : literal.2 ∈ state.1) :
    currentWffNumericLiteral state.2 literal ≠ 0 ∧
      cnfSourceBindingMap (currentWffVarmapBindings state.1)
        (currentWffNumericLiteral state.2 literal).natAbs = some literal.2 := by
  rcases literal with ⟨negative,wire⟩
  have lookup : state.2 wire = some (state.1.idxOf wire+1) := by
    rw [invariant.2 wire]
    simp [currentWffVarmapLookup,covered]
  have inverse := current_wff_varmap_bindings_lookup state.1 wire (state.1.idxOf wire+1)
    ((invariant.2 wire).symm.trans lookup)
  have positive : 0 < state.1.idxOf wire+1 := by omega
  generalize index_eq : state.1.idxOf wire+1 = index at lookup inverse positive
  have nonzero : (index : Int) ≠ 0 := by exact_mod_cast Nat.ne_of_gt positive
  cases negative <;> simpa [currentWffNumericLiteral,lookup] using And.intro nonzero inverse

/-- The source's normalized NUMERIC protection set is EXACTLY the emitted
named-literal support. No unused registered input or output is protected merely
because it occurs in the varmap. Duplicates/aliases/empty clauses remain valid. -/
theorem aes_emitted_numeric_normalized_protected_exact
    (orders : Nat → LinearOrder Int) (outerOrder : LinearOrder Nat)
    (rows : List (List (Bool × String)))
    (state : CurrentWffVarmapState) (invariant : CurrentWffVarmapInvariant state)
    (covered : ∀ row ∈ rows, ∀ literal ∈ row, literal.2 ∈ state.1) (name : String) :
    name ∈ (cnfPythonNormalizeIntegers orders outerOrder
      (rows.map (List.map (currentWffNumericLiteral state.2)))).flatMap (fun object =>
        object.iteration.filterMap (fun literal =>
          cnfSourceBindingMap (currentWffVarmapBindings state.1) literal.natAbs)) ↔
      name ∈ rows.flatten.map Prod.snd := by
  rw [aes_normalized_cnf_protected_membership]
  constructor
  · rintro ⟨numeric,numericMember,literal,litMember,lookup⟩
    obtain ⟨row,rowMember,rfl⟩ := List.mem_map.mp numericMember
    obtain ⟨named,namedMember,rfl⟩ := List.mem_map.mp litMember
    have same := (aes_emitted_numeric_literal_binding_roundtrip state invariant named
      (covered row rowMember named namedMember)).2
    rw [same] at lookup
    have equal : named.2 = name := Option.some.inj lookup
    exact List.mem_map.mpr ⟨named,List.mem_flatten.mpr ⟨row,rowMember,namedMember⟩,equal⟩
  · intro member
    obtain ⟨literal,flattened,same⟩ := List.mem_map.mp member
    obtain ⟨row,rowMember,litMember⟩ := List.mem_flatten.mp flattened
    refine ⟨row.map (currentWffNumericLiteral state.2),List.mem_map.mpr ⟨row,rowMember,rfl⟩,
      currentWffNumericLiteral state.2 literal,List.mem_map.mpr ⟨literal,litMember,rfl⟩,?_⟩
    rw [(aes_emitted_numeric_literal_binding_roundtrip state invariant literal
      (covered row rowMember literal litMember)).2,same]

/-- Both source whole-group decisions and the hidden list use only protected
membership, so the normalized numeric and emitted named policies are identical.
This includes partial-group decisions; it does not assume source success. -/
theorem aes_emitted_numeric_normalized_group_policy
    (orders : Nat → LinearOrder Int) (outerOrder : LinearOrder Nat)
    (rows : List (List (Bool × String)))
    (state : CurrentWffVarmapState) (invariant : CurrentWffVarmapInvariant state)
    (covered : ∀ row ∈ rows, ∀ literal ∈ row, literal.2 ∈ state.1)
    (groups : List (List String)) (referenced : List String)
    (retainedQubo : List CurrentAffineRetainedRelation) :
    let protectedNames := (cnfPythonNormalizeIntegers orders outerOrder
      (rows.map (List.map (currentWffNumericLiteral state.2)))).flatMap (fun object =>
        object.iteration.filterMap (fun literal =>
          cnfSourceBindingMap (currentWffVarmapBindings state.1) literal.natAbs))
    (∀ outputs, currentAffineRetainedGroup outputs referenced protectedNames
        (currentAffineRetainedNames retainedQubo) =
      currentAffineRetainedGroup outputs referenced (rows.flatten.map Prod.snd)
        (currentAffineRetainedNames retainedQubo)) ∧
    currentAffineRetainedHidden groups referenced protectedNames retainedQubo =
      currentAffineRetainedHidden groups referenced (rows.flatten.map Prod.snd) retainedQubo := by
  intro protectedNames
  have contains (name : String) : protectedNames.contains name = (rows.flatten.map Prod.snd).contains name := by
    apply Bool.eq_iff_iff.mpr
    simpa only [List.contains_iff_mem] using
      aes_emitted_numeric_normalized_protected_exact orders outerOrder rows state invariant covered name
  have group (outputs : List String) : currentAffineRetainedGroup outputs referenced protectedNames
      (currentAffineRetainedNames retainedQubo) =
      currentAffineRetainedGroup outputs referenced (rows.flatten.map Prod.snd)
        (currentAffineRetainedNames retainedQubo) := by
    unfold currentAffineRetainedGroup
    congr 1
    apply List.filter_congr
    intro name member
    rw [contains]
  exact ⟨group,List.flatMap_congr (fun outputs _ => group outputs)⟩

/-- Compose the actual normalization/varmap lookup expression with ONE filtered
v6 whole-cache projector. The success guard uses the actual numeric protection
set and preserves source partial-group rejection. Entire ordinary CNF, all
parity/affine rows, every QUBO predicate and every outside/protected name remain.
Source reference extraction, successful full-caller history/log-shape, QUBO
payload/energy and physical execution remain separate unproved interfaces. -/
theorem aes_mixed_normalized_numeric_cnf_v6_cache_projection {k : Nat} {α β : Type}
    [LinearOrder α] [LinearOrder β]
    (variableScore : List (Nat × (Finset String × Bool)) → String → α)
    (pivotScore : List (Nat × (Finset String × Bool)) → String →
      (Nat × (Finset String × Bool)) → β)
    (order : LinearOrder String) (preferences : Nat → Option String)
    (minimize : Nat → List Nat → List (List (List Int)))
    (state : CurrentWffBlockCacheState AesMixedCompilerKey)
    (width : ∀ entry ∈ aesMixedOrdinaryEntries state.1,
      entry.1.length = currentWffMixedRecipe.2.1 entry.2)
    (results : ∀ entry ∈ aesMixedOrdinaryEntries state.1, CurrentWffMixedEntryMinimizerResult minimize entry)
    (inputWidth : Fin k → Nat) (outputs : Fin k → Fin 32 → String)
    (inputs : (c : Fin k) → Fin (inputWidth c) → String)
    (computedMasks : Fin k → Fin 32 → Nat)
    (computedConstants : Fin k → Fin 32 → Bool)
    (shape : aesMixedAffineGroups state.1 = List.ofFn (fun c : Fin k =>
      (List.ofFn (outputs c),(List.ofFn (computedMasks c),
        List.ofFn (fun i => aesPythonBoolToNat (computedConstants c i)),
        aesPythonMixReverseBasisTuple,List.ofFn (inputs c)))))
    (orders : Nat → LinearOrder Int) (outerOrder : LinearOrder Nat)
    (varmap : CurrentWffVarmapState) (invariant : CurrentWffVarmapInvariant varmap)
    (covered : ∀ row ∈ currentWffMixedProgramNamedRows minimize (aesMixedOrdinaryEntries state.1),
      ∀ literal ∈ row, literal.2 ∈ varmap.1)
    (referenced : List String) (retainedQubo : List CurrentAffineRetainedRelation) :
    let rows := currentWffMixedProgramNamedRows minimize (aesMixedOrdinaryEntries state.1)
    let protectedNames := (cnfPythonNormalizeIntegers orders outerOrder
      (rows.map (List.map (currentWffNumericLiteral varmap.2)))).flatMap (fun object =>
        object.iteration.filterMap (fun literal =>
          cnfSourceBindingMap (currentWffVarmapBindings varmap.1) literal.natAbs))
    let groups := (aesMixedAffineGroups state.1).map Prod.fst
    (∀ wires ∈ groups,
      currentAffineRetainedGroup wires referenced protectedNames (currentAffineRetainedNames retainedQubo) = [] ∨
      (currentAffineRetainedGroup wires referenced protectedNames
        (currentAffineRetainedNames retainedQubo)).length = wires.length) →
    let raw := aesMixedJointSourceRows state.1
    let markers := (raw.filter (fun row => decide (row.1 = ∅) && row.2)).map
      (fun _ => CurrentAffineProjectedOpcode.constant true)
    let before := raw.filter (fun row => decide (row.1 ≠ ∅))
    let hidden := currentAffineRetainedHidden groups referenced protectedNames retainedQubo
    let result := currentAffineSparseRun variableScore pivotScore hidden.toFinset
      (currentAffineSparseInit before)
    let emitted := markers ++ currentAffineProjectedReturn order preferences result.2
    ∀ value : String → Bool,
      (currentAffineRetainedTruth retainedQubo value ∧
        rows.all (fun row => currentWffNamedClauseTruth row value) = true ∧
        currentAffineProjectedTruth emitted value) ↔
      ∃ original, (∀ name, name ∉ hidden → original name = value name) ∧
        (∀ name, name ∈ protectedNames → original name = value name) ∧
        currentAffineRetainedTruth retainedQubo original ∧
        CurrentWffBlockCacheSatisfied aesMixedCompilerRecipe original state := by
  intro rows protectedNames groups success raw markers before hidden result emitted value
  have policy := aes_emitted_numeric_normalized_group_policy orders outerOrder rows
    varmap invariant covered groups referenced retainedQubo
  have guard : ∀ wires ∈ groups,
      currentAffineRetainedGroup wires referenced (rows.flatten.map Prod.snd)
          (currentAffineRetainedNames retainedQubo) = [] ∨
      (currentAffineRetainedGroup wires referenced (rows.flatten.map Prod.snd)
        (currentAffineRetainedNames retainedQubo)).length = wires.length := by
    intro wires member
    rw [←policy.1 wires]
    exact success wires member
  have complete := aes_mixed_emitted_cnf_v6_cache_projection variableScore pivotScore order preferences
    minimize state width results inputWidth outputs inputs computedMasks computedConstants shape
    referenced retainedQubo guard value
  rw [←policy.2] at complete
  apply complete.trans
  apply exists_congr
  intro original
  apply and_congr Iff.rfl
  apply and_congr ?_ Iff.rfl
  constructor
  · intro frame name member
    exact frame name ((aes_emitted_numeric_normalized_protected_exact orders outerOrder rows
      varmap invariant covered name).mp member)
  · intro frame name member
    exact frame name ((aes_emitted_numeric_normalized_protected_exact orders outerOrder rows
      varmap invariant covered name).mpr member)

end CryptoQUBO
