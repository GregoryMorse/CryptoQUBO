module
public import CryptoQUBO.AesMixedFilteredSourceProjection
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- A data-only relation for the ENTIRE emitted named CNF. Its support contains
only literal occurrences, with their original multiplicity and order. Unused
registered inputs are not added to the protection set. -/
def aesEmittedCnfRelation (rows : List (List (Bool × String))) : CurrentAffineRetainedRelation :=
  ([],rows.flatten.map Prod.snd,fun outputs inputs =>
    outputs = [] ∧ ∃ value : String → Bool,
      (rows.flatten.map Prod.snd).map value = inputs ∧
      rows.all (fun row => currentWffNamedClauseTruth row value) = true)

theorem aes_emitted_cnf_retained_names (rows : List (List (Bool × String))) :
    currentAffineRetainedNames [aesEmittedCnfRelation rows] = rows.flatten.map Prod.snd := by
  change (rows.flatten.map Prod.snd) ++ [] = rows.flatten.map Prod.snd
  exact List.append_nil _

theorem aes_emitted_cnf_retained_truth
    (rows : List (List (Bool × String))) (value : String → Bool) :
    currentAffineRetainedTruth [aesEmittedCnfRelation rows] value ↔
      rows.all (fun row => currentWffNamedClauseTruth row value) = true := by
  have locality (other : String → Bool)
      (equal : (rows.flatten.map Prod.snd).map other = (rows.flatten.map Prod.snd).map value) :
      rows.all (fun row => currentWffNamedClauseTruth row other) =
        rows.all (fun row => currentWffNamedClauseTruth row value) := by
    have mapped : rows.map (fun row => currentWffNamedClauseTruth row other) =
        rows.map (fun row => currentWffNamedClauseTruth row value) := by
      apply List.map_congr_left
      intro row member
      have literals : row.map (fun literal => Bool.xor (other literal.2) literal.1) =
          row.map (fun literal => Bool.xor (value literal.2) literal.1) := by
        apply List.map_congr_left
        intro literal belongs
        have name : literal.2 ∈ rows.flatten.map Prod.snd :=
          List.mem_map.mpr ⟨literal,List.mem_flatten.mpr ⟨row,member,belongs⟩,rfl⟩
        rw [List.map_inj_left.mp equal literal.2 name]
      simpa only [List.any_map,Function.comp_def,currentWffNamedClauseTruth,id_eq]
        using congrArg (fun bits : List Bool => bits.any id) literals
    simpa only [List.all_map,Function.comp_def,id_eq]
      using congrArg (fun bits : List Bool => bits.all id) mapped
  constructor
  · intro retained
    obtain ⟨_,other,equal,truth⟩ := retained (aesEmittedCnfRelation rows) (by simp)
    exact (locality other equal) ▸ truth
  · intro truth relation member
    have same : relation = aesEmittedCnfRelation rows := by simpa using member
    subst relation
    exact ⟨rfl,value,rfl,truth⟩

/-- Literal source success condition: the selected group is empty or has the
FULL output length. A nonempty proper group raises ValueError in v6. Under
this condition, adding predicates supported on protected names cannot create
an extra whole-group retention. No successful-source condition is omitted. -/
theorem current_affine_emitted_cnf_group_policy
    (outputs referenced protectedNames retained extra : List String)
    (covered : ∀ name ∈ extra, name ∈ protectedNames)
    (success : currentAffineRetainedGroup outputs referenced protectedNames retained = [] ∨
      (currentAffineRetainedGroup outputs referenced protectedNames retained).length = outputs.length) :
    currentAffineRetainedGroup outputs referenced protectedNames (retained ++ extra) =
      currentAffineRetainedGroup outputs referenced protectedNames retained := by
  have guards : outputs.any (fun name => (retained ++ extra).contains name) = true ↔
      outputs.any (fun name => retained.contains name) = true ∨
        outputs.any (fun name => extra.contains name) = true := by
    simp only [List.any_eq_true,List.contains_iff_mem,List.mem_append,and_or_left,exists_or]
  unfold currentAffineRetainedGroup at success ⊢
  by_cases old : outputs.any (fun name => retained.contains name) = true
  · rw [ite_eq_left old,ite_eq_left (guards.mpr (Or.inl old))]
  · rw [ite_eq_right old] at success ⊢
    by_cases added : outputs.any (fun name => extra.contains name) = true
    · rw [ite_eq_left (guards.mpr (Or.inr added))]
      obtain ⟨name,member,belongs⟩ := List.any_eq_true.mp added
      have protectedMember := covered name (by simpa using belongs)
      have absent : name ∉ outputs.filter (fun name => referenced.contains name && !protectedNames.contains name) := by
        simp [protectedMember]
      rcases success with empty | full
      · exact empty.symm
      · have all := List.length_filter_eq_length_iff.mp full name member
        exact False.elim (absent (List.mem_filter.mpr ⟨member,all⟩))
    · have no : ¬outputs.any (fun name => (retained ++ extra).contains name) = true :=
        fun h => (guards.mp h).elim old added
      rw [ite_eq_right no]

theorem current_affine_emitted_cnf_hidden_policy
    (groups : List (List String)) (referenced protectedNames : List String)
    (retained extra : List CurrentAffineRetainedRelation)
    (covered : ∀ name ∈ currentAffineRetainedNames extra, name ∈ protectedNames)
    (success : ∀ outputs ∈ groups,
      currentAffineRetainedGroup outputs referenced protectedNames (currentAffineRetainedNames retained) = [] ∨
      (currentAffineRetainedGroup outputs referenced protectedNames
        (currentAffineRetainedNames retained)).length = outputs.length) :
    currentAffineRetainedHidden groups referenced protectedNames (retained ++ extra) =
      currentAffineRetainedHidden groups referenced protectedNames retained := by
  unfold currentAffineRetainedHidden
  apply List.flatMap_congr
  intro outputs member
  have names : currentAffineRetainedNames (retained ++ extra) =
      currentAffineRetainedNames retained ++ currentAffineRetainedNames extra := by
    simp only [currentAffineRetainedNames,List.flatMap_append]
  rw [names]
  exact current_affine_emitted_cnf_group_policy outputs referenced protectedNames
    (currentAffineRetainedNames retained) (currentAffineRetainedNames extra) covered (success outputs member)

/-- Replace broad registered-dependency predicates by the actual full named
CNF emitted by scalar/AND/OR/fallback entries. Parity remains in the SAME raw
row system. Every original entry and every fallback minimizer contract remains
present; no successful cache valuation is supplied as a premise. -/
theorem aes_mixed_emitted_cnf_cache_truth {k : Nat}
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
    (value : String → Bool) :
    ((currentWffMixedProgramNamedRows minimize (aesMixedOrdinaryEntries state.1)).all
        (fun row => currentWffNamedClauseTruth row value) = true ∧
      currentAffineSystemTruth (aesMixedJointSourceRows state.1) value) ↔
      CurrentWffBlockCacheSatisfied aesMixedCompilerRecipe value state := by
  have joint := aes_mixed_joint_source_cache_truth state inputWidth outputs inputs
    computedMasks computedConstants shape value
  constructor
  · rintro ⟨cnf,rows⟩
    apply joint.mp
    refine ⟨?_,rows⟩
    intro relation member
    obtain ⟨entry,filtered,rfl⟩ := List.mem_map.mp member
    obtain ⟨entryMember,notParity⟩ := List.mem_filter.mp filtered
    have deferred : currentWffMixedEntryDeferred entry value = true := by
      rcases entry with ⟨wires,key⟩
      cases key with
      | inr table => rfl
      | inl old =>
        have one : wires.length = 1 := width (wires,.inl old) entryMember
        obtain ⟨out,rfl⟩ := List.length_eq_one_iff.mp one
        cases old with
        | inl scalar => rfl
        | inr logical =>
          cases logical with
          | conjunction payload inputs | disjunction payload inputs => rfl
          | parity payload inputs | negatedParity payload inputs => simp [aesMixedOrdinaryParityRow] at notParity
    apply (aes_mixed_ordinary_relation_truth entry value).mpr
    apply (current_wff_mixed_entry_named_deferred_relation minimize entry
      (width entry entryMember) (results entry entryMember) value).mp
    refine ⟨List.all_eq_true.mpr ?_,deferred⟩
    intro row present
    exact List.all_eq_true.mp cnf row (List.mem_flatMap.mpr ⟨entry,entryMember,present⟩)
  · intro cache
    have cnf := (current_wff_mixed_program_named_deferred_relation minimize
      (aesMixedOrdinaryEntries state.1) width results value).mpr (by
        intro entry member
        exact cache entry.1 (.inl entry.2)
          ((aes_mixed_ordinary_entries_mem state.1 entry.1 entry.2).mp member))
    exact ⟨List.all_eq_true.mpr cnf.1,(joint.mpr cache).2⟩

/-- ONE total filtered v6 projector with exact EMITTED CNF support rather than
unused registered inputs. Its hidden group is computed using ONLY actual
retained QUBO relation names. The literal partial-group success guard proves
that adding emitted-CNF predicates does not over-retain a group. Initial empty
contradictions, all ordinary parity/affine rows, the ENTIRE cache and all extra
retained relations are composed. Source reference extraction, numeric varmap/
normalization, full caller log-shape, QUBO payload/energy and physical execution
remain separate contracts; none is claimed by this theorem. -/
theorem aes_mixed_emitted_cnf_v6_cache_projection {k : Nat} {α β : Type}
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
    (referenced : List String) (retainedQubo : List CurrentAffineRetainedRelation) :
    let rows := currentWffMixedProgramNamedRows minimize (aesMixedOrdinaryEntries state.1)
    let protectedNames := rows.flatten.map Prod.snd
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
  let relations := retainedQubo ++ [aesEmittedCnfRelation rows]
  have policy := current_affine_emitted_cnf_hidden_policy groups referenced protectedNames
    retainedQubo [aesEmittedCnfRelation rows] (by
      intro name member
      rw [aes_emitted_cnf_retained_names] at member
      exact member) success
  have projection := current_affine_protected_projector_complete variableScore pivotScore
    order preferences groups referenced protectedNames relations before value
  change currentAffineRetainedHidden groups referenced protectedNames relations = hidden at policy
  rw [policy] at projection
  have marker_frame (original : String → Bool) :
      currentAffineProjectedTruth markers original ↔ currentAffineProjectedTruth markers value := by
    simp only [markers,currentAffineProjectedTruth,List.forall_mem_map,currentAffineProjectedOpcodeTruth]
  have retained (original : String → Bool) : currentAffineRetainedTruth relations original ↔
      currentAffineRetainedTruth retainedQubo original ∧
        rows.all (fun row => currentWffNamedClauseTruth row original) = true := by
    exact (List.forall_mem_append).trans (and_congr Iff.rfl (aes_emitted_cnf_retained_truth rows original))
  have cache := aes_mixed_emitted_cnf_cache_truth minimize state width results inputWidth
    outputs inputs computedMasks computedConstants shape
  constructor
  · rintro ⟨qubo,cnf,emission⟩
    have initial : currentAffineProjectedTruth markers value :=
      fun opcode member => emission opcode (List.mem_append_left _ member)
    have projected : currentAffineProjectedTruth
        (currentAffineProjectedReturn order preferences result.2) value :=
      fun opcode member => emission opcode (List.mem_append_right _ member)
    obtain ⟨original,frame,keptProtected,holds,filtered⟩ :=
      projection.mp ⟨(retained value).mpr ⟨qubo,cnf⟩,projected⟩
    have allRows := (current_affine_v6_initial_empty_rows_truth raw original).mp
      ⟨(marker_frame original).mpr initial,filtered⟩
    have split := (retained original).mp holds
    exact ⟨original,frame,keptProtected,split.1,(cache original).mp ⟨split.2,allRows⟩⟩
  · rintro ⟨original,frame,keptProtected,qubo,satisfied⟩
    obtain ⟨cnf,allRows⟩ := (cache original).mpr satisfied
    obtain ⟨initial,filtered⟩ := (current_affine_v6_initial_empty_rows_truth raw original).mpr allRows
    obtain ⟨holds,projected⟩ := projection.mpr
      ⟨original,frame,keptProtected,(retained original).mpr ⟨qubo,cnf⟩,filtered⟩
    obtain ⟨qubo,cnf⟩ := (retained value).mp holds
    refine ⟨qubo,cnf,?_⟩
    intro opcode member
    rcases List.mem_append.mp member with first | last
    · exact (marker_frame original).mp initial opcode first
    · exact projected opcode last

end CryptoQUBO
