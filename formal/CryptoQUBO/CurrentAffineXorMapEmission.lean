module
public import CryptoQUBO.CurrentAffineStoredMap
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def currentAffineStoredOpcode : CurrentAffineProjectedOpcode →
    Sum (String × (List String × Bool)) (Sum CurrentAffineStoredMap Bool)
  | .xorRow output inputs parity => .inl (output,(inputs,parity))
  | .constant parity => .inr (.inr parity)

def currentAffineStoredPrepared (order : LinearOrder String) (preferences : Nat → Option String)
    (entries : List CurrentAffineStoredMap) (rows : List (Nat × (Finset String × Bool))) :
    List (Sum (String × (List String × Bool)) (Sum CurrentAffineStoredMap Bool)) :=
  entries.map (fun entry => Sum.inr (Sum.inl entry)) ++
    (currentAffineProjectedReturn order preferences rows).map currentAffineStoredOpcode

theorem current_affine_stored_prepared_normalized (order : LinearOrder String)
    (preferences : Nat → Option String) (entries : List CurrentAffineStoredMap)
    (rows : List (Nat × (Finset String × Bool))) :
    currentXorTupleMixedNormalized (currentAffineStoredPrepared order preferences entries rows) := by
  have projection : currentXorTupleMixedRows (currentAffineStoredPrepared order preferences entries rows)=
      currentXorTupleMixedRows ((currentAffineProjectedReturn order preferences rows).map currentAffineOpcodeToXorMixed) := by
    simp only [currentAffineStoredPrepared,currentXorTupleMixedRows,List.filterMap_append,List.filterMap_map]
    have empty : entries.filterMap (fun entry =>
        match (Sum.inr (Sum.inl entry) : Sum (String × (List String × Bool)) (Sum CurrentAffineStoredMap Bool)) with
        | .inl row => some row | .inr _ => none)=[] := by simp
    simp only [Function.comp_def] at *
    rw [empty,List.nil_append]
    congr 1
    funext opcode
    cases opcode <;> rfl
  intro row member
  rw [projection] at member
  unfold currentAffineProjectedReturn at member
  exact current_affine_projected_xor_tuples_distinct order _ row member

theorem current_affine_stored_prepared_truth (order : LinearOrder String)
    (preferences : Nat → Option String) (entries : List CurrentAffineStoredMap)
    (rows : List (Nat × (Finset String × Bool))) (value : String → Bool) :
    currentXorTupleMixedTruth currentAffineStoredTruth
      (currentAffineStoredPrepared order preferences entries rows) value ↔
      (∀ map∈currentAffineStoredMaps entries,MixedSourceSatisfied value map) ∧
        currentAffineProjectedTruth (currentAffineProjectedReturn order preferences rows) value := by
  rw [current_xor_tuple_mixed_truth_forall]
  have each (opcode : CurrentAffineProjectedOpcode)
      (member : opcode∈currentAffineProjectedReturn order preferences rows) :
      currentXorTupleMixedRowTruth currentAffineStoredTruth (currentAffineStoredOpcode opcode) value ↔
        currentAffineProjectedOpcodeTruth opcode value := by
    cases opcode with
    | constant parity => rfl
    | xorRow output inputs parity =>
      have normalized : inputs.Nodup := current_affine_stored_prepared_normalized order preferences entries rows
        (output,(inputs,parity)) (by
          rw [currentXorTupleMixedRows,List.mem_filterMap]
          exact ⟨currentAffineStoredOpcode (.xorRow output inputs parity),
            List.mem_append_right _ (List.mem_map.mpr ⟨_,member,rfl⟩),rfl⟩)
      exact (current_affine_opcode_xor_mixed_truth output inputs normalized parity value).symm
  constructor
  · intro all
    constructor
    · intro map member
      obtain ⟨entry,inside,rfl⟩ := List.mem_map.mp member
      exact all _ (List.mem_append_left _ (List.mem_map.mpr ⟨entry,inside,rfl⟩))
    · intro opcode member
      exact (each opcode member).mp (all _ (List.mem_append_right _ (List.mem_map.mpr ⟨opcode,member,rfl⟩)))
  · rintro ⟨retained,projected⟩ row member
    rcases List.mem_append.mp member with old | emitted
    · obtain ⟨entry,inside,rfl⟩ := List.mem_map.mp old
      exact retained _ (List.mem_map.mpr ⟨entry,inside,rfl⟩)
    · obtain ⟨opcode,inside,rfl⟩ := List.mem_map.mp emitted
      exact (each opcode inside).mpr (projected opcode inside)

/-- Literal post-simplification emission returns the SAME stored marker map. -/
def currentAffineStoredEmit :
    Sum (String × (List String × Bool)) (Sum CurrentAffineStoredMap Bool) → MixedSourceMap
  | .inl row => currentAffineOpcodeMap (.xorRow row.1 row.2.1 row.2.2)
  | .inr (.inl entry) => entry.2.2
  | .inr (.inr parity) => currentAffineOpcodeMap (.constant parity)

theorem current_affine_stored_emit_truth
    (rows : List (Sum (String × (List String × Bool)) (Sum CurrentAffineStoredMap Bool)))
    (normalized : currentXorTupleMixedNormalized rows) (value : String → Bool) :
    (∀ map∈rows.map currentAffineStoredEmit,MixedSourceSatisfied value map) ↔
      currentXorTupleMixedTruth currentAffineStoredTruth rows value := by
  rw [List.forall_mem_map,current_xor_tuple_mixed_truth_forall]
  apply forall_congr'
  intro row
  apply forall_congr'
  intro member
  cases row with
  | inl item =>
    have distinct := normalized item (by
      rw [currentXorTupleMixedRows,List.mem_filterMap]
      exact ⟨.inl item,member,rfl⟩)
    exact (current_affine_opcode_map_truth (.xorRow item.1 item.2.1 item.2.2) value).trans
      (current_affine_opcode_xor_mixed_truth item.1 item.2.1 distinct item.2.2 value)
  | inr other => cases other <;> rfl

def currentAffineStoredSimplifiedRows (order : LinearOrder String) (key : String → String × String)
    (preferences : Nat → Option String) (fixedPoint : Bool)
    (entries : List CurrentAffineStoredMap) (rows : List (Nat × (Finset String × Bool))) :
    List (Sum (String × (List String × Bool)) (Sum CurrentAffineStoredMap Bool)) :=
  currentXorTupleNonoptimizingReturn key currentAffineStoredInputs currentAffineStoredOutputs fixedPoint
    (currentAffineStoredPrepared order preferences entries rows)

def currentAffineStoredSimplifiedMaps (order : LinearOrder String) (key : String → String × String)
    (preferences : Nat → Option String) (fixedPoint : Bool)
    (entries : List CurrentAffineStoredMap) (rows : List (Nat × (Finset String × Bool))) : List MixedSourceMap :=
  (currentAffineStoredSimplifiedRows order key preferences fixedPoint entries rows).map currentAffineStoredEmit

theorem current_affine_stored_simplified_maps_truth (order : LinearOrder String) (key : String → String × String)
    (preferences : Nat → Option String) (fixedPoint : Bool)
    (entries : List CurrentAffineStoredMap) (rows : List (Nat × (Finset String × Bool)))
    (value : String → Bool) :
    (∀ map∈currentAffineStoredSimplifiedMaps order key preferences fixedPoint entries rows,MixedSourceSatisfied value map) ↔
      (∀ map∈currentAffineStoredMaps entries,MixedSourceSatisfied value map) ∧
        currentAffineProjectedTruth (currentAffineProjectedReturn order preferences rows) value := by
  unfold currentAffineStoredSimplifiedMaps currentAffineStoredSimplifiedRows
  rw [current_affine_stored_emit_truth _
    (current_xor_tuple_nonoptimizing_return_normalized key _ _ fixedPoint _
      (current_affine_stored_prepared_normalized order preferences entries rows))]
  rw [current_xor_tuple_nonoptimizing_return_truth key _ _ fixedPoint _
    (current_affine_stored_prepared_normalized order preferences entries rows)]
  exact current_affine_stored_prepared_truth order preferences entries rows value

theorem current_affine_stored_simplified_maps_providers (order : LinearOrder String) (key : String → String × String)
    (preferences : Nat → Option String) (fixedPoint : Bool)
    (entries : List CurrentAffineStoredMap) (rows : List (Nat × (Finset String × Bool)))
    (providers : ∀ map∈currentAffineStoredMaps entries,MixedSourceProvider map) :
    ∀ map∈currentAffineStoredSimplifiedMaps order key preferences fixedPoint entries rows,MixedSourceProvider map := by
  intro map member
  obtain ⟨row,inside,rfl⟩ := List.mem_map.mp member
  cases row with
  | inl item => exact current_affine_opcode_map_provider (.xorRow item.1 item.2.1 item.2.2)
  | inr other =>
    cases other with
    | inr parity => exact current_affine_opcode_map_provider (.constant parity)
    | inl entry =>
      have perm := current_xor_tuple_nonoptimizing_return_other_payloads key currentAffineStoredInputs
        currentAffineStoredOutputs fixedPoint (currentAffineStoredPrepared order preferences entries rows)
      have payload : Sum.inl entry∈currentXorTupleOtherPayloads
          (currentAffineStoredPrepared order preferences entries rows) := perm.mem_iff.mp (by
        rw [currentXorTupleOtherPayloads,List.mem_filterMap]
        exact ⟨.inr (.inl entry),inside,rfl⟩)
      have original : Sum.inr (Sum.inl entry)∈currentAffineStoredPrepared order preferences entries rows := by
        rw [currentXorTupleOtherPayloads,List.mem_filterMap] at payload
        obtain ⟨prior,belongs,decoded⟩ := payload
        cases prior with
        | inl item => simp at decoded
        | inr other =>
          have same : other=Sum.inl entry := Option.some.inj decoded
          subst other
          exact belongs
      rcases List.mem_append.mp original with retained | emitted
      · obtain ⟨stored,belongs,same⟩ := List.mem_map.mp retained
        have equal : stored=entry := by simpa only [Sum.inr.injEq,Sum.inl.injEq] using same
        subst entry
        exact providers _ (List.mem_map.mpr ⟨stored,belongs,rfl⟩)
      · obtain ⟨opcode,_,same⟩ := List.mem_map.mp emitted
        cases opcode <;> simp [currentAffineStoredOpcode] at same

/-- Entire simplified emitted stream and SAME protected/original witness. -/
theorem current_affine_stored_simplifier_protected_complete {α β : Type} [LinearOrder α] [LinearOrder β]
    (variableScore : List (Nat × (Finset String × Bool)) → String → α)
    (pivotScore : List (Nat × (Finset String × Bool)) → String → (Nat × (Finset String × Bool)) → β)
    (order : LinearOrder String) (key : String → String × String)
    (preferences : Nat → Option String) (fixedPoint : Bool)
    (groups : List (List String)) (referenced protectedNames : List String)
    (entries : List CurrentAffineStoredMap) (encoded : ∀ entry∈entries,CurrentAffineStoredMapEncoded entry)
    (before : List (Finset String × Bool)) (value : String → Bool) :
    let relations := currentAffineStoredMapRelations entries
    let hidden := currentAffineRetainedHidden groups referenced protectedNames relations
    let result := currentAffineSparseRun variableScore pivotScore hidden.toFinset (currentAffineSparseInit before)
    (∀ map∈currentAffineStoredSimplifiedMaps order key preferences fixedPoint entries result.2,MixedSourceSatisfied value map) ↔
      ∃ original,(∀ name,name∉hidden → original name=value name) ∧
        (∀ name,name∈protectedNames → original name=value name) ∧
        currentAffineRetainedTruth relations original ∧ currentAffineSystemTruth before original := by
  dsimp only
  rw [current_affine_stored_simplified_maps_truth,current_affine_stored_map_relations_truth entries encoded value]
  exact current_affine_protected_projector_complete variableScore pivotScore order preferences groups referenced
    protectedNames (currentAffineStoredMapRelations entries) before value

end CryptoQUBO
