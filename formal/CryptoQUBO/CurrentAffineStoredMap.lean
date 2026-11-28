module
public import CryptoQUBO.CurrentXorTupleOtherPayloads
public import CryptoQUBO.CurrentAffineMixedPrelude
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Ordered raw outputs, ordered raw inputs, and the SAME stored compiled map. -/
def CurrentAffineStoredMap := List String × List String × MixedSourceMap

/-- Source ilp_to_bqm is called on input_tuple ++ output_tuple, in this order. -/
def CurrentAffineStoredMapEncoded (entry : CurrentAffineStoredMap) : Prop :=
  mixedSourceWires entry.2.2=entry.2.1++entry.1

def currentAffineStoredMapRelation (entry : CurrentAffineStoredMap) : CurrentAffineRetainedRelation :=
  (entry.1,entry.2.1,fun outputBits inputBits => ∃ value : String → Bool,
    entry.1.map value=outputBits ∧ entry.2.1.map value=inputBits ∧ MixedSourceSatisfied value entry.2.2)

theorem current_affine_stored_map_relation_truth (entry : CurrentAffineStoredMap)
    (encoded : CurrentAffineStoredMapEncoded entry) (value : String → Bool) :
    (currentAffineStoredMapRelation entry).2.2 (entry.1.map value) (entry.2.1.map value) ↔
      MixedSourceSatisfied value entry.2.2 := by
  constructor
  · rintro ⟨other,outputs,inputs,satisfied⟩
    apply (current_mixed_source_satisfied_frame entry.2.2 other value _).mp satisfied
    intro name member
    rw [encoded] at member
    rcases List.mem_append.mp member with input | output
    · exact List.map_inj_left.mp inputs name input
    · exact List.map_inj_left.mp outputs name output
  · intro satisfied
    exact ⟨value,rfl,rfl,satisfied⟩

def currentAffineStoredMapRelations (entries : List CurrentAffineStoredMap) : List CurrentAffineRetainedRelation :=
  entries.map currentAffineStoredMapRelation

def currentAffineStoredMaps (entries : List CurrentAffineStoredMap) : List MixedSourceMap :=
  entries.map (fun entry => entry.2.2)

theorem current_affine_stored_map_relations_truth (entries : List CurrentAffineStoredMap)
    (encoded : ∀ entry∈entries,CurrentAffineStoredMapEncoded entry) (value : String → Bool) :
    (∀ map∈currentAffineStoredMaps entries,MixedSourceSatisfied value map) ↔
      currentAffineRetainedTruth (currentAffineStoredMapRelations entries) value := by
  simp only [currentAffineStoredMaps,currentAffineRetainedTruth,currentAffineStoredMapRelations,List.forall_mem_map]
  exact forall_congr' (fun entry => forall_congr' (fun member =>
    (current_affine_stored_map_relation_truth entry (encoded entry member) value).symm))

/-- Exact raw readiness views; no output/input split is reconstructed from the compiled map. -/
def currentAffineStoredInputs : Sum CurrentAffineStoredMap Bool → Finset String
  | .inl entry => entry.2.1.toFinset
  | .inr _ => ∅

def currentAffineStoredOutputs : Sum CurrentAffineStoredMap Bool → Finset String
  | .inl entry => entry.1.toFinset
  | .inr _ => ∅

def currentAffineStoredTruth : Sum CurrentAffineStoredMap Bool → (String → Bool) → Prop
  | .inl entry,value => MixedSourceSatisfied value entry.2.2
  | .inr parity,_ => parity=false

end CryptoQUBO
