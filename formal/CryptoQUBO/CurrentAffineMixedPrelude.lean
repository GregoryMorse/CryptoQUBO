module
public import CryptoQUBO.CurrentAffineProjectedSerialization
public import CryptoQUBO.CurrentMixedSourceDriver
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- The corrected source emits a zero-arity constant marker for a contradiction.
def currentAffineConstantQuadratic (parity : Bool) : Quadratic (0+0) :=
  ⟨(natBit parity : Int),fun i => Fin.elim0 i,fun i => Fin.elim0 i⟩

def currentAffineOpcodeMap : CurrentAffineProjectedOpcode → MixedSourceMap
  | .constant parity => .inr ⟨0,0,(fun i => Fin.elim0 i),(fun i => Fin.elim0 i),
      currentAffineConstantQuadratic parity,(fun _ => parity=false)⟩
  | .xorRow output inputs parity => .inl (!parity,inputs,output)

def currentAffineOpcodeMaps (opcodes : List CurrentAffineProjectedOpcode) : List MixedSourceMap :=
  opcodes.map currentAffineOpcodeMap

theorem current_affine_unsigned_count_parity (inputs : List String) (value : String → Bool) :
    pesCallerSignedCount (inputs.map (fun name => (false,name))) value%2=
      natBit (currentXorListParity inputs value) := by
  induction inputs with
  | nil => simp [pesCallerSignedCount,currentXorListParity,natBit]
  | cons name inputs ih =>
    have step : pesCallerSignedCount ((name::inputs).map (fun name => (false,name))) value=
        natBit (value name)+pesCallerSignedCount (inputs.map (fun name => (false,name))) value := by
      simp [pesCallerSignedCount]
    rw [step,Nat.add_mod,ih]
    change (natBit (value name)%2+natBit (currentXorListParity inputs value))%2=
      natBit (Bool.xor (value name) (currentXorListParity inputs value))
    cases value name <;> cases currentXorListParity inputs value <;> rfl

theorem current_affine_prelude_signed_relation (output : String) (inputs : List String)
    (parity : Bool) (value : String → Bool) :
    MixedSourceSatisfied value (.inl (!parity,inputs,output)) ↔
      value output=Bool.xor parity (currentXorListParity inputs value) := by
  change pesCallerSignedCount (cnfPreludeSourceRow (!parity) inputs output) value%2=1 ↔ _
  rw [cnfPreludeSourceRow,current_pes_split_signed_append,Nat.add_mod,
    current_affine_unsigned_count_parity]
  simp only [pesCallerSignedCount,List.map_singleton,List.sum_singleton]
  cases parity <;> cases value output <;> cases currentXorListParity inputs value <;>
    simp [natBit]

theorem current_affine_opcode_map_provider (opcode : CurrentAffineProjectedOpcode) :
    MixedSourceProvider (currentAffineOpcodeMap opcode) := by
  cases opcode with
  | constant parity =>
    change IlpFunctionProvider (currentAffineConstantQuadratic parity) _ _
    cases parity <;> simp [IlpFunctionProvider,currentAffineConstantQuadratic,Quadratic.eval,natBit]
  | xorRow output inputs parity => trivial

theorem current_affine_opcode_map_truth (opcode : CurrentAffineProjectedOpcode)
    (value : String → Bool) :
    MixedSourceSatisfied value (currentAffineOpcodeMap opcode) ↔
      currentAffineProjectedOpcodeTruth opcode value := by
  cases opcode with
  | constant parity => rfl
  | xorRow output inputs parity => exact current_affine_prelude_signed_relation output inputs parity value

theorem current_affine_opcode_maps_complete (opcodes : List CurrentAffineProjectedOpcode)
    (value : String → Bool) :
    (∀ map∈currentAffineOpcodeMaps opcodes,MixedSourceProvider map) ∧
    ((∀ map∈currentAffineOpcodeMaps opcodes,MixedSourceSatisfied value map) ↔
      currentAffineProjectedTruth opcodes value) := by
  constructor
  · intro map member
    obtain ⟨opcode,_,rfl⟩ := List.mem_map.mp member
    exact current_affine_opcode_map_provider opcode
  · simp only [currentAffineOpcodeMaps,List.forall_mem_map,current_affine_opcode_map_truth,
      currentAffineProjectedTruth]

-- A retained marker observes its ordered input/output wire list. This adapter
-- supplies its predicate from the SAME existing MixedSourceMap, without an oracle.
def currentAffineMixedRetainedRelation (map : MixedSourceMap) : CurrentAffineRetainedRelation :=
  ([],mixedSourceWires map,fun _ bits => ∃ value : String → Bool,
    (mixedSourceWires map).map value=bits ∧ MixedSourceSatisfied value map)

def currentAffineMixedRetainedRelations (maps : List MixedSourceMap) :
    List CurrentAffineRetainedRelation := maps.map currentAffineMixedRetainedRelation

theorem current_affine_mixed_retained_relation_truth (map : MixedSourceMap)
    (value : String → Bool) :
    (currentAffineMixedRetainedRelation map).2.2 ([] : List Bool)
      ((mixedSourceWires map).map value) ↔ MixedSourceSatisfied value map := by
  change (∃ other : String → Bool,(mixedSourceWires map).map other=
    (mixedSourceWires map).map value ∧ MixedSourceSatisfied other map) ↔ _
  constructor
  · rintro ⟨other,agreement,satisfied⟩
    exact (current_mixed_source_satisfied_frame map other value
      (List.map_inj_left.mp agreement)).mp satisfied
  · intro satisfied
    exact ⟨value,rfl,satisfied⟩

theorem current_affine_mixed_retained_relations_truth (maps : List MixedSourceMap)
    (value : String → Bool) :
    (∀ map∈maps,MixedSourceSatisfied value map) ↔
      currentAffineRetainedTruth (currentAffineMixedRetainedRelations maps) value := by
  simp only [currentAffineRetainedTruth,currentAffineMixedRetainedRelations,List.forall_mem_map,
    currentAffineMixedRetainedRelation,List.map_nil]
  exact forall_congr' (fun map => forall_congr' (fun _ =>
    (current_affine_mixed_retained_relation_truth map value).symm))

theorem current_affine_mixed_retained_relations_names (maps : List MixedSourceMap) :
    currentAffineRetainedNames (currentAffineMixedRetainedRelations maps)=
      maps.flatMap mixedSourceWires := by
  simp [currentAffineRetainedNames,currentAffineMixedRetainedRelations,
    currentAffineMixedRetainedRelation,List.flatMap_map]

end CryptoQUBO
