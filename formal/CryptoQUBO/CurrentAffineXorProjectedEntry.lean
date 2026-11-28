module
public import CryptoQUBO.CurrentXorCanonicalMixedCaller
public import CryptoQUBO.CurrentAffineProjectedSerialization
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- The corrected source emits empty XOR metadata; this is its typed opcode view.
    Constant-one contradictions remain non-XOR payloads and are never dropped. -/
def currentAffineOpcodeToXorMixed : CurrentAffineProjectedOpcode →
    Sum (String × (List String × Bool)) Bool
  | .xorRow output inputs parity => .inl (output,(inputs,parity))
  | .constant parity => .inr parity

/-- Distinct tuples are DERIVED from actual projected serialization, not supplied
    as a normalization oracle by the final projected-entry caller. -/
theorem current_affine_projected_xor_tuples_distinct (order : LinearOrder String)
    (rows : List (Finset String × Bool × Option String))
    (row : String × (List String × Bool))
    (member : row∈currentXorTupleMixedRows
      ((rows.flatMap (currentAffineSerializeProjected order)).map currentAffineOpcodeToXorMixed)) :
    row.2.1.Nodup := by
  let _ : LinearOrder String := order
  rw [currentXorTupleMixedRows,List.filterMap_map] at member
  obtain ⟨opcode,opcodeMember,decoded⟩ := List.mem_filterMap.mp member
  cases opcode with
  | constant parity => simp [currentAffineOpcodeToXorMixed] at decoded
  | xorRow output inputs parity =>
    have same : (output,(inputs,parity))=row := by
      simpa only [Function.comp_apply,currentAffineOpcodeToXorMixed,Option.some.injEq] using decoded
    subst row
    obtain ⟨source,_,emitted⟩ := List.mem_flatMap.mp opcodeMember
    unfold currentAffineSerializeProjected at emitted
    split_ifs at emitted with nonempty parityFlag
    · simp only [List.mem_singleton] at emitted
      cases emitted
      exact Finset.sort_nodup _ _
    · simp at emitted
    · simp at emitted

/-- A serialized XOR tuple means the same full equation, including aliases. -/
theorem current_affine_opcode_xor_mixed_truth (output : String) (inputs : List String)
    (normalized : inputs.Nodup) (parity : Bool) (value : String → Bool) :
    currentAffineProjectedOpcodeTruth (.xorRow output inputs parity) value ↔
      currentAffineRowTruth (currentXorGreedyEquation output (inputs.toFinset,parity)) value := by
  have singleton : currentXorSetParity {output} value=value output := by
    simp [currentXorSetParity]
  simp only [currentAffineProjectedOpcodeTruth,currentAffineRowTruth,currentXorGreedyEquation]
  rw [current_xor_set_symmDiff_parity,current_xor_nodup_enumeration_parity inputs normalized value,singleton]
  cases value output <;> cases currentXorListParity inputs value <;> cases parity <;> decide

/-- Feed the ACTUAL emitted projected opcodes through the canonical mixed caller.
    Original full projector/retained/cache/entry composition is the next contract. -/
def currentAffineProjectedCanonicalMixed (order : LinearOrder String)
    (key : String → String × String) (rows : List (Finset String × Bool × Option String)) :
    List (Sum (String × (List String × Bool)) Bool) :=
  currentXorCanonicalMixedPass key
    ((rows.flatMap (currentAffineSerializeProjected order)).map currentAffineOpcodeToXorMixed)

end CryptoQUBO
