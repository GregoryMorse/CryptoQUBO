module
public import CryptoQUBO.CurrentAffineXorProjectedEntry
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def currentXorTupleMixedNormalized {α : Type}
    (rows : List (Sum (String × (List String × Bool)) α)) : Prop :=
  ∀ row∈currentXorTupleMixedRows rows,row.2.1.Nodup

def currentXorTupleMixedRowTruth {α : Type} (otherTruth : α → (String → Bool) → Prop)
    (row : Sum (String × (List String × Bool)) α) (value : String → Bool) : Prop :=
  match row with
  | .inl item => currentAffineRowTruth
      (currentXorGreedyEquation item.1 (currentXorTupleRowToSet item).2) value
  | .inr other => otherTruth other value

def currentXorTupleMixedTruth {α : Type} (otherTruth : α → (String → Bool) → Prop)
    (rows : List (Sum (String × (List String × Bool)) α)) (value : String → Bool) : Prop :=
  CurrentXorGreedyTruth ((currentXorTupleMixedRows rows).map currentXorTupleRowToSet) value ∧
    ∀ other∈rows.filterMap (fun row => match row with | .inl _ => none | .inr item => some item),
      otherTruth other value

theorem current_xor_tuple_mixed_truth_forall {α : Type}
    (otherTruth : α → (String → Bool) → Prop)
    (rows : List (Sum (String × (List String × Bool)) α)) (value : String → Bool) :
    currentXorTupleMixedTruth otherTruth rows value ↔
      ∀ row∈rows,currentXorTupleMixedRowTruth otherTruth row value := by
  have xorMember (item : String × (List String × Bool)) :
      item∈currentXorTupleMixedRows rows ↔ Sum.inl item∈rows := by
    simp [currentXorTupleMixedRows,List.mem_filterMap]
  have otherMember (other : α) :
      other∈rows.filterMap (fun row => match row with | .inl _ => none | .inr item => some item) ↔
        Sum.inr other∈rows := by
    simp [List.mem_filterMap]
  constructor
  · rintro ⟨xorTruth,otherTruths⟩ row member
    cases row with
    | inl item =>
      exact xorTruth _ (List.mem_map.mpr ⟨item,(xorMember item).mpr member,rfl⟩)
    | inr other => exact otherTruths other ((otherMember other).mpr member)
  · intro all
    constructor
    · intro row member
      obtain ⟨item,inside,rfl⟩ := List.mem_map.mp member
      exact all _ ((xorMember item).mp inside)
    · intro other member
      exact all _ ((otherMember other).mp member)

theorem current_xor_canonical_mixed_preserves {α : Type} (key : String → String × String)
    (rows : List (Sum (String × (List String × Bool)) α))
    (normalized : currentXorTupleMixedNormalized rows)
    (otherTruth : α → (String → Bool) → Prop) (value : String → Bool) :
    currentXorTupleMixedTruth otherTruth (currentXorCanonicalMixedPass key rows) value ↔
      currentXorTupleMixedTruth otherTruth rows value := by
  exact current_xor_canonical_mixed_truth key rows normalized otherTruth value

theorem current_xor_canonical_mixed_normalized {α : Type} (key : String → String × String)
    (rows : List (Sum (String × (List String × Bool)) α)) :
    currentXorTupleMixedNormalized (currentXorCanonicalMixedPass key rows) := by
  intro row member
  rw [(current_xor_canonical_mixed_projection key rows).1] at member
  exact current_xor_canonical_source_pass_distinct key (currentXorTupleMixedRows rows) row member

theorem current_affine_serialized_mixed_input_truth (order : LinearOrder String)
    (rows : List (Finset String × Bool × Option String)) (value : String → Bool) :
    currentXorTupleMixedTruth (fun parity _ => parity=false)
      ((rows.flatMap (currentAffineSerializeProjected order)).map currentAffineOpcodeToXorMixed) value ↔
      currentAffineSystemTruth (currentAffineForgetPreferred rows) value := by
  rw [current_xor_tuple_mixed_truth_forall]
  have each (opcode : CurrentAffineProjectedOpcode)
      (member : opcode∈rows.flatMap (currentAffineSerializeProjected order)) :
      currentXorTupleMixedRowTruth (fun parity _ => parity=false)
          (currentAffineOpcodeToXorMixed opcode) value ↔
        currentAffineProjectedOpcodeTruth opcode value := by
    cases opcode with
    | constant parity => rfl
    | xorRow output inputs parity =>
      have normalized : inputs.Nodup := current_affine_projected_xor_tuples_distinct order rows
        (output,(inputs,parity)) (by
          rw [currentXorTupleMixedRows,List.mem_filterMap]
          exact ⟨currentAffineOpcodeToXorMixed (.xorRow output inputs parity),
            List.mem_map.mpr ⟨_,member,rfl⟩,rfl⟩)
      exact (current_affine_opcode_xor_mixed_truth output inputs normalized parity value).symm
  have same : (∀ row∈(rows.flatMap (currentAffineSerializeProjected order)).map currentAffineOpcodeToXorMixed,
      currentXorTupleMixedRowTruth (fun parity _ => parity=false) row value) ↔
      currentAffineProjectedTruth (rows.flatMap (currentAffineSerializeProjected order)) value := by
    constructor
    · intro all opcode member
      exact (each opcode member).mp (all _ (List.mem_map.mpr ⟨opcode,member,rfl⟩))
    · intro all row member
      obtain ⟨opcode,inside,rfl⟩ := List.mem_map.mp member
      exact (each opcode inside).mpr (all opcode inside)
  exact same.trans (current_affine_projected_rows_serialization order rows value)

theorem current_affine_projected_canonical_mixed_truth (order : LinearOrder String)
    (key : String → String × String) (rows : List (Finset String × Bool × Option String))
    (value : String → Bool) :
    currentXorTupleMixedTruth (fun parity _ => parity=false)
      (currentAffineProjectedCanonicalMixed order key rows) value ↔
      currentAffineSystemTruth (currentAffineForgetPreferred rows) value := by
  rw [currentAffineProjectedCanonicalMixed,current_xor_canonical_mixed_preserves key _
    (current_affine_projected_xor_tuples_distinct order rows)]
  exact current_affine_serialized_mixed_input_truth order rows value

def currentAffineProjectedCanonicalReturn (order : LinearOrder String)
    (key : String → String × String) (preferences : Nat → Option String)
    (rows : List (Nat × (Finset String × Bool))) : List (Sum (String × (List String × Bool)) Bool) :=
  currentXorCanonicalMixedPass key ((currentAffineProjectedReturn order preferences rows).map currentAffineOpcodeToXorMixed)

theorem current_affine_projected_canonical_return_truth (order : LinearOrder String)
    (key : String → String × String) (preferences : Nat → Option String)
    (rows : List (Nat × (Finset String × Bool))) (value : String → Bool) :
    currentXorTupleMixedTruth (fun parity _ => parity=false)
      (currentAffineProjectedCanonicalReturn order key preferences rows) value ↔
      currentAffineSystemTruth (currentAffineCleanup (rows.map Prod.snd) []) value := by
  unfold currentAffineProjectedCanonicalReturn currentAffineProjectedReturn
  rw [current_xor_canonical_mixed_preserves key _
    (current_affine_projected_xor_tuples_distinct order _)]
  rw [current_affine_serialized_mixed_input_truth,current_affine_unique_forget]
  simp only [currentAffineForgetPreferred,List.map_map,List.map_nil,Function.comp_def]

end CryptoQUBO
