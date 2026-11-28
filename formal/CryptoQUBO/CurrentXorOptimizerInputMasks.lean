module
public import CryptoQUBO.CurrentXorOptimizerInputSupport
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Corrected source sorts the COMPLETE raw inventory, including canceled outputs. -/
def currentXorOptimizerInputLabels (key : String → String × String)
    (rows : List (String × (List String × Bool))) : List String :=
  currentXorCanonicalNames key (rows.map currentXorTupleRowToSet)

/-- SAME source SUM over the odd full support; no carry from repeated inputs. -/
def currentXorOptimizerInputMask (key : String → String × String)
    (rows : List (String × (List String × Bool))) (row : String × (List String × Bool)) : Nat :=
  currentXorNameSetMask (currentXorOptimizerInputLabels key rows) (currentXorOptimizerFullSupport row)

theorem current_xor_optimizer_input_labels_raw (key : String → String × String)
    (rows : List (String × (List String × Bool)))
    (row : String × (List String × Bool)) (member : row∈rows) :
    row.1∈currentXorOptimizerInputLabels key rows ∧
      ∀ name∈row.2.1,name∈currentXorOptimizerInputLabels key rows := by
  have h := current_xor_canonical_names_row key (rows.map currentXorTupleRowToSet)
    (currentXorTupleRowToSet row) (List.mem_map.mpr ⟨row,member,rfl⟩)
  exact ⟨h.1,fun name inside => h.2 name (List.mem_toFinset.mpr inside)⟩

theorem current_xor_optimizer_full_support_covered (key : String → String × String)
    (rows : List (String × (List String × Bool)))
    (row : String × (List String × Bool)) (member : row∈rows) :
    ∀ name∈currentXorOptimizerFullSupport row,name∈currentXorOptimizerInputLabels key rows := by
  intro name inside
  have raw : name∈row.1::row.2.1 := List.mem_toFinset.mp
    (current_xor_optimizer_full_support_raw_inventory row inside)
  rcases List.mem_cons.mp raw with rfl | input
  · exact (current_xor_optimizer_input_labels_raw key rows row member).1
  · exact (current_xor_optimizer_input_labels_raw key rows row member).2 name input

theorem current_xor_optimizer_input_mask_decode (key : String → String × String)
    (rows : List (String × (List String × Bool)))
    (row : String × (List String × Bool)) (member : row∈rows) :
    (currentXorNameMaskDecode (currentXorOptimizerInputLabels key rows)
      (currentXorOptimizerInputMask key rows row)).toFinset=currentXorOptimizerFullSupport row := by
  exact current_xor_name_set_mask_decode _ (current_xor_canonical_names_distinct key _)
    _ (current_xor_optimizer_full_support_covered key rows row member)

theorem current_xor_optimizer_input_mask_truth (key : String → String × String)
    (rows : List (String × (List String × Bool)))
    (row : String × (List String × Bool)) (member : row∈rows) (value : String → Bool) :
    (currentXorListParity (currentXorNameMaskDecode (currentXorOptimizerInputLabels key rows)
      (currentXorOptimizerInputMask key rows row)) value=row.2.2) ↔
      CurrentXorOptimizerTupleTruth row value := by
  have distinct := current_xor_name_mask_decode_distinct (currentXorOptimizerInputLabels key rows)
    (current_xor_canonical_names_distinct key _) (currentXorOptimizerInputMask key rows row)
  rw [← current_xor_nodup_enumeration_parity _ distinct value,
    current_xor_optimizer_input_mask_decode key rows row member]
  exact current_xor_optimizer_full_support_truth row value

theorem current_xor_optimizer_input_mask_weight (key : String → String × String)
    (rows : List (String × (List String × Bool)))
    (row : String × (List String × Bool)) (member : row∈rows) :
    currentXorMaskSourceWeight (currentXorOptimizerInputMask key rows row)=
      (currentXorOptimizerFullSupport row).card := by
  exact current_xor_name_set_mask_weight _ _ (current_xor_optimizer_full_support_covered key rows row member)

theorem current_xor_optimizer_input_mask_nonzero (key : String → String × String)
    (rows : List (String × (List String × Bool)))
    (row : String × (List String × Bool)) (member : row∈rows)
    (nonempty : currentXorOptimizerFullSupport row≠∅) :
    currentXorOptimizerInputMask key rows row≠0 := by
  intro zero
  have decoded := current_xor_optimizer_input_mask_decode key rows row member
  rw [zero] at decoded
  apply nonempty
  simpa [currentXorNameMaskDecode] using decoded.symm

end CryptoQUBO
