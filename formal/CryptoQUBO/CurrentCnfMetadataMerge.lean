module
public import CryptoQUBO.CurrentCnfSparseMerge
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfMetadataMerge (old fresh : String → Option (List String × Nat × Nat)) :
    String → Option (List String × Nat × Nat) := fun name => match fresh name with
  | none => old name
  | some value => some value

theorem current_cnf_metadata_merge_empty (old : String → Option (List String × Nat × Nat)) :
    cnfMetadataMerge old (fun _ => none)=old := rfl

theorem current_cnf_metadata_merge_update (old fresh : String → Option (List String × Nat × Nat))
    (name : String) (value : List String × Nat × Nat) :
    cnfMetadataMerge old (Function.update fresh name (some value))=
      Function.update (cnfMetadataMerge old fresh) name (some value) := by
  funext key
  by_cases h : key=name <;> simp [cnfMetadataMerge,Function.update_apply,h]

theorem current_cnf_metadata_merge_classify (old fresh : String → Option (List String × Nat × Nat))
    (name : String) (value : List String × Nat × Nat) :
    cnfMetadataMerge old fresh name=some value ↔
      fresh name=some value ∨ (fresh name=none ∧ old name=some value) := by
  cases h : fresh name <;> simp [cnfMetadataMerge,h]

theorem current_cnf_nusslein_metadata_merge_run {p : Nat} (kind : Fin p → Fin 8)
    (a b c labels : Fin p → String) (order : List (Fin p))
    (old fresh : String → Option (List String × Nat × Nat)) :
    cnfNussleinMetadataRun kind a b c labels order (cnfMetadataMerge old fresh)=
      cnfMetadataMerge old (cnfNussleinMetadataRun kind a b c labels order fresh) := by
  induction order generalizing fresh with
  | nil => rfl
  | cons j rest ih =>
    change cnfNussleinMetadataRun kind a b c labels rest (Function.update (cnfMetadataMerge old fresh)
      (labels j) (some (cnfNussleinMetadataValue (kind j) (a j) (b j) (c j))))=_
    rw [←current_cnf_metadata_merge_update,ih]
    rfl

end CryptoQUBO
