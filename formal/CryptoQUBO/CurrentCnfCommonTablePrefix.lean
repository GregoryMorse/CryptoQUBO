module
public import CryptoQUBO.CurrentCnfCommonTableNoAux
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Source one noaux cell followed by success padding OR supplied auxiliary cells.
def cnfCommonTableRow (noaux : Option (List Int)) (auxiliary : List (Option (List Int))) :
    List (Option (List Int)) :=
  [noaux]++if noaux.isSome then List.replicate 30 none else auxiliary

def cnfCommonRecordedPrefix (kind : Fin 8) : List (Option (List Int)) :=
  List.ofFn (fun column : Fin 10 => (cnfCommonAuxSourcePacket kind column).map List.ofFn)

def cnfCommonTableSlice (row : List (Option (List Int))) : List (Option (List Int)) :=
  (row.drop 1).take 10

def cnfCommonRawColumn (row : List (Option (List Int))) (column : Fin 10) : Option (List Int) :=
  (cnfCommonTableSlice row)[column.val]?.join

theorem current_cnf_common_table_success (packet : List Int) (auxiliary : List (Option (List Int))) :
    cnfCommonTableRow (some packet) auxiliary=some packet::List.replicate 30 none := rfl

theorem current_cnf_common_table_failure (auxiliary : List (Option (List Int))) :
    cnfCommonTableRow none auxiliary=none::auxiliary := rfl

theorem current_cnf_common_recorded_prefix_length (kind : Fin 8) :
    (cnfCommonRecordedPrefix kind).length=10 := by simp [cnfCommonRecordedPrefix]

theorem current_cnf_common_table_slice_prefix (kind : Fin 8) (tail : List (Option (List Int))) :
    cnfCommonTableSlice (cnfCommonTableRow none (cnfCommonRecordedPrefix kind++tail))=
      cnfCommonRecordedPrefix kind := by
  simp [cnfCommonTableSlice,current_cnf_common_table_failure,
    ←current_cnf_common_recorded_prefix_length kind]

theorem current_cnf_common_table_raw_column (kind : Fin 8) (tail : List (Option (List Int)))
    (column : Fin 10) :
    cnfCommonRawColumn (cnfCommonTableRow none (cnfCommonRecordedPrefix kind++tail)) column=
      (cnfCommonAuxSourcePacket kind column).map List.ofFn := by
  rw [cnfCommonRawColumn,current_cnf_common_table_slice_prefix]
  fin_cases column <;> rfl

theorem current_cnf_common_table_recorded_noaux_slice (kind : Fin 8)
    (tail : List (Option (List Int))) :
    cnfCommonTableSlice (cnfCommonTableRow
      ((cnfSevenSourcePacket (cnfCommonClauseMask kind)).map List.ofFn)
      (cnfCommonRecordedPrefix kind++tail))=cnfCommonRecordedPrefix kind := by
  rw [current_cnf_common_recorded_no_aux_none]
  exact current_cnf_common_table_slice_prefix kind tail

end CryptoQUBO
