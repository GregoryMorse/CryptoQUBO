module
public import CryptoQUBO.CurrentCnfNussleinLongTerminalFamily
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_long_phase_distinct (base : Nat)
    (rows : List (List (Bool × Nat))) (initial : CnfNussleinLongState)
    (hw : cnfNussleinLongWellFormed base initial) (hv : cnfNussleinLongRowsValid base initial rows)
    (ho : rows.Nodup) (hi : ∀ row∈rows,row.Nodup) :
    (cnfNussleinLongPhase base rows initial).2.Nodup ∧
      (∀ row∈(cnfNussleinLongPhase base rows initial).2,row.Nodup) := by
  have hl := (current_cnf_nusslein_long_partition_valid base rows initial hv).2
  obtain ⟨houter,hnew⟩ := current_cnf_nusslein_long_family_new_terminals base
    (cnfNussleinLongPopRows rows) initial hw hl
    (fun row hr => ((current_cnf_nusslein_long_partition_members rows row).2.mp hr).2)
  have hs : (cnfNussleinShortRows rows).Nodup := ho.filter _
  change (cnfNussleinShortRows rows++(cnfNussleinLongFamily base (cnfNussleinLongPopRows rows) initial).2).Nodup ∧ _
  constructor
  · apply List.nodup_append'.mpr
    refine ⟨hs,houter,List.disjoint_left.mpr ?_⟩
    intro row hshort hlong
    obtain ⟨lit,hlit⟩ := List.exists_mem_of_ne_nil row (hnew row hlong).1
    have hup := (hv row ((current_cnf_nusslein_long_partition_members rows row).1.mp hshort).1 lit hlit).1
    have hlo := (hnew row hlong).2.2 lit hlit
    omega
  · intro row hr
    change row∈cnfNussleinShortRows rows++(cnfNussleinLongFamily base (cnfNussleinLongPopRows rows) initial).2 at hr
    rcases List.mem_append.mp hr with hr|hr
    · exact hi row ((current_cnf_nusslein_long_partition_members rows row).1.mp hr).1
    · exact (hnew row hr).2.1

end CryptoQUBO
