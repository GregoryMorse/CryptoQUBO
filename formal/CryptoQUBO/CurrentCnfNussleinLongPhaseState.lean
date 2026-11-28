module
public import CryptoQUBO.CurrentCnfNussleinLongPartition
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_long_phase_invariants (base : Nat) (rows : List (List (Bool × Nat)))
    (initial : CnfNussleinLongState) (hw : cnfNussleinLongWellFormed base initial)
    (hv : cnfNussleinLongRowsValid base initial rows) :
    cnfNussleinLongWellFormed base (cnfNussleinLongPhase base rows initial).1 ∧
    (∀ name∈initial.2.1,name∈(cnfNussleinLongPhase base rows initial).1.2.1) ∧
    initial.1≤(cnfNussleinLongPhase base rows initial).1.1 ∧
    (∀ key,key≤base+initial.1 → (cnfNussleinLongPhase base rows initial).1.2.2.1 key=initial.2.2.1 key) ∧
    (∀ name∈initial.2.1,(cnfNussleinLongPhase base rows initial).1.2.2.2.1 name=initial.2.2.2.1 name) ∧
    cnfNussleinLongRowsValid base (cnfNussleinLongPhase base rows initial).1 (cnfNussleinLongPhase base rows initial).2 ∧
    (∀ row∈(cnfNussleinLongPhase base rows initial).2,row.length≤3) := by
  obtain ⟨hs,hl⟩ := current_cnf_nusslein_long_partition_valid base rows initial hv
  obtain ⟨hwF,huF,hcF,hnF,hmF,hvF,htF⟩ := current_cnf_nusslein_long_family_invariants base (cnfNussleinLongPopRows rows) initial hw hl
  have hshort := current_cnf_nusslein_long_rows_transport base initial _ (cnfNussleinShortRows rows) hcF huF hnF hs
  refine ⟨hwF,huF,hcF,hnF,hmF,?_,?_⟩
  · intro row hr
    change row∈cnfNussleinShortRows rows++(cnfNussleinLongFamily base (cnfNussleinLongPopRows rows) initial).2 at hr
    rcases List.mem_append.mp hr with hr|hr
    · exact hshort row hr
    · exact hvF row hr
  · intro row hr
    change row∈cnfNussleinShortRows rows++(cnfNussleinLongFamily base (cnfNussleinLongPopRows rows) initial).2 at hr
    rcases List.mem_append.mp hr with hr|hr
    · exact ((current_cnf_nusslein_long_partition_members rows row).1.mp hr).2
    · exact htF row hr

theorem current_cnf_nusslein_long_phase_short_cost_frame (base : Nat)
    (rows : List (List (Bool × Nat))) (initial : CnfNussleinLongState)
    (hw : cnfNussleinLongWellFormed base initial) (hv : cnfNussleinLongRowsValid base initial rows)
    (x : String → Bool) :
    cnfNussleinLongRowsCost (cnfNussleinShortRows rows) (cnfNussleinLongPhase base rows initial).1 x=
      cnfNussleinLongRowsCost (cnfNussleinShortRows rows) initial x := by
  obtain ⟨_,_,_,hn,_,_,_⟩ := current_cnf_nusslein_long_phase_invariants base rows initial hw hv
  apply current_cnf_nusslein_long_rows_cost_map_frame
  intro row hr lit hl
  exact hn lit.2 (hv row ((current_cnf_nusslein_long_partition_members rows row).1.mp hr).1 lit hl).1

end CryptoQUBO
