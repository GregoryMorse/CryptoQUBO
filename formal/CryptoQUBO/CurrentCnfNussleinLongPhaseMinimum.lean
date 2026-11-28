module
public import CryptoQUBO.CurrentCnfNussleinLongPhaseState
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_long_phase_lower {N : Nat} (names : Fin N ↪o String)
    (base : Nat) (rows : List (List (Bool × Nat))) (initial : CnfNussleinLongState)
    (hw : cnfNussleinLongWellFormed base initial) (hv : cnfNussleinLongRowsValid base initial rows)
    (hc : ∀ name∈(cnfNussleinLongPhase base rows initial).1.2.1,∃ k,names k=name)
    (original x : String → Bool) (hx : ∀ name∈initial.2.1,x name=original name) :
    pesNamedFiniteEnergy names initial.2.2.2.2 original+cnfNussleinLongRowsCost rows initial original≤
      pesNamedFiniteEnergy names (cnfNussleinLongPhase base rows initial).1.2.2.2.2 x+
        cnfNussleinLongRowsCost (cnfNussleinLongPhase base rows initial).2
          (cnfNussleinLongPhase base rows initial).1 x := by
  obtain ⟨hs,hl⟩ := current_cnf_nusslein_long_partition_valid base rows initial hv
  have h := current_cnf_nusslein_long_family_fixed_lower names base (cnfNussleinLongPopRows rows) initial hw hl hc original x hx
  have hsf := current_cnf_nusslein_long_phase_short_cost_frame base rows initial hw hv x
  have hsa := current_cnf_nusslein_long_rows_cost_assignment_frame base (cnfNussleinShortRows rows) initial hs x original hx
  have hp := current_cnf_nusslein_long_partition_cost rows initial original
  change cnfNussleinLongRowsCost (cnfNussleinShortRows rows)
    (cnfNussleinLongFamily base (cnfNussleinLongPopRows rows) initial).1 x=_ at hsf
  change pesNamedFiniteEnergy names initial.2.2.2.2 original+cnfNussleinLongRowsCost rows initial original≤
    pesNamedFiniteEnergy names (cnfNussleinLongFamily base (cnfNussleinLongPopRows rows) initial).1.2.2.2.2 x+
      cnfNussleinLongRowsCost (cnfNussleinShortRows rows++(cnfNussleinLongFamily base (cnfNussleinLongPopRows rows) initial).2)
        (cnfNussleinLongFamily base (cnfNussleinLongPopRows rows) initial).1 x
  rw [current_cnf_nusslein_long_rows_cost_append]
  omega

theorem current_cnf_nusslein_long_phase_witness {N : Nat} (names : Fin N ↪o String)
    (base : Nat) (rows : List (List (Bool × Nat))) (initial : CnfNussleinLongState)
    (hw : cnfNussleinLongWellFormed base initial) (hv : cnfNussleinLongRowsValid base initial rows)
    (hc : ∀ name∈(cnfNussleinLongPhase base rows initial).1.2.1,∃ k,names k=name)
    (original : String → Bool) (hm : cnfNussleinLongMetadataConsistent initial.2.2.2.1 original) :
    ∃ x : String → Bool,(∀ name∈initial.2.1,x name=original name) ∧
      pesNamedFiniteEnergy names (cnfNussleinLongPhase base rows initial).1.2.2.2.2 x+
        cnfNussleinLongRowsCost (cnfNussleinLongPhase base rows initial).2
          (cnfNussleinLongPhase base rows initial).1 x=
        pesNamedFiniteEnergy names initial.2.2.2.2 original+cnfNussleinLongRowsCost rows initial original ∧
      cnfNussleinLongMetadataConsistent (cnfNussleinLongPhase base rows initial).1.2.2.2.1 x := by
  obtain ⟨hs,hl⟩ := current_cnf_nusslein_long_partition_valid base rows initial hv
  obtain ⟨x,hx,he,hM⟩ := current_cnf_nusslein_long_family_witness names base (cnfNussleinLongPopRows rows) initial hw hl hc original hm
  have hsf := current_cnf_nusslein_long_phase_short_cost_frame base rows initial hw hv x
  have hsa := current_cnf_nusslein_long_rows_cost_assignment_frame base (cnfNussleinShortRows rows) initial hs x original hx
  have hp := current_cnf_nusslein_long_partition_cost rows initial original
  change cnfNussleinLongRowsCost (cnfNussleinShortRows rows)
    (cnfNussleinLongFamily base (cnfNussleinLongPopRows rows) initial).1 x=_ at hsf
  refine ⟨x,hx,?_,hM⟩
  change pesNamedFiniteEnergy names (cnfNussleinLongFamily base (cnfNussleinLongPopRows rows) initial).1.2.2.2.2 x+
      cnfNussleinLongRowsCost (cnfNussleinShortRows rows++(cnfNussleinLongFamily base (cnfNussleinLongPopRows rows) initial).2)
        (cnfNussleinLongFamily base (cnfNussleinLongPopRows rows) initial).1 x=
    pesNamedFiniteEnergy names initial.2.2.2.2 original+cnfNussleinLongRowsCost rows initial original
  rw [current_cnf_nusslein_long_rows_cost_append]
  omega

end CryptoQUBO
