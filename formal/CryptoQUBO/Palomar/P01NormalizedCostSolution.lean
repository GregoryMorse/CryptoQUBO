module
public import CryptoQUBO.CurrentMaxSatHostValidation

@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def P01LabeledPacketCost : Prop :=
  ∀ (primary : List (Nat × String))
    (rows : List (List Int × Int)) (cursor : List String × Int)
    (available : ∀ row ∈ rows,CnfMaxSatPrimaryAvailable primary row.1)
    (assignment : String → Bool),
    cnfMaxSatPreparedCost
      (cnfMaxSatSourceNames (primary.map Prod.snd) cursor (cnfMaxSatLabeledRows primary rows))
      (cnfMaxSatSourcePackets (primary.map Prod.snd) cursor (cnfMaxSatLabeledRows primary rows)
        (current_cnf_maxsat_labeled_inputs primary rows available)) assignment =
      cnfWeightedViolationCost rows (cnfMaxSatPrimaryValues primary assignment)

theorem current_cnf_maxsat_normalized_source_cost_with (packet : P01LabeledPacketCost) (primary : List (Nat × String))
    (rows : List (List Int × Int)) (cursor : List String × Int)
    (ready : ∀ row ∈ rows,0 ≤ row.2 ∧ CnfMaxSatPrimaryAvailable primary row.1)
    (assignment : String → Bool) :
    cnfMaxSatPreparedCost
      (cnfMaxSatSourceNames (primary.map Prod.snd) cursor
        (cnfMaxSatLabeledRows primary (cnfMaxSatNormalizeWeighted rows)))
      (cnfMaxSatSourcePackets (primary.map Prod.snd) cursor
        (cnfMaxSatLabeledRows primary (cnfMaxSatNormalizeWeighted rows))
        (current_cnf_maxsat_labeled_inputs primary _
          (fun row hm => (current_cnf_maxsat_primary_normalized_ready primary rows ready row hm).2))) assignment =
      cnfWeightedViolationCost rows (cnfMaxSatPrimaryValues primary assignment) := by
  exact (packet primary _ cursor
    (fun row hm => (current_cnf_maxsat_primary_normalized_ready primary rows ready row hm).2) assignment).trans
    (current_cnf_maxsat_normalize_exact_cost rows _)

theorem current_cnf_maxsat_normalized_source_cost_reassembled (primary : List (Nat × String))
    (rows : List (List Int × Int)) (cursor : List String × Int)
    (ready : ∀ row ∈ rows,0 ≤ row.2 ∧ CnfMaxSatPrimaryAvailable primary row.1)
    (assignment : String → Bool) :
    cnfMaxSatPreparedCost
      (cnfMaxSatSourceNames (primary.map Prod.snd) cursor
        (cnfMaxSatLabeledRows primary (cnfMaxSatNormalizeWeighted rows)))
      (cnfMaxSatSourcePackets (primary.map Prod.snd) cursor
        (cnfMaxSatLabeledRows primary (cnfMaxSatNormalizeWeighted rows))
        (current_cnf_maxsat_labeled_inputs primary _
          (fun row hm => (current_cnf_maxsat_primary_normalized_ready primary rows ready row hm).2))) assignment =
      cnfWeightedViolationCost rows (cnfMaxSatPrimaryValues primary assignment) :=
  current_cnf_maxsat_normalized_source_cost_with
    current_cnf_maxsat_labeled_packet_cost primary rows cursor ready assignment

end CryptoQUBO
