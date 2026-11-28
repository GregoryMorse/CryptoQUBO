module
public import CryptoQUBO.CurrentMaxSatOrderedReturn

@[expose] public section
noncomputable section
set_option autoImplicit false
namespace CryptoQUBO

abbrev P01WeightedRowReadiness (primary : List (Nat × String)) (rows : List (List Int × Int)) :=
  ∀ row ∈ rows, 0 ≤ row.2 ∧ CnfMaxSatPrimaryAvailable primary row.1

def P01OrderedNormalizedReady : Prop :=
  ∀ (primary : List (Nat × String)) (rows : List (List Int × Int)) (_ready : P01WeightedRowReadiness primary rows),
    P01WeightedRowReadiness primary (cnfMaxSatNormalizeWeighted rows)

abbrev p01NormalizedRows (primary : List (Nat × String)) (rows : List (List Int × Int)) :=
  cnfMaxSatLabeledRows primary (cnfMaxSatNormalizeWeighted rows)

abbrev p01NormalizedEnergy (primary : List (Nat × String)) (rows : List (List Int × Int))
    (cursor : List String × Int) (store : PesNamedSparseState String) (assignment : String → Bool) :=
  pesNamedFiniteEnergy (cnfMaxSatSourceNames (primary.map Prod.snd) cursor (p01NormalizedRows primary rows)) store assignment

abbrev p01PreparedSourceStore (normalizedReady : P01OrderedNormalizedReady) (primary : List (Nat × String))
    (rows : List (List Int × Int)) (cursor : List String × Int) (ready : P01WeightedRowReadiness primary rows) :=
  cnfMaxSatSourceStore (primary.map Prod.snd) cursor (p01NormalizedRows primary rows)
    (current_cnf_maxsat_labeled_inputs primary _ (fun row hm => (normalizedReady primary rows ready row hm).2))

abbrev p01OrderedReturnedStore (primary : List (Nat × String)) (rows : List (List Int × Int))
    (reserved : List String) : PesNamedSparseState String :=
  let returned := cnfMaxSatOrderedReturn primary rows reserved
  ⟨returned.2.1, returned.1.1⟩

def P01OrderedStoreEquality (normalizedReady : P01OrderedNormalizedReady) : Prop :=
  ∀ primary rows reserved (ready : P01WeightedRowReadiness primary rows),
    p01OrderedReturnedStore primary rows reserved =
      p01PreparedSourceStore normalizedReady primary rows (cnfMaxSatSourceCursor (primary.map Prod.snd) reserved 0) ready

def P01RawSourceAttains (normalizedReady : P01OrderedNormalizedReady) : Prop :=
  ∀ primary rows reserved counter (ready : P01WeightedRowReadiness primary rows) assignment,
    let cursor := cnfMaxSatSourceCursor (primary.map Prod.snd) reserved counter
    p01NormalizedEnergy primary rows cursor (p01PreparedSourceStore normalizedReady primary rows cursor ready)
      (cnfMaxSatFreshWitness cursor (p01NormalizedRows primary rows) assignment) =
        cnfWeightedViolationCost rows (cnfMaxSatPrimaryValues primary assignment)

def P01RawSourceLowerBound (normalizedReady : P01OrderedNormalizedReady) : Prop :=
  ∀ primary rows cursor (ready : P01WeightedRowReadiness primary rows) assignment,
    cnfWeightedViolationCost rows (cnfMaxSatPrimaryValues primary assignment) ≤
      p01NormalizedEnergy primary rows cursor (p01PreparedSourceStore normalizedReady primary rows cursor ready) assignment

theorem current_cnf_maxsat_ordered_return_attains_with (normalizedReady : P01OrderedNormalizedReady)
    (store : P01OrderedStoreEquality normalizedReady) (attains : P01RawSourceAttains normalizedReady)
    (primary : List (Nat × String)) (rows : List (List Int × Int)) (reserved : List String)
    (ready : P01WeightedRowReadiness primary rows) (assignment : String → Bool) :
    let cursor := cnfMaxSatSourceCursor (primary.map Prod.snd) reserved 0
    p01NormalizedEnergy primary rows cursor (p01OrderedReturnedStore primary rows reserved)
      (cnfMaxSatFreshWitness cursor (p01NormalizedRows primary rows) assignment) =
        cnfWeightedViolationCost rows (cnfMaxSatPrimaryValues primary assignment) := by
  dsimp only
  rw [store primary rows reserved ready]
  exact attains primary rows reserved 0 ready assignment

theorem current_cnf_maxsat_ordered_return_lower_bound_with (normalizedReady : P01OrderedNormalizedReady)
    (store : P01OrderedStoreEquality normalizedReady) (lower : P01RawSourceLowerBound normalizedReady)
    (primary : List (Nat × String)) (rows : List (List Int × Int)) (reserved : List String)
    (ready : P01WeightedRowReadiness primary rows) (assignment : String → Bool) :
    let cursor := cnfMaxSatSourceCursor (primary.map Prod.snd) reserved 0
    cnfWeightedViolationCost rows (cnfMaxSatPrimaryValues primary assignment) ≤
      p01NormalizedEnergy primary rows cursor (p01OrderedReturnedStore primary rows reserved) assignment := by
  dsimp only
  rw [store primary rows reserved ready]
  exact lower primary rows _ ready assignment

theorem current_cnf_maxsat_ordered_return_attains_reassembled (primary : List (Nat × String))
    (rows : List (List Int × Int)) (reserved : List String)
    (ready : ∀ row ∈ rows,0 ≤ row.2 ∧ CnfMaxSatPrimaryAvailable primary row.1)
    (assignment : String → Bool) :
    let labeled := cnfMaxSatLabeledRows primary (cnfMaxSatNormalizeWeighted rows)
    let cursor := cnfMaxSatSourceCursor (primary.map Prod.snd) reserved 0
    let returned := cnfMaxSatOrderedReturn primary rows reserved
    pesNamedFiniteEnergy (cnfMaxSatSourceNames (primary.map Prod.snd) cursor labeled)
      (⟨returned.2.1,returned.1.1⟩ : PesNamedSparseState String)
      (cnfMaxSatFreshWitness cursor labeled assignment) =
      cnfWeightedViolationCost rows (cnfMaxSatPrimaryValues primary assignment) :=
  current_cnf_maxsat_ordered_return_attains_with
    current_cnf_maxsat_primary_normalized_ready current_cnf_maxsat_ordered_return_store
    current_cnf_maxsat_raw_source_attains primary rows reserved ready assignment

theorem current_cnf_maxsat_ordered_return_lower_bound_reassembled (primary : List (Nat × String))
    (rows : List (List Int × Int)) (reserved : List String)
    (ready : ∀ row ∈ rows,0 ≤ row.2 ∧ CnfMaxSatPrimaryAvailable primary row.1)
    (assignment : String → Bool) :
    let labeled := cnfMaxSatLabeledRows primary (cnfMaxSatNormalizeWeighted rows)
    let cursor := cnfMaxSatSourceCursor (primary.map Prod.snd) reserved 0
    let returned := cnfMaxSatOrderedReturn primary rows reserved
    cnfWeightedViolationCost rows (cnfMaxSatPrimaryValues primary assignment) ≤
      pesNamedFiniteEnergy (cnfMaxSatSourceNames (primary.map Prod.snd) cursor labeled)
        (⟨returned.2.1,returned.1.1⟩ : PesNamedSparseState String) assignment :=
  current_cnf_maxsat_ordered_return_lower_bound_with
    current_cnf_maxsat_primary_normalized_ready current_cnf_maxsat_ordered_return_store
    current_cnf_maxsat_raw_source_lower_bound primary rows reserved ready assignment

end CryptoQUBO
end
