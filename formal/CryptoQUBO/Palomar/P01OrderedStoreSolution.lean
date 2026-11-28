module
public import CryptoQUBO.CurrentMaxSatOrderedReturn

@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- Normalization preserves each row's weight and label readiness conditions. -/
def P01OrderedNormalizedReady : Prop :=
  ∀ (primary : List (Nat × String))
    (rows : List (List Int × Int))
    (_ready : ∀ row ∈ rows,0 ≤ row.2 ∧ CnfMaxSatPrimaryAvailable primary row.1),
    ∀ row ∈ cnfMaxSatNormalizeWeighted rows,0 ≤ row.2 ∧ CnfMaxSatPrimaryAvailable primary row.1

/-- The finite normalization loop computes the weighted row normal form. -/
def P01OrderedNormalize : Prop :=
  ∀ (rows : List (List Int × Int)),
    cnfMaxSatSourceNormalize rows = cnfMaxSatNormalizeWeighted rows

/-- Replay of the ordered caller agrees with the prepared store for any initial state. -/
def P01OrderedCallerStore : Prop :=
  ∀ (primary : List String)
    (cursor : List String × Int) (rows : List CnfMaxSatFreshRow)
    (ready : CnfMaxSatSourceInputs primary rows)
    (initial : PesNamedSparseState String × List (String × String))
    (metadata : List (String × PesCallerCountMetadata)),
    (cnfMaxSatOrderedCaller cursor rows initial metadata).2.1.1 =
      cnfMaxSatPreparedRun (cnfMaxSatSourceNames primary cursor rows)
        (cnfMaxSatSourcePackets primary cursor rows ready) initial.1

theorem current_cnf_maxsat_ordered_return_store_with
    (normalizedReady : P01OrderedNormalizedReady) (normalize : P01OrderedNormalize)
    (callerStore : P01OrderedCallerStore) (primary : List (Nat × String))
    (rows : List (List Int × Int)) (reserved : List String)
    (ready : ∀ row ∈ rows,0 ≤ row.2 ∧ CnfMaxSatPrimaryAvailable primary row.1) :
    let labeled := cnfMaxSatLabeledRows primary (cnfMaxSatNormalizeWeighted rows)
    let cursor := cnfMaxSatSourceCursor (primary.map Prod.snd) reserved 0
    let inputs := current_cnf_maxsat_labeled_inputs primary _
      (fun row member => (normalizedReady primary rows ready row member).2)
    let returned := cnfMaxSatOrderedReturn primary rows reserved
    (⟨returned.2.1,returned.1.1⟩ : PesNamedSparseState String) =
      cnfMaxSatSourceStore (primary.map Prod.snd) cursor labeled inputs := by
  dsimp only
  unfold cnfMaxSatOrderedReturn
  rw [normalize rows]
  exact callerStore (primary.map Prod.snd) _ _ _ _ []

theorem current_cnf_maxsat_ordered_return_store_reassembled (primary : List (Nat × String))
    (rows : List (List Int × Int)) (reserved : List String)
    (ready : ∀ row ∈ rows,0 ≤ row.2 ∧ CnfMaxSatPrimaryAvailable primary row.1) :
    let labeled := cnfMaxSatLabeledRows primary (cnfMaxSatNormalizeWeighted rows)
    let cursor := cnfMaxSatSourceCursor (primary.map Prod.snd) reserved 0
    let inputs := current_cnf_maxsat_labeled_inputs primary _
      (fun row member => (current_cnf_maxsat_primary_normalized_ready primary rows ready row member).2)
    let returned := cnfMaxSatOrderedReturn primary rows reserved
    (⟨returned.2.1,returned.1.1⟩ : PesNamedSparseState String) =
      cnfMaxSatSourceStore (primary.map Prod.snd) cursor labeled inputs :=
  current_cnf_maxsat_ordered_return_store_with
    current_cnf_maxsat_primary_normalized_ready current_cnf_maxsat_source_normalize
    current_cnf_maxsat_ordered_caller_store primary rows reserved ready

end CryptoQUBO
