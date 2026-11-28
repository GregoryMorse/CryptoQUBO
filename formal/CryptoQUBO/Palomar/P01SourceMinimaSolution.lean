module
public import CryptoQUBO.CurrentMaxSatSourceReconstruction

@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def P01SourceStoreLowerBound : Prop :=
  ∀ (primary : List String) (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) (ready : CnfMaxSatSourceInputs primary rows)
    (_weights : ∀ row∈rows,0≤row.2.2.2) (assignment : String → Bool),
    cnfMaxSatPreparedCost (cnfMaxSatSourceNames primary cursor rows)
      (cnfMaxSatSourcePackets primary cursor rows ready) assignment ≤
    pesNamedFiniteEnergy (cnfMaxSatSourceNames primary cursor rows)
      (cnfMaxSatSourceStore primary cursor rows ready) assignment

def P01SourceCostFrame : Prop :=
  ∀ (primary : List String) (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) (ready : CnfMaxSatSourceInputs primary rows)
    (x y : String → Bool) (_same : ∀ name∈primary,x name=y name),
    cnfMaxSatPreparedCost (cnfMaxSatSourceNames primary cursor rows)
      (cnfMaxSatSourcePackets primary cursor rows ready) x =
    cnfMaxSatPreparedCost (cnfMaxSatSourceNames primary cursor rows)
      (cnfMaxSatSourcePackets primary cursor rows ready) y

def P01SourceWitnessFrame : Prop :=
  ∀ (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) (original : String → Bool)
    (name : String) (_member : name ∈ cursor.1),
    cnfMaxSatFreshWitness cursor rows original name = original name

def P01SourceStoreAttains : Prop :=
  ∀ (primary reserved : List String) (counter : Int)
    (rows : List CnfMaxSatFreshRow) (ready : CnfMaxSatSourceInputs primary rows)
    (assignment : String → Bool),
    pesNamedFiniteEnergy (cnfMaxSatSourceNames primary (cnfMaxSatSourceCursor primary reserved counter) rows)
      (cnfMaxSatSourceStore primary (cnfMaxSatSourceCursor primary reserved counter) rows ready)
      (cnfMaxSatFreshWitness (cnfMaxSatSourceCursor primary reserved counter) rows assignment) =
    cnfMaxSatPreparedCost (cnfMaxSatSourceNames primary (cnfMaxSatSourceCursor primary reserved counter) rows)
      (cnfMaxSatSourcePackets primary (cnfMaxSatSourceCursor primary reserved counter) rows ready) assignment

theorem current_cnf_maxsat_source_realizes_cost_with
    (storeLower : P01SourceStoreLowerBound) (costFrame : P01SourceCostFrame)
    (witnessFrame : P01SourceWitnessFrame) (storeAttains : P01SourceStoreAttains)
    (primary reserved : List String) (counter : Int)
    (rows : List CnfMaxSatFreshRow) (ready : CnfMaxSatSourceInputs primary rows)
    (weights : ∀ row∈rows,0≤row.2.2.2) :
    RealizesCost
      (fun x auxiliary => pesNamedFiniteEnergy
        (cnfMaxSatSourceNames primary (cnfMaxSatSourceCursor primary reserved counter) rows)
        (cnfMaxSatSourceStore primary (cnfMaxSatSourceCursor primary reserved counter) rows ready)
        (cnfMaxSatSourceAssignment primary x auxiliary))
      (fun x => cnfMaxSatPreparedCost
        (cnfMaxSatSourceNames primary (cnfMaxSatSourceCursor primary reserved counter) rows)
        (cnfMaxSatSourcePackets primary (cnfMaxSatSourceCursor primary reserved counter) rows ready) x) := by
  let cursor := cnfMaxSatSourceCursor primary reserved counter
  constructor
  · intro x auxiliary
    have h := storeLower primary cursor rows ready weights
      (cnfMaxSatSourceAssignment primary x auxiliary)
    rw [costFrame primary cursor rows ready
      (cnfMaxSatSourceAssignment primary x auxiliary) x (by intro name hn;simp [cnfMaxSatSourceAssignment,hn])] at h
    exact h
  · intro x
    let witness := cnfMaxSatFreshWitness cursor rows x
    refine ⟨witness,?_⟩
    have same : cnfMaxSatSourceAssignment primary x witness=witness := by
      funext name
      by_cases hp : name∈primary
      · simp only [cnfMaxSatSourceAssignment,hp,↓reduceIte]
        exact (witnessFrame cursor rows x name (List.mem_append_right _ hp)).symm
      · simp [cnfMaxSatSourceAssignment,hp]
    rw [same]
    exact storeAttains primary reserved counter rows ready x

theorem current_cnf_maxsat_source_global_minimum_with
    (storeLower : P01SourceStoreLowerBound) (costFrame : P01SourceCostFrame)
    (witnessFrame : P01SourceWitnessFrame) (storeAttains : P01SourceStoreAttains)
    (primary reserved : List String) (counter : Int)
    (rows : List CnfMaxSatFreshRow) (ready : CnfMaxSatSourceInputs primary rows)
    (weights : ∀ row∈rows,0≤row.2.2.2) (x auxiliary : String → Bool) :
    (∀ y other,pesNamedFiniteEnergy
      (cnfMaxSatSourceNames primary (cnfMaxSatSourceCursor primary reserved counter) rows)
      (cnfMaxSatSourceStore primary (cnfMaxSatSourceCursor primary reserved counter) rows ready)
      (cnfMaxSatSourceAssignment primary x auxiliary) ≤
     pesNamedFiniteEnergy
      (cnfMaxSatSourceNames primary (cnfMaxSatSourceCursor primary reserved counter) rows)
      (cnfMaxSatSourceStore primary (cnfMaxSatSourceCursor primary reserved counter) rows ready)
      (cnfMaxSatSourceAssignment primary y other)) ↔
    pesNamedFiniteEnergy
      (cnfMaxSatSourceNames primary (cnfMaxSatSourceCursor primary reserved counter) rows)
      (cnfMaxSatSourceStore primary (cnfMaxSatSourceCursor primary reserved counter) rows ready)
      (cnfMaxSatSourceAssignment primary x auxiliary) =
      cnfMaxSatPreparedCost
        (cnfMaxSatSourceNames primary (cnfMaxSatSourceCursor primary reserved counter) rows)
        (cnfMaxSatSourcePackets primary (cnfMaxSatSourceCursor primary reserved counter) rows ready) x ∧
      ∀ y,cnfMaxSatPreparedCost
        (cnfMaxSatSourceNames primary (cnfMaxSatSourceCursor primary reserved counter) rows)
        (cnfMaxSatSourcePackets primary (cnfMaxSatSourceCursor primary reserved counter) rows ready) x ≤
      cnfMaxSatPreparedCost
        (cnfMaxSatSourceNames primary (cnfMaxSatSourceCursor primary reserved counter) rows)
        (cnfMaxSatSourcePackets primary (cnfMaxSatSourceCursor primary reserved counter) rows ready) y := by
  exact realizes_cost_global_minimum_iff _ _
    (current_cnf_maxsat_source_realizes_cost_with storeLower costFrame witnessFrame storeAttains primary reserved counter rows ready weights) x auxiliary

theorem current_cnf_maxsat_source_realizes_cost_reassembled (primary reserved : List String) (counter : Int)
    (rows : List CnfMaxSatFreshRow) (ready : CnfMaxSatSourceInputs primary rows)
    (weights : ∀ row∈rows,0≤row.2.2.2) :
    RealizesCost
      (fun x auxiliary => pesNamedFiniteEnergy
        (cnfMaxSatSourceNames primary (cnfMaxSatSourceCursor primary reserved counter) rows)
        (cnfMaxSatSourceStore primary (cnfMaxSatSourceCursor primary reserved counter) rows ready)
        (cnfMaxSatSourceAssignment primary x auxiliary))
      (fun x => cnfMaxSatPreparedCost
        (cnfMaxSatSourceNames primary (cnfMaxSatSourceCursor primary reserved counter) rows)
        (cnfMaxSatSourcePackets primary (cnfMaxSatSourceCursor primary reserved counter) rows ready) x) :=
  current_cnf_maxsat_source_realizes_cost_with
    current_cnf_maxsat_source_store_lower_bound current_cnf_maxsat_source_packet_cost_frame
    current_cnf_maxsat_fresh_witness_frame current_cnf_maxsat_source_store_attains
    primary reserved counter rows ready weights

theorem current_cnf_maxsat_source_global_minimum_reassembled (primary reserved : List String) (counter : Int)
    (rows : List CnfMaxSatFreshRow) (ready : CnfMaxSatSourceInputs primary rows)
    (weights : ∀ row∈rows,0≤row.2.2.2) (x auxiliary : String → Bool) :
    (∀ y other,pesNamedFiniteEnergy
      (cnfMaxSatSourceNames primary (cnfMaxSatSourceCursor primary reserved counter) rows)
      (cnfMaxSatSourceStore primary (cnfMaxSatSourceCursor primary reserved counter) rows ready)
      (cnfMaxSatSourceAssignment primary x auxiliary) ≤
     pesNamedFiniteEnergy
      (cnfMaxSatSourceNames primary (cnfMaxSatSourceCursor primary reserved counter) rows)
      (cnfMaxSatSourceStore primary (cnfMaxSatSourceCursor primary reserved counter) rows ready)
      (cnfMaxSatSourceAssignment primary y other)) ↔
    pesNamedFiniteEnergy
      (cnfMaxSatSourceNames primary (cnfMaxSatSourceCursor primary reserved counter) rows)
      (cnfMaxSatSourceStore primary (cnfMaxSatSourceCursor primary reserved counter) rows ready)
      (cnfMaxSatSourceAssignment primary x auxiliary) =
      cnfMaxSatPreparedCost
        (cnfMaxSatSourceNames primary (cnfMaxSatSourceCursor primary reserved counter) rows)
        (cnfMaxSatSourcePackets primary (cnfMaxSatSourceCursor primary reserved counter) rows ready) x ∧
      ∀ y,cnfMaxSatPreparedCost
        (cnfMaxSatSourceNames primary (cnfMaxSatSourceCursor primary reserved counter) rows)
        (cnfMaxSatSourcePackets primary (cnfMaxSatSourceCursor primary reserved counter) rows ready) x ≤
      cnfMaxSatPreparedCost
        (cnfMaxSatSourceNames primary (cnfMaxSatSourceCursor primary reserved counter) rows)
        (cnfMaxSatSourcePackets primary (cnfMaxSatSourceCursor primary reserved counter) rows ready) y :=
  current_cnf_maxsat_source_global_minimum_with
    current_cnf_maxsat_source_store_lower_bound current_cnf_maxsat_source_packet_cost_frame
    current_cnf_maxsat_fresh_witness_frame current_cnf_maxsat_source_store_attains
    primary reserved counter rows ready weights x auxiliary

end CryptoQUBO
