module
public import CryptoQUBO.CurrentCnfShortDispatch
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfShortFamilyRun {α : Type} [LinearOrder α]
    (rows : List (Bool × List (Bool × α))) (initial : PesNamedSparseState α) :
    PesNamedSparseState α :=
  rows.foldl (fun store row => pesNamedEmissionEventRun store (cnfShortEvents row.1 row.2)) initial

def cnfShortFamilyPenalty {α : Type} (rows : List (Bool × List (Bool × α)))
    (x : α → Bool) : Int := (rows.map (fun row => cnfShortPenalty row.1 row.2 x)).sum

theorem current_cnf_short_penalty_map {α : Type} {β : Type} (names : α → β)
    (excluded : Bool) (C : List (Bool × α)) (x : β → Bool) :
    cnfShortPenalty excluded (C.map (fun p => (p.1,names p.2))) x=
      cnfShortPenalty excluded C (fun i => x (names i)) := by
  have h : (C.map (fun p => (p.1,names p.2))).any (fun p => Bool.xor (x p.2) p.1)=
      C.any (fun p => Bool.xor (x (names p.2)) p.1) := by
    induction C with
    | nil => rfl
    | cons p rest ih =>
      simp only [List.map_cons,List.any_cons]
      rw [ih]
  simp only [cnfShortPenalty,List.length_map,h]

theorem current_cnf_short_sparse_energy {N : Nat} (names : Fin N ↪o String)
    (excluded : Bool) (C : List (Bool × Fin N)) (initial : PesNamedSparseState String)
    (x : String → Bool) :
    pesNamedFiniteEnergy names
      (pesNamedEmissionEventRun initial (cnfShortEvents excluded (C.map (fun p => (p.1,names p.2))))) x=
      pesNamedFiniteEnergy names initial x+
        cnfShortPenalty excluded (C.map (fun p => (p.1,names p.2))) x := by
  rw [←current_cnf_short_event_map,current_pes_named_events_emit,
    current_pes_named_energy_pullback,current_pes_named_emit_transport,
    current_pes_sparse_emit_energy,current_cnf_short_terms_energy,
    current_cnf_short_penalty_map]
  rfl

theorem current_cnf_short_family_energy {N : Nat} (names : Fin N ↪o String)
    (rows : List (Bool × List (Bool × Fin N))) (initial : PesNamedSparseState String)
    (x : String → Bool) :
    pesNamedFiniteEnergy names (cnfShortFamilyRun
      (rows.map (fun row => (row.1,row.2.map (fun p => (p.1,names p.2))))) initial) x=
      pesNamedFiniteEnergy names initial x+
        cnfShortFamilyPenalty (rows.map (fun row => (row.1,row.2.map (fun p => (p.1,names p.2))))) x := by
  induction rows generalizing initial with
  | nil => simp [cnfShortFamilyRun,cnfShortFamilyPenalty]
  | cons row rest ih =>
    change pesNamedFiniteEnergy names (cnfShortFamilyRun
      (rest.map (fun row => (row.1,row.2.map (fun p => (p.1,names p.2)))))
      (pesNamedEmissionEventRun initial
        (cnfShortEvents row.1 (row.2.map (fun p => (p.1,names p.2)))))) x=_
    rw [ih,current_cnf_short_sparse_energy]
    simp only [cnfShortFamilyPenalty,List.map_cons,List.sum_cons]
    omega

theorem current_cnf_short_family_nonnegative {α : Type}
    (rows : List (Bool × List (Bool × α))) (x : α → Bool) :
    0≤cnfShortFamilyPenalty rows x := by
  apply List.sum_nonneg
  intro v hv
  obtain ⟨row,hr,rfl⟩ := List.mem_map.mp hv
  exact current_cnf_short_penalty_nonnegative _ _ _

theorem current_cnf_short_family_zero (rows : List (Bool × List (Bool × String)))
    (x : String → Bool) :
    cnfShortFamilyPenalty rows x=0 ↔
      ∀ row∈rows,row.1=true ∨ 2<row.2.length ∨ CnfSourceClause row.2 x := by
  induction rows with
  | nil => simp [cnfShortFamilyPenalty]
  | cons row rest ih =>
    have hp := current_cnf_short_penalty_nonnegative row.1 row.2 x
    have hr := current_cnf_short_family_nonnegative rest x
    change cnfShortPenalty row.1 row.2 x+cnfShortFamilyPenalty rest x=0 ↔ _
    have hz : cnfShortPenalty row.1 row.2 x+cnfShortFamilyPenalty rest x=0 ↔
        cnfShortPenalty row.1 row.2 x=0 ∧ cnfShortFamilyPenalty rest x=0 := by omega
    rw [hz,current_cnf_short_penalty_zero,ih]
    simp only [List.forall_mem_cons]

theorem current_cnf_short_unexcluded_family_zero
    (rows : List (Bool × List (Bool × String))) (x : String → Bool)
    (he : ∀ row∈rows,row.1=false) (hl : ∀ row∈rows,row.2.length≤2) :
    cnfShortFamilyPenalty rows x=0 ↔ ∀ row∈rows,CnfSourceClause row.2 x := by
  rw [current_cnf_short_family_zero]
  constructor
  · intro h row hr
    rcases h row hr with hx | hx | hx
    · rw [he row hr] at hx; cases hx
    · have := hl row hr; omega
    · exact hx
  · intro h row hr; exact Or.inr (Or.inr (h row hr))

theorem current_cnf_short_unexcluded_sparse_zero {N : Nat} (names : Fin N ↪o String)
    (rows : List (Bool × List (Bool × Fin N))) (initial : PesNamedSparseState String)
    (x : String → Bool) (he : ∀ row∈rows,row.1=false)
    (hl : ∀ row∈rows,row.2.length≤2) :
    pesNamedFiniteEnergy names (cnfShortFamilyRun
      (rows.map (fun row => (row.1,row.2.map (fun p => (p.1,names p.2))))) initial) x=
      pesNamedFiniteEnergy names initial x ↔
      ∀ row∈rows,CnfSourceClause (row.2.map (fun p => (p.1,names p.2))) x := by
  rw [current_cnf_short_family_energy]
  have hz : pesNamedFiniteEnergy names initial x+
      cnfShortFamilyPenalty (rows.map (fun row => (row.1,row.2.map (fun p => (p.1,names p.2))))) x=
      pesNamedFiniteEnergy names initial x ↔
      cnfShortFamilyPenalty (rows.map (fun row => (row.1,row.2.map (fun p => (p.1,names p.2))))) x=0 := by omega
  rw [hz,current_cnf_short_unexcluded_family_zero]
  · simp only [List.forall_mem_map]
  · intro row hr
    obtain ⟨r,hmem,rfl⟩ := List.mem_map.mp hr
    exact he r hmem
  · intro row hr
    obtain ⟨r,hmem,rfl⟩ := List.mem_map.mp hr
    simpa only [List.length_map] using hl r hmem

-- Natural identifiers: maximum with default zero, including an empty inventory.
def cnfShortMaximum (ids : List Nat) : Nat := ids.foldr max 0

theorem current_cnf_short_maximum_empty : cnfShortMaximum []=0 := rfl

theorem current_cnf_short_maximum_bound (ids : List Nat) (n : Nat) :
    cnfShortMaximum ids≤n ↔ ∀ i∈ids,i≤n := by
  induction ids with
  | nil => simp [cnfShortMaximum]
  | cons i rest ih =>
    change max i (cnfShortMaximum rest)≤n ↔ _
    rw [max_le_iff,ih]
    simp only [List.forall_mem_cons]

theorem current_cnf_short_maximum_member (ids : List Nat) (i : Nat) (hi : i∈ids) :
    i≤cnfShortMaximum ids :=
  (current_cnf_short_maximum_bound ids _).mp (le_refl _) i hi

theorem current_cnf_short_initial_maximum (literalIds variableIds : List Nat) (n : Nat) :
    max (cnfShortMaximum literalIds) (cnfShortMaximum variableIds)≤n ↔
      (∀ i∈literalIds,i≤n) ∧ (∀ i∈variableIds,i≤n) := by
  rw [max_le_iff,current_cnf_short_maximum_bound,current_cnf_short_maximum_bound]

end CryptoQUBO
