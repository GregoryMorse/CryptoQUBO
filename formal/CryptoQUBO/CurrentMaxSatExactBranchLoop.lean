module
public import CryptoQUBO.CurrentMaxSatWeightedSparse
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
noncomputable section
namespace CryptoQUBO

/-- The post-codec data for one actual caller iteration.  Inputs may repeat or
alias.  The auxiliary inventory and actual dictionary iteration keys remain
explicit; their production by the host/allocation code is a separate bridge. -/
def CnfMaxSatPreparedClause (N : Nat) :=
  Σ n : Nat, Assignment n × (Fin n → Fin N) ×
    (Fin (cnfSourceAuxWidth n) → Fin N) × Int × List (String × String)

/-- Exactly the dictionary-key conditions used by the accepted sparse merge.
The empty and unary source returns do not iterate a local dictionary. -/
def cnfMaxSatPreparedKeys {N : Nat} (names : Fin N → String)
    (row : CnfMaxSatPreparedClause N) : Prop :=
  let ⟨n,flags,inputs,aux,_,keys⟩ := row
  2 ≤ n → keys.Nodup ∧
    (∀ key ∈ keys,pesNamedSparseKey key.1 key.2 = key) ∧
    (∀ key,key ∉ keys →
      ((cnfMaxSatLocalStore flags (fun i => names (inputs i))
        (fun j => names (aux j))).entries key).getD 0 = 0)

def cnfMaxSatPreparedUnitCost {N : Nat} (names : Fin N → String)
    (row : CnfMaxSatPreparedClause N) (x : String → Bool) : Int :=
  let ⟨n,flags,inputs,_,_,_⟩ := row
  if population n (fun i => Bool.xor (x (names (inputs i))) (flags i)) = 0 then 1 else 0

/-- The unit local energy for all three literal source branches. -/
def cnfMaxSatPreparedEnergy {N : Nat} (names : Fin N → String)
    (row : CnfMaxSatPreparedClause N) (x : String → Bool) : Int :=
  let ⟨n,flags,inputs,aux,_,_⟩ := row
  if n = 0 then 1
  else if h : n = 1 then
    if Bool.xor (x (names (inputs ⟨0,by omega⟩))) (flags ⟨0,by omega⟩) then 0 else 1
  else cnfProducerActualEnergy n
    (population n (fun i => Bool.xor (x (names (inputs i))) (flags i)))
    (fun j => x (names (aux j)))

/-- The exact empty/unary/long updates in maxsat_weighted_to_qubo_exact.
The long branch calls the accepted merge of BOTH coefficients and offset. -/
def cnfMaxSatPreparedStep {N : Nat} (names : Fin N → String)
    (initial : PesNamedSparseState String) (row : CnfMaxSatPreparedClause N) :
    PesNamedSparseState String :=
  let ⟨n,flags,inputs,aux,weight,keys⟩ := row
  if n = 0 then pesNamedEmissionEventRun initial [.inl weight]
  else if h : n = 1 then
    pesNamedEmissionEventRun initial
      (cnfMaxSatUnaryEvents (flags ⟨0,by omega⟩) (names (inputs ⟨0,by omega⟩)) weight)
  else cnfMaxSatWeightedMerge initial
    (cnfMaxSatLocalStore flags (fun i => names (inputs i)) (fun j => names (aux j))) weight keys

/-- The caller's row loop retains list multiplicity and every weight. -/
def cnfMaxSatPreparedRun {N : Nat} (names : Fin N → String)
    (rows : List (CnfMaxSatPreparedClause N)) (initial : PesNamedSparseState String) :
    PesNamedSparseState String := rows.foldl (cnfMaxSatPreparedStep names) initial

def cnfMaxSatPreparedCost {N : Nat} (names : Fin N → String)
    (rows : List (CnfMaxSatPreparedClause N)) (x : String → Bool) : Int :=
  (rows.map (fun row => row.2.2.2.2.1 * cnfMaxSatPreparedUnitCost names row x)).sum

theorem current_cnf_maxsat_prepared_row_lower_bound {N : Nat}
    (names : Fin N → String) (row : CnfMaxSatPreparedClause N) (x : String → Bool) :
    cnfMaxSatPreparedUnitCost names row x ≤ cnfMaxSatPreparedEnergy names row x := by
  rcases row with ⟨n,flags,inputs,aux,weight,keys⟩
  by_cases h0 : n = 0
  · subst n
    simp [cnfMaxSatPreparedUnitCost,cnfMaxSatPreparedEnergy,population]
  · by_cases h1 : n = 1
    · subst n
      cases hx : Bool.xor (x (names (inputs 0))) (flags 0) <;>
        simp [cnfMaxSatPreparedUnitCost,cnfMaxSatPreparedEnergy,population,natBit,hx]
    · have hw : 2 ≤ n := by omega
      simpa only [cnfMaxSatPreparedUnitCost,cnfMaxSatPreparedEnergy,h0,h1,↓reduceDIte,↓reduceIte] using
        (current_cnf_return_scalar_unit_cost n hw).lower_bound
          ⟨population n (fun i => Bool.xor (x (names (inputs i))) (flags i)),
            by have := population_bound n (fun i => Bool.xor (x (names (inputs i))) (flags i));omega⟩
          (fun j => x (names (aux j)))

/-- Literal returned count metadata suffices for this row's exact attained
cost, provided the SAME primary values and its fresh auxiliary values are used. -/
theorem current_cnf_maxsat_prepared_row_attains {N : Nat}
    (names : Fin N → String) (row : CnfMaxSatPreparedClause N)
    (original x : String → Bool)
    (hi : ∀ i,x (names (row.2.2.1 i)) = original (names (row.2.2.1 i)))
    (ha : 2 ≤ row.1 → ∀ j,x (names (row.2.2.2.1 j)) =
      cnfProducerSelection row.1 (max 1
        (population row.1 (fun i => Bool.xor (original (names (row.2.2.1 i))) (row.2.1 i)))) j) :
    cnfMaxSatPreparedEnergy names row x = cnfMaxSatPreparedUnitCost names row original := by
  rcases row with ⟨n,flags,inputs,aux,weight,keys⟩
  by_cases h0 : n = 0
  · subst n
    simp [cnfMaxSatPreparedUnitCost,cnfMaxSatPreparedEnergy,population]
  · by_cases h1 : n = 1
    · subst n
      have hin : x (names (inputs 0)) = original (names (inputs 0)) := hi 0
      cases hx : Bool.xor (original (names (inputs 0))) (flags 0) <;>
        simp [cnfMaxSatPreparedEnergy,cnfMaxSatPreparedUnitCost,population,natBit,hin,hx]
    · have hw : 2 ≤ n := by omega
      simp only [cnfMaxSatPreparedEnergy,cnfMaxSatPreparedUnitCost,h0,h1,↓reduceDIte,↓reduceIte]
      simp_rw [hi,ha hw]
      exact current_cnf_maxsat_exact_selection_unit_cost n _ hw (population_bound n _)

theorem current_cnf_maxsat_prepared_step_energy {N : Nat}
    (names : Fin N ↪o String) (initial : PesNamedSparseState String)
    (row : CnfMaxSatPreparedClause N) (hk : cnfMaxSatPreparedKeys names row)
    (x : String → Bool) :
    pesNamedFiniteEnergy names (cnfMaxSatPreparedStep names initial row) x =
      pesNamedFiniteEnergy names initial x +
        row.2.2.2.2.1 * cnfMaxSatPreparedEnergy names row x := by
  rcases row with ⟨n,flags,inputs,aux,weight,keys⟩
  by_cases h0 : n = 0
  · simp [cnfMaxSatPreparedStep,cnfMaxSatPreparedEnergy,h0,
      current_cnf_maxsat_empty_clause_energy]
  · by_cases h1 : n = 1
    · simp only [cnfMaxSatPreparedStep,cnfMaxSatPreparedEnergy,h1,↓reduceDIte]
      exact current_cnf_maxsat_unary_clause_energy names initial (flags ⟨0,by omega⟩)
        (inputs ⟨0,by omega⟩) weight x
    · have hw : 2 ≤ n := by omega
      obtain ⟨hn,hcanonical,hcomplete⟩ := hk hw
      simpa only [cnfMaxSatPreparedStep,cnfMaxSatPreparedEnergy,h0,h1,↓reduceDIte,↓reduceIte] using
        current_cnf_maxsat_weighted_long_clause_energy names initial flags inputs aux weight
          keys hn hcanonical hcomplete x

/-- Exact full returned-store energy, including the initial offset, every row,
duplicate rows, empty families and zero weights.  No SAT-only deduplication. -/
theorem current_cnf_maxsat_prepared_run_energy {N : Nat}
    (names : Fin N ↪o String) (rows : List (CnfMaxSatPreparedClause N))
    (initial : PesNamedSparseState String)
    (hk : ∀ row ∈ rows,cnfMaxSatPreparedKeys names row) (x : String → Bool) :
    pesNamedFiniteEnergy names (cnfMaxSatPreparedRun names rows initial) x =
      pesNamedFiniteEnergy names initial x +
        (rows.map (fun row => row.2.2.2.2.1 * cnfMaxSatPreparedEnergy names row x)).sum := by
  induction rows generalizing initial with
  | nil => simp [cnfMaxSatPreparedRun]
  | cons row rest ih =>
    change pesNamedFiniteEnergy names
      (cnfMaxSatPreparedRun names rest (cnfMaxSatPreparedStep names initial row)) x = _
    rw [ih _ (fun r hr => hk r (List.mem_cons_of_mem row hr)),
      current_cnf_maxsat_prepared_step_energy names initial row (hk row (by simp)) x]
    simp only [List.map_cons,List.sum_cons]
    omega

theorem current_cnf_maxsat_prepared_run_lower_bound {N : Nat}
    (names : Fin N ↪o String) (rows : List (CnfMaxSatPreparedClause N))
    (initial : PesNamedSparseState String)
    (hk : ∀ row ∈ rows,cnfMaxSatPreparedKeys names row)
    (hw : ∀ row ∈ rows,0 ≤ row.2.2.2.2.1) (x : String → Bool) :
    pesNamedFiniteEnergy names initial x + cnfMaxSatPreparedCost names rows x ≤
      pesNamedFiniteEnergy names (cnfMaxSatPreparedRun names rows initial) x := by
  rw [current_cnf_maxsat_prepared_run_energy names rows initial hk x]
  unfold cnfMaxSatPreparedCost
  have hs : (rows.map (fun row => row.2.2.2.2.1 * cnfMaxSatPreparedUnitCost names row x)).sum ≤
      (rows.map (fun row => row.2.2.2.2.1 * cnfMaxSatPreparedEnergy names row x)).sum := by
    induction rows with
    | nil => rfl
    | cons row rest ih =>
      have hr := Int.mul_le_mul_of_nonneg_left
        (current_cnf_maxsat_prepared_row_lower_bound names row x) (hw row (by simp))
      have ht := ih (fun r hm => hk r (List.mem_cons_of_mem row hm))
        (fun r hm => hw r (List.mem_cons_of_mem row hm))
      simp only [List.map_cons,List.sum_cons]
      omega
  omega

/-- One simultaneous metadata assignment gives the exact whole-row objective
even when it is positive.  Existence from the allocator/metadata loop, raw codec
and normalization correspondence remain explicit separate source obligations. -/
theorem current_cnf_maxsat_prepared_run_attains {N : Nat}
    (names : Fin N ↪o String) (rows : List (CnfMaxSatPreparedClause N))
    (initial : PesNamedSparseState String)
    (hk : ∀ row ∈ rows,cnfMaxSatPreparedKeys names row)
    (original x : String → Bool)
    (hi : ∀ row ∈ rows,∀ i,x (names (row.2.2.1 i)) = original (names (row.2.2.1 i)))
    (ha : ∀ row ∈ rows,2 ≤ row.1 → ∀ j,x (names (row.2.2.2.1 j)) =
      cnfProducerSelection row.1 (max 1
        (population row.1 (fun i => Bool.xor (original (names (row.2.2.1 i))) (row.2.1 i)))) j)
    (hframe : pesNamedFiniteEnergy names initial x = pesNamedFiniteEnergy names initial original) :
    pesNamedFiniteEnergy names (cnfMaxSatPreparedRun names rows initial) x =
      pesNamedFiniteEnergy names initial original + cnfMaxSatPreparedCost names rows original := by
  rw [current_cnf_maxsat_prepared_run_energy names rows initial hk x,hframe]
  unfold cnfMaxSatPreparedCost
  congr 1
  congr 1
  apply List.map_congr_left
  intro row hr
  rw [current_cnf_maxsat_prepared_row_attains names row original x (hi row hr) (ha row hr)]

end CryptoQUBO
