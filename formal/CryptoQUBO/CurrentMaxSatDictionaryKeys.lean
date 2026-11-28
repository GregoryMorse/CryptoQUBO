module
public import CryptoQUBO.CurrentMaxSatExactBranchLoop
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
noncomputable section
namespace CryptoQUBO

/-- The actual ordered dictionary invariant, including absence of stored zero.
The key list is insertion order, rather than a sorted or overapproximated set. -/
def pesNamedDictionaryValid (entries : (String × String) → Option Int)
    (keys : List (String × String)) : Prop :=
  keys.Nodup ∧ (∀ key ∈ keys,pesNamedSparseKey key.1 key.2 = key) ∧
    (∀ key,key ∈ keys ↔ entries key ≠ none) ∧ (∀ key,entries key ≠ some 0)

/-- Python add_bqm deletes a zero total; a new nonzero key is appended, while
updating an existing nonzero key retains its position. Filtering a unique key
implements deletion and preserves the relative order of every other key. -/
def pesNamedDictionaryAddKeys (entries : (String × String) → Option Int)
    (keys : List (String × String)) (a b : String) (value : Int) :
    List (String × String) :=
  let key := pesNamedSparseKey a b
  let total := (entries key).getD 0 + value
  if total = 0 then keys.filter (fun other => decide (other ≠ key))
  else if key ∈ keys then keys else keys ++ [key]

def pesNamedDictionaryStep
    (state : PesNamedSparseState String × List (String × String))
    (event : PesNamedEmissionEvent String) :
    PesNamedSparseState String × List (String × String) :=
  (pesNamedEmissionEventStep state.1 event,
    match event with
    | .inl _ => state.2
    | .inr (value,a,b) => pesNamedDictionaryAddKeys state.1.entries state.2 a b value)

def pesNamedDictionaryRun
    (state : PesNamedSparseState String × List (String × String))
    (events : List (PesNamedEmissionEvent String)) :
    PesNamedSparseState String × List (String × String) :=
  events.foldl pesNamedDictionaryStep state

/-- Exact local dictionary order after all positive and polarity-correction
updates, allowing repeated/aliased wires, cancellation, deletion and reinsertion. -/
def cnfMaxSatLocalDictionaryKeys {n : Nat} (flags : Assignment n)
    (inputs : Fin n → String) (aux : Fin (cnfSourceAuxWidth n) → String) :
    List (String × String) :=
  (pesNamedDictionaryRun (cnfMaxSatEmptyStore,[])
    (pesNamedEmissionEvents (cnfProducerActualCoefficients n) flags inputs aux)).2

def cnfMaxSatDictionaryPreparedRow {N : Nat} (names : Fin N → String)
    (n : Nat) (flags : Assignment n) (inputs : Fin n → Fin N)
    (aux : Fin (cnfSourceAuxWidth n) → Fin N) (weight : Int) : CnfMaxSatPreparedClause N :=
  ⟨n,flags,inputs,aux,weight,
    cnfMaxSatLocalDictionaryKeys flags (fun i => names (inputs i)) (fun j => names (aux j))⟩

theorem current_pes_named_dictionary_key_canonical (a b : String) :
    pesNamedSparseKey (pesNamedSparseKey a b).1 (pesNamedSparseKey a b).2 =
      pesNamedSparseKey a b := by
  by_cases h : a ≤ b
  · simp [pesNamedSparseKey,h]
  · simp [pesNamedSparseKey,h,le_of_not_ge h]

theorem current_pes_named_dictionary_add_keys_mem
    (entries : (String × String) → Option Int) (keys : List (String × String))
    (a b : String) (value : Int) (other : String × String) :
    other ∈ pesNamedDictionaryAddKeys entries keys a b value ↔
      if (entries (pesNamedSparseKey a b)).getD 0 + value = 0 then
        other ∈ keys ∧ other ≠ pesNamedSparseKey a b
      else other ∈ keys ∨ other = pesNamedSparseKey a b := by
  dsimp only [pesNamedDictionaryAddKeys]
  split_ifs <;> simp_all

theorem current_pes_named_dictionary_add_valid
    (entries : (String × String) → Option Int) (keys : List (String × String))
    (hvalid : pesNamedDictionaryValid entries keys) (a b : String) (value : Int) :
    pesNamedDictionaryValid (pesNamedSparseAdd entries a b value)
      (pesNamedDictionaryAddKeys entries keys a b value) := by
  rcases hvalid with ⟨hn,hc,hs,hz⟩
  let key := pesNamedSparseKey a b
  let total := (entries key).getD 0 + value
  have hmem := current_pes_named_dictionary_add_keys_mem entries keys a b value
  refine ⟨?_,?_,?_,?_⟩
  · dsimp only [pesNamedDictionaryAddKeys]
    split_ifs with htotal hpresent
    · exact hn.filter _
    · exact hn
    · simpa only [List.concat_eq_append] using (List.Nodup.concat hpresent hn)
  · intro other ho
    rw [hmem] at ho
    split_ifs at ho with htotal
    · exact hc other ho.1
    · rcases ho with ho | ho
      · exact hc other ho
      · subst other
        exact current_pes_named_dictionary_key_canonical a b
  · intro other
    rw [hmem]
    by_cases he : other = key
    · subst other
      by_cases ht : total = 0 <;>
        simp [pesNamedSparseAdd,key,total] at ht ⊢
    · by_cases ht : total = 0 <;>
        simp_all [pesNamedSparseAdd,key,total]
  · intro other
    by_cases he : other = key
    · subst other
      by_cases ht : total = 0 <;>
        simp_all [pesNamedSparseAdd,key,total]
    · have he' : other ≠ pesNamedSparseKey a b := he
      simpa [pesNamedSparseAdd,he'] using hz other

theorem current_pes_named_dictionary_step_valid
    (state : PesNamedSparseState String × List (String × String))
    (event : PesNamedEmissionEvent String)
    (hvalid : pesNamedDictionaryValid state.1.entries state.2) :
    pesNamedDictionaryValid (pesNamedDictionaryStep state event).1.entries
      (pesNamedDictionaryStep state event).2 := by
  rcases event with value | ⟨value,a,b⟩
  · exact hvalid
  · exact current_pes_named_dictionary_add_valid _ _ hvalid a b value

theorem current_pes_named_dictionary_run_state
    (state : PesNamedSparseState String × List (String × String))
    (events : List (PesNamedEmissionEvent String)) :
    (pesNamedDictionaryRun state events).1 = pesNamedEmissionEventRun state.1 events := by
  induction events generalizing state with
  | nil => rfl
  | cons event rest ih =>
    simpa only [pesNamedDictionaryRun,pesNamedEmissionEventRun,List.foldl_cons,
      pesNamedDictionaryStep] using ih (pesNamedDictionaryStep state event)

theorem current_pes_named_dictionary_run_valid
    (state : PesNamedSparseState String × List (String × String))
    (events : List (PesNamedEmissionEvent String))
    (hvalid : pesNamedDictionaryValid state.1.entries state.2) :
    pesNamedDictionaryValid (pesNamedDictionaryRun state events).1.entries
      (pesNamedDictionaryRun state events).2 := by
  induction events generalizing state with
  | nil => exact hvalid
  | cons event rest ih =>
    exact ih (pesNamedDictionaryStep state event)
      (current_pes_named_dictionary_step_valid state event hvalid)

theorem current_cnf_maxsat_local_dictionary_valid {n : Nat} (flags : Assignment n)
    (inputs : Fin n → String) (aux : Fin (cnfSourceAuxWidth n) → String) :
    pesNamedDictionaryValid (cnfMaxSatLocalStore flags inputs aux).entries
      (cnfMaxSatLocalDictionaryKeys flags inputs aux) := by
  have he : pesNamedDictionaryValid cnfMaxSatEmptyStore.entries [] := by
    simp [pesNamedDictionaryValid,cnfMaxSatEmptyStore]
  have hv := current_pes_named_dictionary_run_valid (cnfMaxSatEmptyStore,[])
    (pesNamedEmissionEvents (cnfProducerActualCoefficients n) flags inputs aux) he
  rw [current_pes_named_dictionary_run_state] at hv
  exact hv

theorem current_cnf_maxsat_dictionary_prepared_keys {N : Nat}
    (names : Fin N → String) (n : Nat) (flags : Assignment n)
    (inputs : Fin n → Fin N) (aux : Fin (cnfSourceAuxWidth n) → Fin N) (weight : Int) :
    cnfMaxSatPreparedKeys names (cnfMaxSatDictionaryPreparedRow names n flags inputs aux weight) := by
  intro _
  obtain ⟨hn,hc,hs,_⟩ := current_cnf_maxsat_local_dictionary_valid flags
    (fun i => names (inputs i)) (fun j => names (aux j))
  refine ⟨hn,hc,?_⟩
  intro key hk
  have he : (cnfMaxSatLocalStore flags (fun i => names (inputs i))
      (fun j => names (aux j))).entries key = none := by
    by_contra h
    exact hk ((hs key).mpr h)
  rw [he]
  rfl

end CryptoQUBO
