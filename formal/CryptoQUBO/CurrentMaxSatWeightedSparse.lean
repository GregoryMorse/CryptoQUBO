module
public import CryptoQUBO.CurrentMaxSatExactCallerWitness
public import CryptoQUBO.CurrentPesNamedEmissionEvents
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
noncomputable section
namespace CryptoQUBO

/-- The actual caller's `for pair, coefficient in local.items()` loop. -/
def cnfMaxSatWeightedEntries (initial emitted : (String × String) → Option Int)
    (weight : Int) (keys : List (String × String)) : (String × String) → Option Int :=
  keys.foldl (fun store key =>
    pesNamedSparseAdd store key.1 key.2 (weight * (emitted key).getD 0)) initial

/-- Both returned coefficients AND the independently returned offset are scaled. -/
def cnfMaxSatWeightedMerge (initial emitted : PesNamedSparseState String)
    (weight : Int) (keys : List (String × String)) : PesNamedSparseState String :=
  ⟨initial.offset + weight * emitted.offset,
    cnfMaxSatWeightedEntries initial.entries emitted.entries weight keys⟩

def cnfMaxSatEmptyStore : PesNamedSparseState String := ⟨0,fun _ => none⟩

/-- The literal n>=2 emitter call, before the weighted dictionary loop. -/
def cnfMaxSatLocalStore {n : Nat} (flags : Assignment n) (wires : Fin n → String)
    (aux : Fin (cnfSourceAuxWidth n) → String) : PesNamedSparseState String :=
  pesNamedEmissionEventRun cnfMaxSatEmptyStore
    (pesNamedEmissionEvents (cnfProducerActualCoefficients n) flags wires aux)

/-- Exact unary source branch: update offset, then call add_bqm on the diagonal. -/
def cnfMaxSatUnaryEvents (negative : Bool) (wire : String) (weight : Int) :
    List (PesNamedEmissionEvent String) :=
  [.inl (if negative then 0 else weight),
    .inr ((if negative then weight else -weight),wire,wire)]

theorem current_cnf_maxsat_weighted_add_getD (store : (String × String) → Option Int)
    (a b : String) (value : Int) (key : String × String) :
    (pesNamedSparseAdd store a b value key).getD 0 =
      (store key).getD 0 + if key = pesNamedSparseKey a b then value else 0 := by
  by_cases h : key = pesNamedSparseKey a b
  · subst key
    simp only [pesNamedSparseAdd,Function.update_self,ite_true]
    split_ifs with hz <;> simp_all
  · simp [pesNamedSparseAdd,h]

theorem current_cnf_maxsat_weighted_entries_getD
    (initial emitted : (String × String) → Option Int) (weight : Int)
    (keys : List (String × String)) (hn : keys.Nodup)
    (hk : ∀ key ∈ keys,pesNamedSparseKey key.1 key.2 = key) (key : String × String) :
    (cnfMaxSatWeightedEntries initial emitted weight keys key).getD 0 =
      (initial key).getD 0 + if key ∈ keys then weight * (emitted key).getD 0 else 0 := by
  induction keys generalizing initial with
  | nil => simp [cnfMaxSatWeightedEntries]
  | cons head tail ih =>
    change (cnfMaxSatWeightedEntries
      (pesNamedSparseAdd initial head.1 head.2 (weight * (emitted head).getD 0))
      emitted weight tail key).getD 0 = _
    rw [ih _ (List.nodup_cons.mp hn).2
      (fun k hm => hk k (List.mem_cons_of_mem head hm)),
      current_cnf_maxsat_weighted_add_getD,hk head (by simp)]
    by_cases h : key = head
    · subst key
      simp [(List.nodup_cons.mp hn).1]
    · by_cases ht : key ∈ tail <;> simp [h,ht]

theorem current_cnf_maxsat_weighted_entries_complete
    (initial emitted : (String × String) → Option Int) (weight : Int)
    (keys : List (String × String)) (hn : keys.Nodup)
    (hk : ∀ key ∈ keys,pesNamedSparseKey key.1 key.2 = key)
    (hc : ∀ key,key ∉ keys → (emitted key).getD 0 = 0) (key : String × String) :
    (cnfMaxSatWeightedEntries initial emitted weight keys key).getD 0 =
      (initial key).getD 0 + weight * (emitted key).getD 0 := by
  rw [current_cnf_maxsat_weighted_entries_getD initial emitted weight keys hn hk key]
  by_cases h : key ∈ keys
  · simp [h]
  · simp [h,hc key h]

theorem current_cnf_maxsat_weighted_merge_energy {N : Nat} (names : Fin N → String)
    (initial emitted : PesNamedSparseState String) (weight : Int)
    (keys : List (String × String)) (hn : keys.Nodup)
    (hk : ∀ key ∈ keys,pesNamedSparseKey key.1 key.2 = key)
    (hc : ∀ key,key ∉ keys → (emitted.entries key).getD 0 = 0) (x : String → Bool) :
    pesNamedFiniteEnergy names (cnfMaxSatWeightedMerge initial emitted weight keys) x =
      pesNamedFiniteEnergy names initial x + weight * pesNamedFiniteEnergy names emitted x := by
  have hs : (∑ key : Fin N × Fin N,
      (cnfMaxSatWeightedEntries initial.entries emitted.entries weight keys
        (names key.1,names key.2)).getD 0 * bit (x (names key.1)) * bit (x (names key.2))) =
      (∑ key : Fin N × Fin N,(initial.entries (names key.1,names key.2)).getD 0 *
        bit (x (names key.1)) * bit (x (names key.2))) +
      weight * (∑ key : Fin N × Fin N,(emitted.entries (names key.1,names key.2)).getD 0 *
        bit (x (names key.1)) * bit (x (names key.2))) := by
    rw [Finset.mul_sum,←Finset.sum_add_distrib]
    apply Finset.sum_congr rfl
    intro key _
    rw [current_cnf_maxsat_weighted_entries_complete initial.entries emitted.entries weight keys hn hk hc]
    ring
  unfold pesNamedFiniteEnergy cnfMaxSatWeightedMerge
  dsimp only
  rw [hs]
  ring

theorem current_cnf_maxsat_empty_store_energy {N : Nat} (names : Fin N → String)
    (x : String → Bool) : pesNamedFiniteEnergy names cnfMaxSatEmptyStore x = 0 := by
  simp [pesNamedFiniteEnergy,cnfMaxSatEmptyStore]

theorem current_cnf_maxsat_empty_clause_energy {N : Nat} (names : Fin N → String)
    (initial : PesNamedSparseState String) (weight : Int) (x : String → Bool) :
    pesNamedFiniteEnergy names (pesNamedEmissionEventRun initial [.inl weight]) x =
      pesNamedFiniteEnergy names initial x + weight := by
  have he : pesNamedEmissionEventRun initial [.inl weight] =
      (⟨initial.offset+weight,initial.entries⟩ : PesNamedSparseState String) := rfl
  rw [he]
  unfold pesNamedFiniteEnergy
  dsimp only
  ring

theorem current_cnf_maxsat_unary_clause_energy {N : Nat} (names : Fin N ↪o String)
    (initial : PesNamedSparseState String) (negative : Bool) (wire : Fin N)
    (weight : Int) (x : String → Bool) :
    pesNamedFiniteEnergy names
      (pesNamedEmissionEventRun initial (cnfMaxSatUnaryEvents negative (names wire) weight)) x =
      pesNamedFiniteEnergy names initial x +
        weight * (if Bool.xor (x (names wire)) negative then 0 else 1) := by
  have he : pesNamedEmissionEventRun initial (cnfMaxSatUnaryEvents negative (names wire) weight) =
      pesNamedEmit names initial
        ([.constant (if negative then 0 else weight),
          .linear (if negative then weight else -weight) wire] : List (QTerm N)) := by
    cases negative <;> rfl
  rw [he,current_pes_named_energy_pullback,current_pes_named_emit_transport,
    current_pes_sparse_emit_energy]
  change pesNamedFiniteEnergy names initial x + _ = _
  cases negative <;> cases h : x (names wire) <;>
    simp [termsEval,termEval,bit,h]

theorem current_cnf_maxsat_local_store_energy {n N : Nat} (names : Fin N ↪o String)
    (flags : Assignment n) (inputs : Fin n → Fin N)
    (aux : Fin (cnfSourceAuxWidth n) → Fin N) (x : String → Bool) :
    pesNamedFiniteEnergy names
      (cnfMaxSatLocalStore flags (fun i => names (inputs i)) (fun j => names (aux j))) x =
      cnfProducerActualEnergy n
        (population n (fun i => Bool.xor (x (names (inputs i))) (flags i)))
        (fun j => x (names (aux j))) := by
  have he : cnfMaxSatLocalStore flags (fun i => names (inputs i)) (fun j => names (aux j)) =
      pesNamedEmit names cnfMaxSatEmptyStore
        (pesEmissionTerms (cnfProducerActualCoefficients n) flags inputs aux) := by
    simpa only [cnfMaxSatLocalStore,Function.comp_def] using
      current_pes_named_emission_store_exact (fun i => names i)
        cnfMaxSatEmptyStore (cnfProducerActualCoefficients n) flags inputs aux
  rw [he,current_pes_named_emission_energy,current_cnf_maxsat_empty_store_energy,
    current_cnf_return_polynomial_population]
  simp

theorem current_cnf_maxsat_weighted_long_clause_energy {n N : Nat}
    (names : Fin N ↪o String) (initial : PesNamedSparseState String)
    (flags : Assignment n) (inputs : Fin n → Fin N)
    (aux : Fin (cnfSourceAuxWidth n) → Fin N) (weight : Int)
    (keys : List (String × String)) (hn : keys.Nodup)
    (hk : ∀ key ∈ keys,pesNamedSparseKey key.1 key.2 = key)
    (hc : ∀ key,key ∉ keys →
      ((cnfMaxSatLocalStore flags (fun i => names (inputs i))
        (fun j => names (aux j))).entries key).getD 0 = 0) (x : String → Bool) :
    pesNamedFiniteEnergy names
      (cnfMaxSatWeightedMerge initial
        (cnfMaxSatLocalStore flags (fun i => names (inputs i)) (fun j => names (aux j))) weight keys) x =
      pesNamedFiniteEnergy names initial x + weight * cnfProducerActualEnergy n
        (population n (fun i => Bool.xor (x (names (inputs i))) (flags i)))
        (fun j => x (names (aux j))) := by
  rw [current_cnf_maxsat_weighted_merge_energy names initial _ weight keys hn hk hc,
    current_cnf_maxsat_local_store_energy]

def cnfMaxSatLongReconstruction {n : Nat} (used : List String)
    (candidates : Fin (cnfSourceAuxWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) : String → Bool :=
  pesFreshNamedExtend used candidates original
    (cnfProducerSelection n (max 1 (population n (fun i => Bool.xor (original (wires i)) (flags i)))))

theorem current_cnf_maxsat_long_reconstruction_frame {n : Nat} (used : List String)
    (candidates : Fin (cnfSourceAuxWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) (name : String) (hn : name ∈ used) :
    cnfMaxSatLongReconstruction used candidates flags wires original name = original name :=
  current_pes_fresh_named_extend_used _ _ _ _ _ hn

theorem current_cnf_maxsat_long_reconstruction_aux {n : Nat} (used : List String)
    (candidates : Fin (cnfSourceAuxWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) (j : Fin (cnfSourceAuxWidth n)) :
    cnfMaxSatLongReconstruction used candidates flags wires original (pesFreshAuxLabels used candidates j) =
      cnfProducerSelection n (max 1 (population n (fun i => Bool.xor (original (wires i)) (flags i)))) j :=
  current_pes_fresh_named_extend_aux _ _ _ _ _

theorem current_cnf_maxsat_weighted_long_clause_lower_bound {n N : Nat} (hwidth : 2 ≤ n)
    (names : Fin N ↪o String) (initial : PesNamedSparseState String)
    (flags : Assignment n) (inputs : Fin n → Fin N)
    (aux : Fin (cnfSourceAuxWidth n) → Fin N) (weight : Int) (hw : 0 ≤ weight)
    (keys : List (String × String)) (hn : keys.Nodup)
    (hk : ∀ key ∈ keys,pesNamedSparseKey key.1 key.2 = key)
    (hc : ∀ key,key ∉ keys →
      ((cnfMaxSatLocalStore flags (fun i => names (inputs i))
        (fun j => names (aux j))).entries key).getD 0 = 0) (x : String → Bool) :
    pesNamedFiniteEnergy names initial x + weight *
      (if population n (fun i => Bool.xor (x (names (inputs i))) (flags i)) = 0 then 1 else 0) ≤
      pesNamedFiniteEnergy names
        (cnfMaxSatWeightedMerge initial
          (cnfMaxSatLocalStore flags (fun i => names (inputs i)) (fun j => names (aux j))) weight keys) x := by
  let p := population n (fun i => Bool.xor (x (names (inputs i))) (flags i))
  have hp : p < n+1 := by have := population_bound n (fun i => Bool.xor (x (names (inputs i))) (flags i)); omega
  have hl : (if p = 0 then (1 : Int) else 0) ≤
      cnfProducerActualEnergy n p (fun j => x (names (aux j))) :=
    (current_cnf_return_scalar_unit_cost n hwidth).lower_bound ⟨p,hp⟩ (fun j => x (names (aux j)))
  have hm := Int.mul_le_mul_of_nonneg_left hl hw
  rw [current_cnf_maxsat_weighted_long_clause_energy names initial flags inputs aux weight keys hn hk hc]
  dsimp only [p] at hm
  omega

theorem current_cnf_maxsat_weighted_long_clause_attains {n N : Nat} (hwidth : 2 ≤ n)
    (names : Fin N ↪o String) (initial : PesNamedSparseState String)
    (used : List String) (candidates : Fin (cnfSourceAuxWidth n) → String)
    (flags : Assignment n) (inputs : Fin n → Fin N)
    (aux : Fin (cnfSourceAuxWidth n) → Fin N)
    (hi : ∀ i,names (inputs i) ∈ used)
    (ha : ∀ j,names (aux j) = pesFreshAuxLabels used candidates j)
    (hs : ∀ a b,(initial.entries (a,b)).getD 0 ≠ 0 → a ∈ used ∧ b ∈ used)
    (weight : Int) (keys : List (String × String)) (hn : keys.Nodup)
    (hk : ∀ key ∈ keys,pesNamedSparseKey key.1 key.2 = key)
    (hc : ∀ key,key ∉ keys →
      ((cnfMaxSatLocalStore flags (fun i => names (inputs i))
        (fun j => names (aux j))).entries key).getD 0 = 0) (original : String → Bool) :
    pesNamedFiniteEnergy names
      (cnfMaxSatWeightedMerge initial
        (cnfMaxSatLocalStore flags (fun i => names (inputs i)) (fun j => names (aux j))) weight keys)
      (cnfMaxSatLongReconstruction used candidates flags (fun i => names (inputs i)) original) =
      pesNamedFiniteEnergy names initial original + weight *
        (if population n (fun i => Bool.xor (original (names (inputs i))) (flags i)) = 0 then 1 else 0) := by
  let witness := cnfMaxSatLongReconstruction used candidates flags (fun i => names (inputs i)) original
  have hf : ∀ name ∈ used,witness name = original name :=
    fun name hm => current_cnf_maxsat_long_reconstruction_frame used candidates flags _ original name hm
  have hinput : ∀ i,witness (names (inputs i)) = original (names (inputs i)) := fun i => hf _ (hi i)
  have haux : ∀ j,witness (names (aux j)) = cnfProducerSelection n
      (max 1 (population n (fun i => Bool.xor (original (names (inputs i))) (flags i)))) j := by
    intro j
    rw [ha j]
    exact current_cnf_maxsat_long_reconstruction_aux used candidates flags _ original j
  change pesNamedFiniteEnergy names _ witness = _
  rw [current_cnf_maxsat_weighted_long_clause_energy names initial flags inputs aux weight keys hn hk hc]
  simp_rw [hinput,haux]
  rw [current_cnf_maxsat_exact_selection_unit_cost n _ hwidth (population_bound n _),
    current_pes_named_initial_energy_frame names initial used witness original hs hf]

end CryptoQUBO
