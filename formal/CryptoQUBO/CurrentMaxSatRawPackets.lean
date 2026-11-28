module
public import CryptoQUBO.CurrentMaxSatDictionaryKeys
public import CryptoQUBO.CurrentMaxSatWeightedNormalization
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
noncomputable section
namespace CryptoQUBO

/-- The finite primary-map view after host integer/String decoding. Aliases and
index zero remain valid; absence is the actual missing-index branch. -/
def CnfMaxSatRawAvailable {N : Nat} (lookup : Nat → Option (Fin N))
    (row : List Int) : Prop := ∀ literal ∈ row,(lookup literal.natAbs).isSome

/-- The typed raw loop checks each weight BEFORE inspecting or aggregating its
clause. Host type/heap codecs remain separate from this Int-domain contract. -/
def cnfMaxSatRawAccepted {N : Nat} (lookup : Nat → Option (Fin N))
    (rows : List (List Int × Int)) : Bool :=
  rows.all (fun row => decide (0 ≤ row.2) &&
    row.1.all (fun literal => (lookup literal.natAbs).isSome))

def cnfMaxSatRawValidate {N : Nat} (lookup : Nat → Option (Fin N))
    (rows : List (List Int × Int)) : Option (List (List Int × Int)) :=
  if cnfMaxSatRawAccepted lookup rows then some rows else none

def cnfMaxSatRawFlags (row : List Int) : Assignment row.length :=
  fun i => decide (row.get i < 0)

def cnfMaxSatRawInputs {N : Nat} (lookup : Nat → Option (Fin N)) (row : List Int)
    (available : CnfMaxSatRawAvailable lookup row) : Fin row.length → Fin N :=
  fun i => (lookup (row.get i).natAbs).get (available _ (List.get_mem row i))

def cnfMaxSatRawPacket {N : Nat} (names : Fin N → String)
    (lookup : Nat → Option (Fin N)) (row : List Int × Int)
    (available : CnfMaxSatRawAvailable lookup row.1)
    (aux : Fin (cnfSourceAuxWidth row.1.length) → Fin N) : CnfMaxSatPreparedClause N :=
  cnfMaxSatDictionaryPreparedRow names row.1.length (cnfMaxSatRawFlags row.1)
    (cnfMaxSatRawInputs lookup row.1 available) aux row.2

def cnfMaxSatRawIndexValues {N : Nat} (names : Fin N → String)
    (lookup : Nat → Option (Fin N)) (x : String → Bool) : Nat → Bool :=
  fun index => ((lookup index).map (fun i => x (names i))).getD false

/-- Every row occurrence gets its own auxiliary packet, even for duplicates.
The actual fresh-allocation/metadata loop must supply this indexed family. -/
def cnfMaxSatRawPreparedRows {N : Nat} (names : Fin N → String)
    (lookup : Nat → Option (Fin N)) (rows : List (List Int × Int))
    (available : ∀ row ∈ rows,CnfMaxSatRawAvailable lookup row.1)
    (aux : (i : Fin rows.length) → Fin (cnfSourceAuxWidth (rows.get i).1.length) → Fin N) :
    List (CnfMaxSatPreparedClause N) :=
  List.ofFn (fun i => cnfMaxSatRawPacket names lookup (rows.get i)
    (available _ (List.get_mem rows i)) (aux i))

theorem current_cnf_maxsat_raw_validation {N : Nat} (lookup : Nat → Option (Fin N))
    (rows output : List (List Int × Int)) :
    cnfMaxSatRawValidate lookup rows = some output ↔
      output = rows ∧ ∀ row ∈ rows,0 ≤ row.2 ∧ CnfMaxSatRawAvailable lookup row.1 := by
  by_cases h : cnfMaxSatRawAccepted lookup rows = true
  · have hr : ∀ row ∈ rows,0 ≤ row.2 ∧ CnfMaxSatRawAvailable lookup row.1 := by
      simpa [cnfMaxSatRawAccepted,CnfMaxSatRawAvailable,List.all_eq_true] using h
    constructor
    · intro ok
      have he : rows = output := by simpa [cnfMaxSatRawValidate,h] using ok
      exact ⟨he.symm,hr⟩
    · rintro ⟨rfl,_⟩
      simp [cnfMaxSatRawValidate,h]
  · have hr : ¬∀ row ∈ rows,0 ≤ row.2 ∧ CnfMaxSatRawAvailable lookup row.1 := by
      simpa [cnfMaxSatRawAccepted,CnfMaxSatRawAvailable,List.all_eq_true] using h
    constructor
    · intro ok
      simp [cnfMaxSatRawValidate,h] at ok
    · rintro ⟨_,ready⟩
      exact False.elim (hr ready)

theorem current_cnf_maxsat_raw_negative_rejected {N : Nat}
    (lookup : Nat → Option (Fin N)) (rows : List (List Int × Int))
    (negative : ∃ row ∈ rows,row.2 < 0) : cnfMaxSatRawValidate lookup rows = none := by
  have h : cnfMaxSatRawAccepted lookup rows ≠ true := by
    intro accepted
    have ready := (current_cnf_maxsat_raw_validation lookup rows rows).mp
      (by simp [cnfMaxSatRawValidate,accepted])
    obtain ⟨row,member,hn⟩ := negative
    have := (ready.2 row member).1
    omega
  simp [cnfMaxSatRawValidate,h]

theorem current_cnf_maxsat_merge_available {N : Nat} (lookup : Nat → Option (Fin N))
    (row : List Int) (weight : Int) (accumulated : List (List Int × Int))
    (hr : CnfMaxSatRawAvailable lookup row)
    (ha : ∀ entry ∈ accumulated,CnfMaxSatRawAvailable lookup entry.1) :
    ∀ entry ∈ cnfMaxSatMergeWeight row weight accumulated,
      CnfMaxSatRawAvailable lookup entry.1 := by
  induction accumulated with
  | nil => simpa [cnfMaxSatMergeWeight] using hr
  | cons previous rest ih =>
    rcases previous with ⟨previous,value⟩
    have hp := ha (previous,value) (by simp)
    have ht : ∀ entry ∈ rest,CnfMaxSatRawAvailable lookup entry.1 :=
      fun entry hm => ha entry (List.mem_cons_of_mem (previous,value) hm)
    by_cases he : previous.toFinset = row.toFinset
    · simpa [cnfMaxSatMergeWeight,he] using And.intro hp ht
    · simpa [cnfMaxSatMergeWeight,he] using And.intro hp (ih ht)

theorem current_cnf_maxsat_fold_available {N : Nat} (lookup : Nat → Option (Fin N))
    (rows accumulated : List (List Int × Int))
    (hr : ∀ entry ∈ rows,CnfMaxSatRawAvailable lookup entry.1)
    (ha : ∀ entry ∈ accumulated,CnfMaxSatRawAvailable lookup entry.1) :
    ∀ entry ∈ rows.foldl (fun output row => cnfMaxSatMergeWeight row.1 row.2 output) accumulated,
      CnfMaxSatRawAvailable lookup entry.1 := by
  induction rows generalizing accumulated with
  | nil => exact ha
  | cons row rows ih =>
    rw [List.foldl_cons]
    exact ih _ (fun entry hm => hr entry (List.mem_cons_of_mem row hm))
      (current_cnf_maxsat_merge_available lookup row.1 row.2 accumulated
        (hr row (by simp)) ha)

theorem current_cnf_maxsat_normalized_available {N : Nat} (lookup : Nat → Option (Fin N))
    (rows : List (List Int × Int))
    (hr : ∀ entry ∈ rows,CnfMaxSatRawAvailable lookup entry.1) :
    ∀ entry ∈ cnfMaxSatNormalizeWeighted rows,CnfMaxSatRawAvailable lookup entry.1 := by
  exact current_cnf_maxsat_fold_available lookup rows [] hr (by simp)

theorem current_cnf_maxsat_raw_input_lookup {N : Nat} (lookup : Nat → Option (Fin N))
    (row : List Int) (available : CnfMaxSatRawAvailable lookup row) (i : Fin row.length) :
    lookup (row.get i).natAbs = some (cnfMaxSatRawInputs lookup row available i) := by
  exact (Option.some_get _).symm

theorem current_cnf_maxsat_raw_payload {N : Nat} (names : Fin N → String)
    (lookup : Nat → Option (Fin N)) (row : List Int)
    (available : CnfMaxSatRawAvailable lookup row) :
    List.ofFn (fun i => (cnfMaxSatRawFlags row i,
      names (cnfMaxSatRawInputs lookup row available i))) =
      row.map (fun literal => (decide (literal < 0),
        ((lookup literal.natAbs).map names).getD "")) := by
  have he : (fun i : Fin row.length => (cnfMaxSatRawFlags row i,
      names (cnfMaxSatRawInputs lookup row available i))) =
      (fun i => (decide (row.get i < 0),((lookup (row.get i).natAbs).map names).getD "")) := by
    funext i
    rw [current_cnf_maxsat_raw_input_lookup lookup row available i]
    rfl
  rw [he]
  change List.ofFn ((fun literal : Int => (decide (literal < 0),
    ((lookup literal.natAbs).map names).getD "")) ∘ row.get) = _
  rw [←List.map_ofFn,List.ofFn_get]

theorem current_cnf_maxsat_raw_population_positive {N : Nat} (names : Fin N → String)
    (lookup : Nat → Option (Fin N)) (row : List Int)
    (available : CnfMaxSatRawAvailable lookup row) (x : String → Bool) :
    0 < population row.length (fun i => Bool.xor
      (x (names (cnfMaxSatRawInputs lookup row available i))) (cnfMaxSatRawFlags row i)) ↔
      cnfSignedTruth row (cnfMaxSatRawIndexValues names lookup x) = true := by
  rw [population_positive_iff,manuscript_eq17_disjunction_iff_exists_true]
  have he : ∀ i : Fin row.length,
      cnfMaxSatRawIndexValues names lookup x (row.get i).natAbs =
        x (names (cnfMaxSatRawInputs lookup row available i)) := by
    intro i
    unfold cnfMaxSatRawIndexValues
    rw [current_cnf_maxsat_raw_input_lookup lookup row available i]
    rfl
  simp only [cnfSignedTruth,List.any_eq_true]
  constructor
  · rintro ⟨i,hi⟩
    refine ⟨row.get i,List.get_mem row i,?_⟩
    rw [he i]
    exact hi
  · rintro ⟨literal,member,hi⟩
    obtain ⟨i,rfl⟩ := List.mem_iff_get.mp member
    refine ⟨i,?_⟩
    rw [he i] at hi
    exact hi

theorem current_cnf_maxsat_raw_packet_cost {N : Nat} (names : Fin N → String)
    (lookup : Nat → Option (Fin N)) (row : List Int × Int)
    (available : CnfMaxSatRawAvailable lookup row.1)
    (aux : Fin (cnfSourceAuxWidth row.1.length) → Fin N) (x : String → Bool) :
    cnfMaxSatPreparedUnitCost names (cnfMaxSatRawPacket names lookup row available aux) x =
      if cnfSignedTruth row.1 (cnfMaxSatRawIndexValues names lookup x) then 0 else 1 := by
  have hp := current_cnf_maxsat_raw_population_positive names lookup row.1 available x
  change (if population row.1.length (fun i => Bool.xor
    (x (names (cnfMaxSatRawInputs lookup row.1 available i))) (cnfMaxSatRawFlags row.1 i)) = 0
      then 1 else 0) = _
  cases ht : cnfSignedTruth row.1 (cnfMaxSatRawIndexValues names lookup x) with
  | false =>
    have hz : population row.1.length (fun i => Bool.xor
      (x (names (cnfMaxSatRawInputs lookup row.1 available i))) (cnfMaxSatRawFlags row.1 i)) = 0 := by
      simp only [ht,Bool.false_eq_true,iff_false] at hp
      omega
    simp [hz]
  | true =>
    have hn := hp.mpr ht
    have hz : population row.1.length (fun i => Bool.xor
      (x (names (cnfMaxSatRawInputs lookup row.1 available i))) (cnfMaxSatRawFlags row.1 i)) ≠ 0 := by omega
    simp [hz]

theorem current_cnf_maxsat_raw_packet_keys {N : Nat} (names : Fin N → String)
    (lookup : Nat → Option (Fin N)) (row : List Int × Int)
    (available : CnfMaxSatRawAvailable lookup row.1)
    (aux : Fin (cnfSourceAuxWidth row.1.length) → Fin N) :
    cnfMaxSatPreparedKeys names (cnfMaxSatRawPacket names lookup row available aux) := by
  exact current_cnf_maxsat_dictionary_prepared_keys names _ _ _ _ _

theorem current_cnf_maxsat_raw_rows_cost {N : Nat} (names : Fin N → String)
    (lookup : Nat → Option (Fin N)) (rows : List (List Int × Int))
    (available : ∀ row ∈ rows,CnfMaxSatRawAvailable lookup row.1)
    (aux : (i : Fin rows.length) → Fin (cnfSourceAuxWidth (rows.get i).1.length) → Fin N)
    (x : String → Bool) :
    cnfMaxSatPreparedCost names (cnfMaxSatRawPreparedRows names lookup rows available aux) x =
      cnfWeightedViolationCost rows (cnfMaxSatRawIndexValues names lookup x) := by
  unfold cnfMaxSatPreparedCost cnfMaxSatRawPreparedRows cnfWeightedViolationCost
  rw [List.map_ofFn]
  simp only [Function.comp_def]
  simp_rw [current_cnf_maxsat_raw_packet_cost]
  change (List.ofFn ((fun entry : List Int × Int => entry.2 *
    if cnfSignedTruth entry.1 (cnfMaxSatRawIndexValues names lookup x) then 0 else 1) ∘ rows.get)).sum = _
  rw [←List.map_ofFn,List.ofFn_get]

theorem current_cnf_maxsat_raw_rows_keys {N : Nat} (names : Fin N → String)
    (lookup : Nat → Option (Fin N)) (rows : List (List Int × Int))
    (available : ∀ row ∈ rows,CnfMaxSatRawAvailable lookup row.1)
    (aux : (i : Fin rows.length) → Fin (cnfSourceAuxWidth (rows.get i).1.length) → Fin N) :
    ∀ row ∈ cnfMaxSatRawPreparedRows names lookup rows available aux,cnfMaxSatPreparedKeys names row := by
  intro row member
  obtain ⟨i,rfl⟩ := List.mem_ofFn.mp member
  exact current_cnf_maxsat_raw_packet_keys _ _ _ _ _

theorem current_cnf_maxsat_raw_rows_nonnegative {N : Nat} (names : Fin N → String)
    (lookup : Nat → Option (Fin N)) (rows : List (List Int × Int))
    (available : ∀ row ∈ rows,CnfMaxSatRawAvailable lookup row.1)
    (aux : (i : Fin rows.length) → Fin (cnfSourceAuxWidth (rows.get i).1.length) → Fin N)
    (weights : ∀ row ∈ rows,0 ≤ row.2) :
    ∀ row ∈ cnfMaxSatRawPreparedRows names lookup rows available aux,0 ≤ row.2.2.2.2.1 := by
  intro row member
  obtain ⟨i,rfl⟩ := List.mem_ofFn.mp member
  exact weights _ (List.get_mem rows i)

theorem current_cnf_maxsat_validated_normalized_ready {N : Nat}
    (lookup : Nat → Option (Fin N)) (rows : List (List Int × Int))
    (accepted : cnfMaxSatRawValidate lookup rows = some rows) :
    (∀ row ∈ cnfMaxSatNormalizeWeighted rows,0 ≤ row.2) ∧
      (∀ row ∈ cnfMaxSatNormalizeWeighted rows,CnfMaxSatRawAvailable lookup row.1) := by
  have hr := (current_cnf_maxsat_raw_validation lookup rows rows).mp accepted
  exact ⟨current_cnf_maxsat_normalize_nonnegative_weights rows (fun row hm => (hr.2 row hm).1),
    current_cnf_maxsat_normalized_available lookup rows (fun row hm => (hr.2 row hm).2)⟩

theorem current_cnf_maxsat_normalized_packet_cost {N : Nat} (names : Fin N → String)
    (lookup : Nat → Option (Fin N)) (rows : List (List Int × Int))
    (available : ∀ row ∈ cnfMaxSatNormalizeWeighted rows,CnfMaxSatRawAvailable lookup row.1)
    (aux : (i : Fin (cnfMaxSatNormalizeWeighted rows).length) →
      Fin (cnfSourceAuxWidth ((cnfMaxSatNormalizeWeighted rows).get i).1.length) → Fin N)
    (x : String → Bool) :
    cnfMaxSatPreparedCost names
      (cnfMaxSatRawPreparedRows names lookup (cnfMaxSatNormalizeWeighted rows) available aux) x =
      cnfWeightedViolationCost rows (cnfMaxSatRawIndexValues names lookup x) := by
  rw [current_cnf_maxsat_raw_rows_cost,current_cnf_maxsat_normalize_exact_cost]

theorem current_cnf_maxsat_raw_caller_lower_bound {N : Nat} (names : Fin N ↪o String)
    (lookup : Nat → Option (Fin N)) (rows : List (List Int × Int))
    (accepted : cnfMaxSatRawValidate lookup rows = some rows)
    (aux : (i : Fin (cnfMaxSatNormalizeWeighted rows).length) →
      Fin (cnfSourceAuxWidth ((cnfMaxSatNormalizeWeighted rows).get i).1.length) → Fin N)
    (initial : PesNamedSparseState String) (x : String → Bool) :
    pesNamedFiniteEnergy names initial x +
      cnfWeightedViolationCost rows (cnfMaxSatRawIndexValues names lookup x) ≤
        pesNamedFiniteEnergy names (cnfMaxSatPreparedRun names
          (cnfMaxSatRawPreparedRows names lookup (cnfMaxSatNormalizeWeighted rows)
            (current_cnf_maxsat_validated_normalized_ready lookup rows accepted).2 aux) initial) x := by
  have ready := current_cnf_maxsat_validated_normalized_ready lookup rows accepted
  have bound := current_cnf_maxsat_prepared_run_lower_bound names _ initial
    (current_cnf_maxsat_raw_rows_keys names lookup _ ready.2 aux)
    (current_cnf_maxsat_raw_rows_nonnegative names lookup _ ready.2 aux ready.1) x
  rw [current_cnf_maxsat_normalized_packet_cost] at bound
  exact bound

end CryptoQUBO
