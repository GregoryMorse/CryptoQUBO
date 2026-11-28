module
public import CryptoQUBO.CurrentMaxSatRawPackets
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
noncomputable section
namespace CryptoQUBO

/-- A normalized source row retains its weight, signs, aliases and repetitions. -/
def CnfMaxSatFreshRow := Σ n : Nat, Assignment n × (Fin n → String) × Int

def cnfMaxSatFreshCandidates (counter : Int) (n : Nat)
    (j : Fin (cnfSourceAuxWidth n)) : String := pesCallerAuxName counter j.val

def cnfMaxSatFreshAux (cursor : List String × Int) (row : CnfMaxSatFreshRow) :
    Fin (cnfSourceAuxWidth row.1) → String :=
  pesFreshAuxLabels cursor.1 (cnfMaxSatFreshCandidates cursor.2 row.1)

/-- The actual used-name and counter updates; short rows have zero width. -/
def cnfMaxSatFreshNext (cursor : List String × Int) (row : CnfMaxSatFreshRow) :
    List String × Int :=
  (cursor.1 ++ List.ofFn (cnfMaxSatFreshAux cursor row),
    cursor.2 + (cnfSourceAuxWidth row.1 : Int))

def cnfMaxSatFreshAllocated (cursor : List String × Int) :
    List CnfMaxSatFreshRow → List ((List String × Int) × CnfMaxSatFreshRow)
  | [] => []
  | row :: rest => (cursor,row) :: cnfMaxSatFreshAllocated (cnfMaxSatFreshNext cursor row) rest

def cnfMaxSatFreshTerminal (cursor : List String × Int) :
    List CnfMaxSatFreshRow → List String × Int
  | [] => cursor
  | row :: rest => cnfMaxSatFreshTerminal (cnfMaxSatFreshNext cursor row) rest

/-- Evaluate each fresh block's exact MaxSAT count metadata in source order. -/
def cnfMaxSatFreshWitness (cursor : List String × Int) :
    List CnfMaxSatFreshRow → (String → Bool) → (String → Bool)
  | [], original => original
  | row :: rest, original =>
      cnfMaxSatFreshWitness (cnfMaxSatFreshNext cursor row) rest
        (cnfMaxSatLongReconstruction cursor.1 (cnfMaxSatFreshCandidates cursor.2 row.1)
          row.2.1 row.2.2.1 original)

/-- Literal returned count-tag records, including `if 1 in covers: add(0)`. -/
def cnfMaxSatFreshMetadata (cursor : List String × Int) :
    List CnfMaxSatFreshRow → List (String × PesCallerCountMetadata)
  | [] => []
  | row :: rest =>
      List.ofFn (fun j => (cnfMaxSatFreshAux cursor row j,
        (⟨List.ofFn (fun i => (row.2.1 i,row.2.2.1 i)),1,
          cnfMaxSatExactCover row.1 j⟩ : PesCallerCountMetadata))) ++
      cnfMaxSatFreshMetadata (cnfMaxSatFreshNext cursor row) rest

theorem current_cnf_maxsat_fresh_short_step (cursor : List String × Int)
    (row : CnfMaxSatFreshRow) (short : row.1 < 2) (original : String → Bool) :
    cnfMaxSatFreshNext cursor row = cursor ∧
      cnfMaxSatLongReconstruction cursor.1 (cnfMaxSatFreshCandidates cursor.2 row.1)
        row.2.1 row.2.2.1 original = original := by
  rcases row with ⟨n,flags,wires,weight⟩
  change n < 2 at short
  have hn : n = 0 ∨ n = 1 := by omega
  constructor
  · rcases hn with rfl | rfl <;>
      simp [cnfMaxSatFreshNext,cnfMaxSatFreshAux,cnfSourceAuxWidth]
  · funext name
    unfold cnfMaxSatLongReconstruction pesFreshNamedExtend
    split
    · rename_i found
      obtain ⟨j,_⟩ := found
      have width : cnfSourceAuxWidth n = 0 := by
        rcases hn with rfl | rfl <;> simp [cnfSourceAuxWidth]
      have bound := j.isLt
      change j.val < cnfSourceAuxWidth n at bound
      omega
    · rfl

theorem current_cnf_maxsat_fresh_counter (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) :
    (cnfMaxSatFreshTerminal cursor rows).2 = cursor.2 +
      (rows.map (fun row => (cnfSourceAuxWidth row.1 : Int))).sum := by
  induction rows generalizing cursor with
  | nil => simp [cnfMaxSatFreshTerminal]
  | cons row rest ih =>
    simp only [cnfMaxSatFreshTerminal,List.map_cons,List.sum_cons]
    rw [ih]
    simp [cnfMaxSatFreshNext,Int.add_assoc]

theorem current_cnf_maxsat_fresh_used_mono (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) (name : String) (member : name ∈ cursor.1) :
    name ∈ (cnfMaxSatFreshTerminal cursor rows).1 := by
  induction rows generalizing cursor with
  | nil => exact member
  | cons row rest ih =>
    exact ih (cnfMaxSatFreshNext cursor row) (List.mem_append.mpr (Or.inl member))

theorem current_cnf_maxsat_fresh_recorded_rows (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) :
    (cnfMaxSatFreshAllocated cursor rows).map Prod.snd = rows := by
  induction rows generalizing cursor with
  | nil => rfl
  | cons row rest ih => simp [cnfMaxSatFreshAllocated,ih]

theorem current_cnf_maxsat_fresh_witness_frame (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) (original : String → Bool)
    (name : String) (member : name ∈ cursor.1) :
    cnfMaxSatFreshWitness cursor rows original name = original name := by
  induction rows generalizing cursor original with
  | nil => rfl
  | cons row rest ih =>
    simp only [cnfMaxSatFreshWitness]
    rw [ih (cnfMaxSatFreshNext cursor row) _ (List.mem_append.mpr (Or.inl member))]
    exact current_cnf_maxsat_long_reconstruction_frame _ _ _ _ _ _ member

theorem current_cnf_maxsat_fresh_witness_aux (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) (original : String → Bool)
    (inputs : ∀ row ∈ rows, ∀ i, row.2.2.1 i ∈ cursor.1)
    (entry : (List String × Int) × CnfMaxSatFreshRow)
    (member : entry ∈ cnfMaxSatFreshAllocated cursor rows)
    (j : Fin (cnfSourceAuxWidth entry.2.1)) :
    cnfMaxSatFreshWitness cursor rows original (cnfMaxSatFreshAux entry.1 entry.2 j) =
      cnfProducerSelection entry.2.1 (max 1 (population entry.2.1
        (fun i => Bool.xor (original (entry.2.2.2.1 i)) (entry.2.2.1 i)))) j := by
  induction rows generalizing cursor original with
  | nil => simp [cnfMaxSatFreshAllocated] at member
  | cons row rest ih =>
    change entry ∈ (cursor,row) :: cnfMaxSatFreshAllocated (cnfMaxSatFreshNext cursor row) rest at member
    rcases List.mem_cons.mp member with same | tail
    · subst entry
      simp only [cnfMaxSatFreshWitness]
      rw [current_cnf_maxsat_fresh_witness_frame (cnfMaxSatFreshNext cursor row) rest _
        (cnfMaxSatFreshAux cursor row j) (List.mem_append.mpr (Or.inr (List.mem_ofFn.mpr ⟨j,rfl⟩)))]
      exact current_cnf_maxsat_long_reconstruction_aux _ _ _ _ _ j
    · have reserve : ∀ r ∈ rest, ∀ i, r.2.2.1 i ∈ (cnfMaxSatFreshNext cursor row).1 := by
        intro r hr i
        exact List.mem_append.mpr (Or.inl (inputs r (List.mem_cons_of_mem _ hr) i))
      have inrest : entry.2 ∈ rest := by
        rw [←current_cnf_maxsat_fresh_recorded_rows (cnfMaxSatFreshNext cursor row) rest]
        exact List.mem_map.mpr ⟨entry,tail,rfl⟩
      have frame : ∀ i,
          cnfMaxSatLongReconstruction cursor.1 (cnfMaxSatFreshCandidates cursor.2 row.1)
            row.2.1 row.2.2.1 original (entry.2.2.2.1 i) = original (entry.2.2.2.1 i) := by
        intro i
        exact current_cnf_maxsat_long_reconstruction_frame _ _ _ _ _ _
          (inputs entry.2 (List.mem_cons_of_mem _ inrest) i)
      have h := ih (cnfMaxSatFreshNext cursor row)
        (cnfMaxSatLongReconstruction cursor.1 (cnfMaxSatFreshCandidates cursor.2 row.1)
          row.2.1 row.2.2.1 original) reserve tail
      simpa only [cnfMaxSatFreshWitness,frame] using h

theorem current_cnf_maxsat_fresh_metadata_origin (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) (value : String × PesCallerCountMetadata)
    (member : value ∈ cnfMaxSatFreshMetadata cursor rows) :
    ∃ entry ∈ cnfMaxSatFreshAllocated cursor rows,
      ∃ j : Fin (cnfSourceAuxWidth entry.2.1), value =
        (cnfMaxSatFreshAux entry.1 entry.2 j,
          ⟨List.ofFn (fun i => (entry.2.2.1 i,entry.2.2.2.1 i)),1,
            cnfMaxSatExactCover entry.2.1 j⟩) := by
  induction rows generalizing cursor with
  | nil => simp [cnfMaxSatFreshMetadata] at member
  | cons row rest ih =>
    rcases List.mem_append.mp member with head | tail
    · obtain ⟨j,rfl⟩ := List.mem_ofFn.mp head
      exact ⟨(cursor,row),List.mem_cons_self, j,rfl⟩
    · obtain ⟨entry,he,j,hv⟩ := ih (cnfMaxSatFreshNext cursor row) tail
      exact ⟨entry,List.mem_cons_of_mem _ he,j,hv⟩

theorem current_cnf_maxsat_fresh_metadata_avoids (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) (value : String × PesCallerCountMetadata)
    (member : value ∈ cnfMaxSatFreshMetadata cursor rows) : value.1 ∉ cursor.1 := by
  induction rows generalizing cursor with
  | nil => simp [cnfMaxSatFreshMetadata] at member
  | cons row rest ih =>
    rcases List.mem_append.mp member with head | tail
    · obtain ⟨j,rfl⟩ := List.mem_ofFn.mp head
      exact current_pes_fresh_aux_disjoint _ _ j
    · intro used
      exact ih (cnfMaxSatFreshNext cursor row) tail (List.mem_append.mpr (Or.inl used))

theorem current_cnf_maxsat_fresh_metadata_distinct (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) :
    ((cnfMaxSatFreshMetadata cursor rows).map Prod.fst).Nodup := by
  induction rows generalizing cursor with
  | nil => simp [cnfMaxSatFreshMetadata]
  | cons row rest ih =>
    simp only [cnfMaxSatFreshMetadata,List.map_append,List.map_ofFn,Function.comp_def]
    rw [List.nodup_append]
    refine ⟨List.nodup_ofFn_ofInjective (current_pes_fresh_aux_injective _ _),ih _,?_⟩
    intro name hn other ho same
    obtain ⟨j,rfl⟩ := List.mem_ofFn.mp hn
    obtain ⟨value,hv,he⟩ := List.mem_map.mp ho
    have avoid := current_cnf_maxsat_fresh_metadata_avoids (cnfMaxSatFreshNext cursor row) rest value hv
    apply avoid
    rw [he,←same]
    exact List.mem_append.mpr (Or.inr (List.mem_ofFn.mpr ⟨j,rfl⟩))

/-- ONE assignment satisfies EVERY actual returned count tag, even on false rows. -/
theorem current_cnf_maxsat_fresh_metadata_witness (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) (original : String → Bool)
    (inputs : ∀ row ∈ rows, ∀ i, row.2.2.1 i ∈ cursor.1)
    (value : String × PesCallerCountMetadata)
    (member : value ∈ cnfMaxSatFreshMetadata cursor rows) :
    value.2.tag = 1 ∧
      cnfMaxSatFreshWitness cursor rows original value.1 =
        pesCallerCountReconstruct value.2 (cnfMaxSatFreshWitness cursor rows original) := by
  obtain ⟨entry,he,j,rfl⟩ := current_cnf_maxsat_fresh_metadata_origin cursor rows value member
  refine ⟨rfl,?_⟩
  rw [current_cnf_maxsat_fresh_witness_aux cursor rows original inputs entry he j,
    current_cnf_maxsat_exact_metadata_selection]
  have inrows : entry.2 ∈ rows := by
    rw [←current_cnf_maxsat_fresh_recorded_rows cursor rows]
    exact List.mem_map.mpr ⟨entry,he,rfl⟩
  have frame : ∀ i, cnfMaxSatFreshWitness cursor rows original (entry.2.2.2.1 i) =
      original (entry.2.2.2.1 i) := by
    intro i
    exact current_cnf_maxsat_fresh_witness_frame cursor rows original _ (inputs entry.2 inrows i)
  simp only [frame]

theorem current_cnf_maxsat_fresh_prepared_row_attains {N : Nat} (names : Fin N → String)
    (cursor : List String × Int) (rows : List CnfMaxSatFreshRow) (original : String → Bool)
    (reserved : ∀ row ∈ rows, ∀ i, row.2.2.1 i ∈ cursor.1)
    (entry : (List String × Int) × CnfMaxSatFreshRow)
    (member : entry ∈ cnfMaxSatFreshAllocated cursor rows)
    (inputs : Fin entry.2.1 → Fin N) (aux : Fin (cnfSourceAuxWidth entry.2.1) → Fin N)
    (input_names : ∀ i, names (inputs i) = entry.2.2.2.1 i)
    (aux_names : ∀ j, names (aux j) = cnfMaxSatFreshAux entry.1 entry.2 j) :
    cnfMaxSatPreparedEnergy names
      (cnfMaxSatDictionaryPreparedRow names entry.2.1 entry.2.2.1 inputs aux entry.2.2.2.2)
      (cnfMaxSatFreshWitness cursor rows original) =
    cnfMaxSatPreparedUnitCost names
      (cnfMaxSatDictionaryPreparedRow names entry.2.1 entry.2.2.1 inputs aux entry.2.2.2.2) original := by
  have inrows : entry.2 ∈ rows := by
    rw [←current_cnf_maxsat_fresh_recorded_rows cursor rows]
    exact List.mem_map.mpr ⟨entry,member,rfl⟩
  apply current_cnf_maxsat_prepared_row_attains
  · change ∀ i : Fin entry.2.1,
      cnfMaxSatFreshWitness cursor rows original (names (inputs i)) = original (names (inputs i))
    intro i
    rw [input_names i]
    exact current_cnf_maxsat_fresh_witness_frame cursor rows original _ (reserved entry.2 inrows i)
  · change 2 ≤ entry.2.1 → ∀ j : Fin (cnfSourceAuxWidth entry.2.1),
      cnfMaxSatFreshWitness cursor rows original (names (aux j)) =
        cnfProducerSelection entry.2.1 (max 1 (population entry.2.1
          (fun i => Bool.xor (original (names (inputs i))) (entry.2.2.1 i)))) j
    intro _ j
    simp only [input_names,aux_names]
    exact current_cnf_maxsat_fresh_witness_aux cursor rows original reserved entry member j

end CryptoQUBO
