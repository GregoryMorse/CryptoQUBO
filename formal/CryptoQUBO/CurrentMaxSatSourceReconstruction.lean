module
public import CryptoQUBO.CurrentMaxSatFreshReconstruction
public import CryptoQUBO.CurrentPesOrderedReconstruction
public import CryptoQUBO.IndexedFamily
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
noncomputable section
namespace CryptoQUBO

/-- The finite post-validation primary dictionary view. Actual dictionary keys
are unique; labels may alias and index zero remains a real variable. -/
def cnfMaxSatPrimaryLookup : List (Nat × String) → Nat → Option String
  | [],_ => none
  | entry::rest,index => if index=entry.1 then some entry.2 else cnfMaxSatPrimaryLookup rest index

theorem current_cnf_maxsat_primary_lookup_values (primary : List (Nat × String))
    (index : Nat) (name : String) (found : cnfMaxSatPrimaryLookup primary index=some name) :
    name ∈ primary.map Prod.snd := by
  induction primary with
  | nil => simp [cnfMaxSatPrimaryLookup] at found
  | cons entry rest ih =>
    by_cases h : index=entry.1
    · simp [cnfMaxSatPrimaryLookup,h] at found
      simp [←found]
    · exact List.mem_cons_of_mem _ (ih (by simpa [cnfMaxSatPrimaryLookup,h] using found))

/-- The actual initial used-name set contains every primary value. A list is
used as its finite membership view; repeats do not change membership. -/
def cnfMaxSatSourceCursor (primary reserved : List String) (counter : Int) : List String × Int :=
  (reserved++primary,counter)

def CnfMaxSatSourceInputs (primary : List String) (rows : List CnfMaxSatFreshRow) : Prop :=
  ∀ row ∈ rows,∀ i,row.2.2.1 i ∈ primary

theorem current_cnf_maxsat_source_reserved (primary reserved : List String) (counter : Int)
    (rows : List CnfMaxSatFreshRow) (ready : CnfMaxSatSourceInputs primary rows) :
    ∀ row ∈ rows,∀ i,row.2.2.1 i ∈ (cnfMaxSatSourceCursor primary reserved counter).1 := by
  intro row hr i
  exact List.mem_append_right _ (ready row hr i)

/-- Actual ordered submap writes; the already proved global key distinctness
ensures insertion order is exactly the returned metadata list. -/
def cnfMaxSatCountInsert (entries : List (String × PesCallerCountMetadata))
    (initial : String → Option (Sum Unit PesCallerCountMetadata)) :
    String → Option (Sum Unit PesCallerCountMetadata) :=
  entries.foldl (fun values entry => Function.update values entry.1 (some (.inr entry.2))) initial

theorem current_cnf_maxsat_count_insert_frame (entries : List (String × PesCallerCountMetadata))
    (initial : String → Option (Sum Unit PesCallerCountMetadata)) (name : String)
    (absent : name ∉ entries.map Prod.fst) :
    cnfMaxSatCountInsert entries initial name=initial name := by
  induction entries generalizing initial with
  | nil => rfl
  | cons entry rest ih =>
    have hn : name≠entry.1 := by intro h;exact absent (by simp [h])
    have hr : name∉rest.map Prod.fst := by intro h;exact absent (by simp [h])
    change cnfMaxSatCountInsert rest (Function.update initial entry.1 (some (.inr entry.2))) name=_
    rw [ih _ hr]
    simp [hn]

theorem current_cnf_maxsat_count_insert_lookup (entries : List (String × PesCallerCountMetadata))
    (initial : String → Option (Sum Unit PesCallerCountMetadata))
    (distinct : (entries.map Prod.fst).Nodup) (entry : String × PesCallerCountMetadata)
    (member : entry∈entries) :
    cnfMaxSatCountInsert entries initial entry.1=some (.inr entry.2) := by
  induction entries generalizing initial with
  | nil => simp at member
  | cons first rest ih =>
    have hd := List.nodup_cons.mp distinct
    change cnfMaxSatCountInsert rest (Function.update initial first.1 (some (.inr first.2))) entry.1=_
    rcases List.mem_cons.mp member with rfl | tail
    · rw [current_cnf_maxsat_count_insert_frame rest _ entry.1 hd.1]
      simp
    · exact ih _ hd.2 tail

theorem current_cnf_maxsat_source_metadata_inputs (primary : List String)
    (cursor : List String × Int) (rows : List CnfMaxSatFreshRow)
    (ready : CnfMaxSatSourceInputs primary rows) (entry : String × PesCallerCountMetadata)
    (member : entry∈cnfMaxSatFreshMetadata cursor rows) :
    ∀ literal∈entry.2.literals,literal.2∈primary := by
  obtain ⟨record,hr,j,rfl⟩ := current_cnf_maxsat_fresh_metadata_origin cursor rows entry member
  have inrows : record.2∈rows := by
    rw [←current_cnf_maxsat_fresh_recorded_rows cursor rows]
    exact List.mem_map.mpr ⟨record,hr,rfl⟩
  intro literal hl
  obtain ⟨i,rfl⟩ := List.mem_ofFn.mp hl
  exact ready record.2 inrows i

/-- Exact Python result domain: primary copies first, then the count-tag loop.
It is a partial dictionary; keys outside those two lists remain absent. -/
def cnfMaxSatSourceReconstruct (primary : List String) (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) (assignment : String → Bool) :
    Option (String → Option Bool) :=
  pesAvailableCountRun (cnfMaxSatCountInsert (cnfMaxSatFreshMetadata cursor rows) (fun _=>none))
    ((cnfMaxSatFreshMetadata cursor rows).map Prod.fst)
    (pesReconstructedWrites primary assignment (fun _=>none))

theorem current_cnf_maxsat_source_reconstruction_run (primary reserved : List String) (counter : Int)
    (rows : List CnfMaxSatFreshRow) (ready : CnfMaxSatSourceInputs primary rows)
    (assignment : String → Bool) :
    cnfMaxSatSourceReconstruct primary (cnfMaxSatSourceCursor primary reserved counter) rows assignment =
      some (pesReconstructedWrites
        ((cnfMaxSatFreshMetadata (cnfMaxSatSourceCursor primary reserved counter) rows).map Prod.fst)
        (cnfMaxSatFreshWitness (cnfMaxSatSourceCursor primary reserved counter) rows assignment)
        (pesReconstructedWrites primary assignment (fun _=>none))) := by
  let cursor := cnfMaxSatSourceCursor primary reserved counter
  let witness := cnfMaxSatFreshWitness cursor rows assignment
  have inputs := current_cnf_maxsat_source_reserved primary reserved counter rows ready
  apply current_pes_available_run_exact _ _ primary witness witness
  · intro name hn
    rw [current_pes_reconstructed_writes_lookup,ite_eq_left hn]
    congr 1
    exact (current_cnf_maxsat_fresh_witness_frame cursor rows assignment name
      (List.mem_append_right _ hn)).symm
  · intro name hn hp
    obtain ⟨entry,he,rfl⟩ := List.mem_map.mp hn
    exact current_cnf_maxsat_fresh_metadata_avoids cursor rows entry he (List.mem_append_right _ hp)
  · intro name hn
    obtain ⟨entry,he,rfl⟩ := List.mem_map.mp hn
    have hm := current_cnf_maxsat_fresh_metadata_witness cursor rows assignment inputs entry he
    exact ⟨entry.2,current_cnf_maxsat_count_insert_lookup _ _
      (current_cnf_maxsat_fresh_metadata_distinct cursor rows) entry he,hm.1,
      current_cnf_maxsat_source_metadata_inputs primary cursor rows ready entry he,hm.2.symm⟩

theorem current_cnf_maxsat_source_reconstruction_domain (primary reserved : List String) (counter : Int)
    (rows : List CnfMaxSatFreshRow) (ready : CnfMaxSatSourceInputs primary rows)
    (assignment : String → Bool) :
    ∃ result,cnfMaxSatSourceReconstruct primary (cnfMaxSatSourceCursor primary reserved counter) rows assignment=some result ∧
      ∀ name,result name =
        if name∈primary++((cnfMaxSatFreshMetadata (cnfMaxSatSourceCursor primary reserved counter) rows).map Prod.fst)
        then some (cnfMaxSatFreshWitness (cnfMaxSatSourceCursor primary reserved counter) rows assignment name)
        else none := by
  refine ⟨_,current_cnf_maxsat_source_reconstruction_run primary reserved counter rows ready assignment,?_⟩
  intro name
  rw [current_pes_reconstructed_writes_lookup,current_pes_reconstructed_writes_lookup]
  by_cases hm : name∈(cnfMaxSatFreshMetadata (cnfMaxSatSourceCursor primary reserved counter) rows).map Prod.fst
  · simp [hm]
  · by_cases hp : name∈primary
    · have frame := current_cnf_maxsat_fresh_witness_frame
        (cnfMaxSatSourceCursor primary reserved counter) rows assignment name
        (List.mem_append_right reserved hp)
      simp [hm,hp,frame]
    · simp [hm,hp]

theorem current_cnf_maxsat_source_recorded_metadata (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) (record : (List String × Int) × CnfMaxSatFreshRow)
    (member : record∈cnfMaxSatFreshAllocated cursor rows)
    (j : Fin (cnfSourceAuxWidth record.2.1)) :
    (cnfMaxSatFreshAux record.1 record.2 j,
      (⟨List.ofFn (fun i => (record.2.2.1 i,record.2.2.2.1 i)),1,
        cnfMaxSatExactCover record.2.1 j⟩ : PesCallerCountMetadata)) ∈
      cnfMaxSatFreshMetadata cursor rows := by
  induction rows generalizing cursor with
  | nil => simp [cnfMaxSatFreshAllocated] at member
  | cons row rest ih =>
    rcases List.mem_cons.mp member with rfl | tail
    · exact List.mem_append_left _ (List.mem_ofFn.mpr ⟨j,rfl⟩)
    · exact List.mem_append_right _ (ih (cnfMaxSatFreshNext cursor row) tail)

/-- A finite sorted physical inventory is DERIVED from actual primary names
and returned metadata keys; reserved but unused names need no physical slot. -/
def cnfMaxSatSourceInventory (primary : List String) (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) : Finset String :=
  (primary++((cnfMaxSatFreshMetadata cursor rows).map Prod.fst)).toFinset

def cnfMaxSatSourceNames (primary : List String) (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) : Fin (cnfMaxSatSourceInventory primary cursor rows).card ↪o String :=
  pesSortedPhysicalNames (cnfMaxSatSourceInventory primary cursor rows)

theorem current_cnf_maxsat_source_inventory_bounds (primary : List String) (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) (ready : CnfMaxSatSourceInputs primary rows)
    (record : (List String × Int) × CnfMaxSatFreshRow)
    (member : record∈cnfMaxSatFreshAllocated cursor rows) :
    (∀ i,record.2.2.2.1 i∈cnfMaxSatSourceInventory primary cursor rows) ∧
    (∀ j,cnfMaxSatFreshAux record.1 record.2 j∈cnfMaxSatSourceInventory primary cursor rows) := by
  have inrows : record.2∈rows := by
    rw [←current_cnf_maxsat_fresh_recorded_rows cursor rows]
    exact List.mem_map.mpr ⟨record,member,rfl⟩
  constructor
  · intro i
    exact List.mem_toFinset.mpr (List.mem_append_left _ (ready record.2 inrows i))
  · intro j
    exact List.mem_toFinset.mpr (List.mem_append_right _ (List.mem_map.mpr
      ⟨_,current_cnf_maxsat_source_recorded_metadata cursor rows record member j,rfl⟩))

def cnfMaxSatSourceInputIndex (primary : List String) (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) (ready : CnfMaxSatSourceInputs primary rows)
    (record : (List String × Int) × CnfMaxSatFreshRow)
    (member : record∈cnfMaxSatFreshAllocated cursor rows) (i : Fin record.2.1) :
    Fin (cnfMaxSatSourceInventory primary cursor rows).card :=
  pesPhysicalNameIndex _ (record.2.2.2.1 i)
    ((current_cnf_maxsat_source_inventory_bounds primary cursor rows ready record member).1 i)

def cnfMaxSatSourceAuxIndex (primary : List String) (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) (ready : CnfMaxSatSourceInputs primary rows)
    (record : (List String × Int) × CnfMaxSatFreshRow)
    (member : record∈cnfMaxSatFreshAllocated cursor rows) (j : Fin (cnfSourceAuxWidth record.2.1)) :
    Fin (cnfMaxSatSourceInventory primary cursor rows).card :=
  pesPhysicalNameIndex _ (cnfMaxSatFreshAux record.1 record.2 j)
    ((current_cnf_maxsat_source_inventory_bounds primary cursor rows ready record member).2 j)

theorem current_cnf_maxsat_source_input_index (primary : List String) (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) (ready : CnfMaxSatSourceInputs primary rows)
    (record : (List String × Int) × CnfMaxSatFreshRow)
    (member : record∈cnfMaxSatFreshAllocated cursor rows) (i : Fin record.2.1) :
    cnfMaxSatSourceNames primary cursor rows
      (cnfMaxSatSourceInputIndex primary cursor rows ready record member i)=record.2.2.2.1 i := by
  exact current_pes_physical_name_index _ _ _

theorem current_cnf_maxsat_source_aux_index (primary : List String) (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) (ready : CnfMaxSatSourceInputs primary rows)
    (record : (List String × Int) × CnfMaxSatFreshRow)
    (member : record∈cnfMaxSatFreshAllocated cursor rows) (j : Fin (cnfSourceAuxWidth record.2.1)) :
    cnfMaxSatSourceNames primary cursor rows
      (cnfMaxSatSourceAuxIndex primary cursor rows ready record member j)=cnfMaxSatFreshAux record.1 record.2 j := by
  exact current_pes_physical_name_index _ _ _

def cnfMaxSatSourcePacket (primary : List String) (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) (ready : CnfMaxSatSourceInputs primary rows)
    (record : (List String × Int) × CnfMaxSatFreshRow)
    (member : record∈cnfMaxSatFreshAllocated cursor rows) :
    CnfMaxSatPreparedClause (cnfMaxSatSourceInventory primary cursor rows).card :=
  cnfMaxSatDictionaryPreparedRow (cnfMaxSatSourceNames primary cursor rows) record.2.1 record.2.2.1
    (cnfMaxSatSourceInputIndex primary cursor rows ready record member)
    (cnfMaxSatSourceAuxIndex primary cursor rows ready record member) record.2.2.2.2

def cnfMaxSatSourcePackets (primary : List String) (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) (ready : CnfMaxSatSourceInputs primary rows) :
    List (CnfMaxSatPreparedClause (cnfMaxSatSourceInventory primary cursor rows).card) :=
  (cnfMaxSatFreshAllocated cursor rows).attach.map
    (fun record => cnfMaxSatSourcePacket primary cursor rows ready record.val record.property)

theorem current_cnf_maxsat_source_packet_keys (primary : List String) (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) (ready : CnfMaxSatSourceInputs primary rows) :
    ∀ packet∈cnfMaxSatSourcePackets primary cursor rows ready,
      cnfMaxSatPreparedKeys (cnfMaxSatSourceNames primary cursor rows) packet := by
  intro packet member
  obtain ⟨record,_,rfl⟩ := List.mem_map.mp member
  exact current_cnf_maxsat_dictionary_prepared_keys _ _ _ _ _ _

theorem current_cnf_maxsat_source_packet_weights (primary : List String) (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) (ready : CnfMaxSatSourceInputs primary rows)
    (weights : ∀ row∈rows,0≤row.2.2.2) :
    ∀ packet∈cnfMaxSatSourcePackets primary cursor rows ready,0≤packet.2.2.2.2.1 := by
  intro packet member
  obtain ⟨record,_,rfl⟩ := List.mem_map.mp member
  have inrows : record.val.2∈rows := by
    have member : record.val.2∈(cnfMaxSatFreshAllocated cursor rows).map Prod.snd :=
      List.mem_map.mpr ⟨record.val,record.property,rfl⟩
    simpa only [current_cnf_maxsat_fresh_recorded_rows] using member
  exact weights record.val.2 inrows

theorem current_cnf_maxsat_source_packet_cost_frame (primary : List String) (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) (ready : CnfMaxSatSourceInputs primary rows)
    (x y : String → Bool) (same : ∀ name∈primary,x name=y name) :
    cnfMaxSatPreparedCost (cnfMaxSatSourceNames primary cursor rows)
      (cnfMaxSatSourcePackets primary cursor rows ready) x =
    cnfMaxSatPreparedCost (cnfMaxSatSourceNames primary cursor rows)
      (cnfMaxSatSourcePackets primary cursor rows ready) y := by
  unfold cnfMaxSatPreparedCost
  apply congrArg List.sum
  apply List.map_congr_left
  intro packet member
  obtain ⟨record,_,rfl⟩ := List.mem_map.mp member
  have inrows : record.val.2∈rows := by
    have member : record.val.2∈(cnfMaxSatFreshAllocated cursor rows).map Prod.snd :=
      List.mem_map.mpr ⟨record.val,record.property,rfl⟩
    simpa only [current_cnf_maxsat_fresh_recorded_rows] using member
  change record.val.2.2.2.2 * (if population record.val.2.1
    (fun i => Bool.xor (x (cnfMaxSatSourceNames primary cursor rows
      (cnfMaxSatSourceInputIndex primary cursor rows ready record.val record.property i))) (record.val.2.2.1 i))=0 then 1 else 0) = _
  simp only [cnfMaxSatSourcePacket,cnfMaxSatDictionaryPreparedRow,cnfMaxSatPreparedUnitCost]
  simp_rw [current_cnf_maxsat_source_input_index]
  simp_rw [same _ (ready record.val.2 inrows _)]

/-- The complete empty/unary/long weighted row return,with all actual local
dictionary iteration keys derived and every coefficient AND offset retained. -/
def cnfMaxSatSourceStore (primary : List String) (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) (ready : CnfMaxSatSourceInputs primary rows) :
    PesNamedSparseState String :=
  cnfMaxSatPreparedRun (cnfMaxSatSourceNames primary cursor rows)
    (cnfMaxSatSourcePackets primary cursor rows ready) cnfMaxSatEmptyStore

theorem current_cnf_maxsat_source_store_attains (primary reserved : List String) (counter : Int)
    (rows : List CnfMaxSatFreshRow) (ready : CnfMaxSatSourceInputs primary rows)
    (assignment : String → Bool) :
    pesNamedFiniteEnergy (cnfMaxSatSourceNames primary (cnfMaxSatSourceCursor primary reserved counter) rows)
      (cnfMaxSatSourceStore primary (cnfMaxSatSourceCursor primary reserved counter) rows ready)
      (cnfMaxSatFreshWitness (cnfMaxSatSourceCursor primary reserved counter) rows assignment) =
    cnfMaxSatPreparedCost (cnfMaxSatSourceNames primary (cnfMaxSatSourceCursor primary reserved counter) rows)
      (cnfMaxSatSourcePackets primary (cnfMaxSatSourceCursor primary reserved counter) rows ready) assignment := by
  let cursor := cnfMaxSatSourceCursor primary reserved counter
  rw [cnfMaxSatSourceStore,current_cnf_maxsat_prepared_run_energy _ _ _
    (current_cnf_maxsat_source_packet_keys primary cursor rows ready)]
  have he : pesNamedFiniteEnergy (cnfMaxSatSourceNames primary cursor rows) cnfMaxSatEmptyStore
      (cnfMaxSatFreshWitness cursor rows assignment)=0 := by simp [pesNamedFiniteEnergy,cnfMaxSatEmptyStore]
  rw [he,zero_add]
  unfold cnfMaxSatPreparedCost
  apply congrArg List.sum
  apply List.map_congr_left
  intro packet member
  obtain ⟨record,_,rfl⟩ := List.mem_map.mp member
  have hr := current_cnf_maxsat_fresh_prepared_row_attains (cnfMaxSatSourceNames primary cursor rows)
    cursor rows assignment (current_cnf_maxsat_source_reserved primary reserved counter rows ready)
    record.val record.property
    (cnfMaxSatSourceInputIndex primary cursor rows ready record.val record.property)
    (cnfMaxSatSourceAuxIndex primary cursor rows ready record.val record.property)
    (current_cnf_maxsat_source_input_index primary cursor rows ready record.val record.property)
    (current_cnf_maxsat_source_aux_index primary cursor rows ready record.val record.property)
  exact congrArg (fun v => record.val.2.2.2.2*v) hr

theorem current_cnf_maxsat_source_store_lower_bound (primary : List String) (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) (ready : CnfMaxSatSourceInputs primary rows)
    (weights : ∀ row∈rows,0≤row.2.2.2) (assignment : String → Bool) :
    cnfMaxSatPreparedCost (cnfMaxSatSourceNames primary cursor rows)
      (cnfMaxSatSourcePackets primary cursor rows ready) assignment ≤
    pesNamedFiniteEnergy (cnfMaxSatSourceNames primary cursor rows)
      (cnfMaxSatSourceStore primary cursor rows ready) assignment := by
  have h := current_cnf_maxsat_prepared_run_lower_bound (cnfMaxSatSourceNames primary cursor rows)
    (cnfMaxSatSourcePackets primary cursor rows ready) cnfMaxSatEmptyStore
    (current_cnf_maxsat_source_packet_keys primary cursor rows ready)
    (current_cnf_maxsat_source_packet_weights primary cursor rows ready weights) assignment
  simpa only [cnfMaxSatSourceStore,pesNamedFiniteEnergy,cnfMaxSatEmptyStore,Option.getD_none,
    zero_mul,Finset.sum_const_zero,zero_add] using h

def cnfMaxSatSourceAssignment (primary : List String) (x auxiliary : String → Bool) : String → Bool :=
  fun name => if name∈primary then x name else auxiliary name

theorem current_cnf_maxsat_source_realizes_cost (primary reserved : List String) (counter : Int)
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
    have h := current_cnf_maxsat_source_store_lower_bound primary cursor rows ready weights
      (cnfMaxSatSourceAssignment primary x auxiliary)
    rw [current_cnf_maxsat_source_packet_cost_frame primary cursor rows ready
      (cnfMaxSatSourceAssignment primary x auxiliary) x (by intro name hn;simp [cnfMaxSatSourceAssignment,hn])] at h
    exact h
  · intro x
    let witness := cnfMaxSatFreshWitness cursor rows x
    refine ⟨witness,?_⟩
    have same : cnfMaxSatSourceAssignment primary x witness=witness := by
      funext name
      by_cases hp : name∈primary
      · simp only [cnfMaxSatSourceAssignment,hp,↓reduceIte]
        exact (current_cnf_maxsat_fresh_witness_frame cursor rows x name (List.mem_append_right _ hp)).symm
      · simp [cnfMaxSatSourceAssignment,hp]
    rw [same]
    exact current_cnf_maxsat_source_store_attains primary reserved counter rows ready x

theorem current_cnf_maxsat_source_global_minimum (primary reserved : List String) (counter : Int)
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
    (current_cnf_maxsat_source_realizes_cost primary reserved counter rows ready weights) x auxiliary

end CryptoQUBO
