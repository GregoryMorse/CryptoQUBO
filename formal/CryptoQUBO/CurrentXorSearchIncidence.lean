module
public import CryptoQUBO.CurrentXorSearchRows
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Finite set view of the source incidence entry; its Nat indices are obtained
    by Fin.val, not by an assumed valid-candidate bank. -/
def currentXorSearchIncidence {size : Nat} (rows : CurrentXorSearchRows size)
    (bit : Nat) : Finset (Fin size) :=
  Finset.univ.filter (fun index => (rows index).1.testBit bit=true)

theorem current_xor_search_incidence_member {size : Nat} (rows : CurrentXorSearchRows size)
    (bit : Nat) (index : Fin size) :
    index∈currentXorSearchIncidence rows bit ↔ (rows index).1.testBit bit=true := by
  simp only [currentXorSearchIncidence,Finset.mem_filter,Finset.mem_univ,true_and]

/-- Source remove-if-present / add-if-absent, on one incidence set. -/
def currentXorSearchIndexToggle {size : Nat} (indices : Finset (Fin size))
    (target : Fin size) : Finset (Fin size) :=
  if target∈indices then indices.erase target else insert target indices

theorem current_xor_search_index_toggle_member {size : Nat} (indices : Finset (Fin size))
    (target index : Fin size) :
    index∈currentXorSearchIndexToggle indices target ↔
      if index=target then index∉indices else index∈indices := by
  by_cases same : index=target <;> by_cases present : target∈indices <;>
    simp [currentXorSearchIndexToggle,same,present]

/-- Literal ordered source loop: mutate TARGET membership at each SOURCE bit. -/
def currentXorSearchIncidenceWrite {size : Nat} :
    List Nat → Fin size → (Nat → Finset (Fin size)) → (Nat → Finset (Fin size))
  | [],_,incidence => incidence
  | bit::rest,target,incidence => currentXorSearchIncidenceWrite rest target
      (fun key => if key=bit then currentXorSearchIndexToggle (incidence key) target else incidence key)

theorem current_xor_search_incidence_write_exact {size : Nat} (bits : List Nat)
    (distinct : bits.Nodup) (target : Fin size) (incidence : Nat → Finset (Fin size))
    (key : Nat) :
    currentXorSearchIncidenceWrite bits target incidence key=
      if key∈bits then currentXorSearchIndexToggle (incidence key) target else incidence key := by
  induction bits generalizing incidence with
  | nil => simp [currentXorSearchIncidenceWrite]
  | cons bit rest ih =>
    have good := List.nodup_cons.mp distinct
    rw [currentXorSearchIncidenceWrite,ih good.2]
    by_cases same : key=bit
    · subst key
      simp [good.1]
    · simp [same]

/-- Exact maintained table after the paired row/parity XOR; no rebuild or
    independent supplied incidence invariant is substituted for source toggles. -/
theorem current_xor_search_incidence_row_write {size : Nat} (rows : CurrentXorSearchRows size)
    (target source : Fin size) :
    currentXorSearchIncidenceWrite (currentXorSourceBitLoop (rows source).1) target
      (currentXorSearchIncidence rows)=
        currentXorSearchIncidence (currentXorSearchRowWrite rows target source) := by
  funext bit
  apply Finset.ext
  intro index
  rw [current_xor_search_incidence_write_exact _
    (current_xor_source_bit_loop_distinct _) target _ bit]
  have bits : bit∈currentXorSourceBitLoop (rows source).1 ↔ (rows source).1.testBit bit=true := by
    rw [← List.mem_toFinset,current_xor_source_bit_loop_support]
    simp only [currentXorMaskSourceSupport,List.mem_toFinset,Nat.mem_bitIndices]
  by_cases present : (rows source).1.testBit bit=true <;> by_cases same : index=target <;>
    simp [bits,present,same,current_xor_search_index_toggle_member,
      current_xor_search_incidence_member,currentXorSearchRowWrite,Nat.testBit_xor]

/-- Source initialization has exactly the SAME valid Nat row indices as the
    already accepted per-row/per-bit candidate-incidence loop. -/
theorem current_xor_search_initial_incidence (rows : List (Nat × Bool)) (bit : Nat) :
    (currentXorSearchIncidence (currentXorSearchFromList rows) bit).image Fin.val=
      (currentXorCandidateIncidence (rows.map Prod.fst) bit).toFinset := by
  ext index
  rw [List.mem_toFinset,current_xor_candidate_incidence_member]
  simp only [List.length_map]
  constructor
  · intro member
    obtain ⟨position,inside,equal⟩ := Finset.mem_image.mp member
    subst index
    refine ⟨position.isLt,?_⟩
    have test := (current_xor_search_incidence_member _ bit position).mp inside
    rw [getElem!_pos (rows.map Prod.fst) position.val
      (by simpa only [List.length_map] using position.isLt),List.getElem_map]
    exact test
  · rintro ⟨bound,test⟩
    refine Finset.mem_image.mpr ⟨⟨index,bound⟩,?_,rfl⟩
    apply (current_xor_search_incidence_member _ bit _).mpr
    rw [getElem!_pos (rows.map Prod.fst) index
      (by simpa only [List.length_map] using bound),List.getElem_map] at test
    exact test

/-- Reading a selected source from the actual incidence entry derives bounds,
    a shared bit and distinctness from the source's explicit exclusion guard. -/
theorem current_xor_search_incidence_candidate {size : Nat} (rows : CurrentXorSearchRows size)
    (target : Fin size) (bit selected : Nat)
    (targetBit : (rows target).1.testBit bit=true)
    (member : selected∈(currentXorSearchIncidence rows bit).image Fin.val)
    (different : selected≠target.val) :
    ∃ source : Fin size,source.val=selected ∧ source≠target ∧
      bit∈currentXorMaskSourceSupport (rows target).1 ∧
      bit∈currentXorMaskSourceSupport (rows source).1 := by
  obtain ⟨source,inside,equal⟩ := Finset.mem_image.mp member
  refine ⟨source,equal,?_,?_,?_⟩
  · intro same
    exact different (equal.symm.trans (congrArg Fin.val same))
  · simpa only [currentXorMaskSourceSupport,List.mem_toFinset,Nat.mem_bitIndices] using targetBit
  · simpa only [currentXorMaskSourceSupport,List.mem_toFinset,Nat.mem_bitIndices] using
      (current_xor_search_incidence_member rows bit source).mp inside

end CryptoQUBO
