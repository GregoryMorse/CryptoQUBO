module
public import CryptoQUBO.CurrentXorLowestBitLoop
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Literal per-bit append of one newly allocated bank index. -/
def currentXorCandidatePush : List Nat → Nat → (Nat → List Nat) → (Nat → List Nat)
  | [],_,incidence => incidence
  | bit::rest,index,incidence => currentXorCandidatePush rest index
      (fun key => if key=bit then incidence key++[index] else incidence key)

theorem current_xor_candidate_push_exact (bits : List Nat) (distinct : bits.Nodup)
    (index : Nat) (incidence : Nat → List Nat) (key : Nat) :
    currentXorCandidatePush bits index incidence key=
      if key∈bits then incidence key++[index] else incidence key := by
  induction bits generalizing incidence with
  | nil => simp [currentXorCandidatePush]
  | cons bit rest ih =>
    have good := List.nodup_cons.mp distinct
    rw [currentXorCandidatePush,ih good.2]
    by_cases same : key=bit
    · subst key;simp [good.1]
    · simp [same]

/-- Indexed masks are consumed in source insertion order, beginning with an empty heap. -/
def currentXorCandidateBuild : List (Nat × Nat) → (Nat → List Nat) → (Nat → List Nat)
  | [],incidence => incidence
  | (mask,index)::rest,incidence => currentXorCandidateBuild rest
      (currentXorCandidatePush (currentXorSourceBitLoop mask) index incidence)

theorem current_xor_candidate_build_exact (entries : List (Nat × Nat))
    (incidence : Nat → List Nat) (key : Nat) :
    currentXorCandidateBuild entries incidence key=
      incidence key++((entries.filter (fun entry => entry.1.testBit key)).map Prod.snd) := by
  induction entries generalizing incidence with
  | nil => simp [currentXorCandidateBuild]
  | cons entry rest ih =>
    rcases entry with ⟨mask,index⟩
    rw [currentXorCandidateBuild,ih,current_xor_candidate_push_exact _
      (current_xor_source_bit_loop_distinct mask)]
    have bits : key∈currentXorSourceBitLoop mask ↔ mask.testBit key=true := by
      rw [← List.mem_toFinset,current_xor_source_bit_loop_support]
      simp [currentXorMaskSourceSupport]
    by_cases member : mask.testBit key=true
    · simp [bits,member,List.append_assoc]
    · simp [bits,member]

def currentXorCandidateIncidence (masks : List Nat) : Nat → List Nat :=
  currentXorCandidateBuild masks.zipIdx (fun _ => [])

theorem current_xor_candidate_incidence_member (masks : List Nat) (bit index : Nat) :
    index∈currentXorCandidateIncidence masks bit ↔
      index<masks.length ∧ (masks[index]!).testBit bit=true := by
  rw [currentXorCandidateIncidence,current_xor_candidate_build_exact]
  simp only [List.nil_append,List.mem_map,List.mem_filter,Prod.exists]
  constructor
  · rintro ⟨mask,position,⟨inside,test⟩,rfl⟩
    have entry := List.mem_zipIdx' inside
    refine ⟨entry.1,?_⟩
    rw [getElem!_pos masks position entry.1,← entry.2]
    exact test
  · rintro ⟨bound,test⟩
    refine ⟨masks[index]!,index,⟨?_,test⟩,rfl⟩
    rw [List.mk_mem_zipIdx_iff_getElem?,getElem!_pos masks index bound]
    exact List.getElem?_eq_getElem bound

/-- Literal candidates.update for each bit emitted by the pending loop. -/
def currentXorCandidateCollect : List Nat → (Nat → List Nat) → Finset Nat
  | [],_ => ∅
  | bit::rest,incidence => (incidence bit).toFinset∪currentXorCandidateCollect rest incidence

theorem current_xor_candidate_collect_member (bits : List Nat)
    (incidence : Nat → List Nat) (index : Nat) :
    index∈currentXorCandidateCollect bits incidence ↔
      ∃ bit∈bits,index∈incidence bit := by
  induction bits with
  | nil => simp [currentXorCandidateCollect]
  | cons bit rest ih => simp [currentXorCandidateCollect,ih]

def currentXorSourceCandidates (masks : List Nat) (pending : Nat) : Finset Nat :=
  currentXorCandidateCollect (currentXorSourceBitLoop pending) (currentXorCandidateIncidence masks)

theorem current_xor_source_candidates_exact (masks : List Nat) (pending index : Nat) :
    index∈currentXorSourceCandidates masks pending ↔
      index<masks.length ∧
        (currentXorMaskSourceSupport pending∩currentXorMaskSourceSupport (masks[index]!)).Nonempty := by
  rw [currentXorSourceCandidates,current_xor_candidate_collect_member]
  simp only [current_xor_candidate_incidence_member]
  constructor
  · rintro ⟨bit,member,bound,test⟩
    refine ⟨bound,bit,Finset.mem_inter.mpr ⟨?_,?_⟩⟩
    · rw [← current_xor_source_bit_loop_support];exact List.mem_toFinset.mpr member
    · simpa [currentXorMaskSourceSupport] using test
  · rintro ⟨bound,bit,inside⟩
    obtain ⟨first,second⟩ := Finset.mem_inter.mp inside
    refine ⟨bit,?_,bound,?_⟩
    · rw [← List.mem_toFinset,current_xor_source_bit_loop_support];exact first
    · simpa [currentXorMaskSourceSupport] using second

theorem current_xor_source_candidates_pair_append (masks : List Nat) (original reduced : Nat)
    (bit : Nat) :
    currentXorCandidateIncidence (masks++[original,reduced]) bit=
      currentXorCandidateIncidence masks bit++
        (if original.testBit bit then [masks.length] else [])++
        (if reduced.testBit bit then [masks.length+1] else []) := by
  simp only [currentXorCandidateIncidence,current_xor_candidate_build_exact,List.nil_append,
    List.zipIdx_append,List.zipIdx_cons,List.zipIdx_nil,List.filter_append,List.map_append,
    List.filter_cons,List.filter_nil]
  split <;> split <;> simp_all [List.append_assoc]

theorem current_xor_source_candidates_sorted (masks : List Nat) (pending : Nat) :
    (currentXorSourceCandidates masks pending).sort (· ≤ ·)=
      (List.range masks.length).filter (fun index => decide
        ((currentXorMaskSourceSupport pending∩currentXorMaskSourceSupport (masks[index]!)).Nonempty)) := by
  let selected := (List.range masks.length).filter (fun index => decide
    ((currentXorMaskSourceSupport pending∩currentXorMaskSourceSupport (masks[index]!)).Nonempty))
  have same : currentXorSourceCandidates masks pending=selected.toFinset := by
    ext index
    simp [selected,current_xor_source_candidates_exact]
  rw [same]
  exact (List.toFinset_sort (· ≤ ·) (List.nodup_range.filter _)).mpr
    (List.pairwise_le_range.filter _)

end CryptoQUBO
