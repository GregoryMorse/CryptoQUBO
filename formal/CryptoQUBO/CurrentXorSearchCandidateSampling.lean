module
public import CryptoQUBO.CurrentXorSearchInputRun
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option backward.isDefEq.respectTransparency false
namespace CryptoQUBO

/-- Exact random_bit_position bounded-call contract, reusing the accepted
    source loop/weight. It proves bounded-result semantics, not a seed or
    distribution implementation. -/
theorem current_xor_search_random_bit_protocol_complete (mask : Nat) (nonzero : mask≠0) :
    0<currentXorMaskSourceWeight mask ∧
      ∀ ordinal,ordinal<currentXorMaskSourceWeight mask →
        ∃ bit,(currentXorSourceBitLoop mask)[ordinal]? = some bit ∧ mask.testBit bit=true := by
  have least : currentXorLeastBitIndex mask∈currentXorMaskSourceSupport mask := by
    simpa only [currentXorMaskSourceSupport,List.mem_toFinset,Nat.mem_bitIndices] using
      current_xor_least_bit_index_member mask nonzero
  have positive : 0<currentXorMaskSourceWeight mask := by
    rw [current_xor_mask_source_weight_card]
    exact Finset.card_pos.mpr ⟨_,least⟩
  refine ⟨positive,?_⟩
  intro ordinal bounded
  have length : (currentXorSourceBitLoop mask).length=currentXorMaskSourceWeight mask := by
    rw [current_xor_mask_source_weight_card,← current_xor_source_bit_loop_support]
    exact (List.toFinset_card_of_nodup (current_xor_source_bit_loop_distinct mask)).symm
  have bound : ordinal<(currentXorSourceBitLoop mask).length := by
    rw [length]
    exact bounded
  refine ⟨(currentXorSourceBitLoop mask)[ordinal]'bound,List.getElem?_eq_getElem bound,?_⟩
  have member : (currentXorSourceBitLoop mask)[ordinal]'bound∈currentXorMaskSourceSupport mask := by
    rw [← current_xor_source_bit_loop_support]
    exact List.mem_toFinset.mpr (List.getElem_mem bound)
  simpa only [currentXorMaskSourceSupport,List.mem_toFinset,Nat.mem_bitIndices] using member

/-- Observed results of the two actual candidate-loop RNG calls. Ordinals
    belong to randrange(bit_count); choices are returned Nat row indices from
    tuple(sharing). This parser does not implement a seed or invent an order. -/
inductive CurrentXorSearchCandidateRead where
  | bitOrdinal : Nat → CurrentXorSearchCandidateRead
  | sourceChoice : Nat → CurrentXorSearchCandidateRead

def CurrentXorSearchCandidateResult (size : Nat) :=
  Finset (Fin size) × Nat × List CurrentXorSearchCandidateRead

/-- One exact source attempt, validating its RNG observations against the
    actual bit loop and SAME sharing entry. Error codes: 0 missing/wrong bit
    event, 1 invalid ordinal, 2 missing/wrong choice, 3 choice outside sharing.
    These are trace-validation errors, not new branches of the Python optimizer. -/
def currentXorSearchCandidateAttempt {size : Nat} (rows : CurrentXorSearchRows size)
    (target : Fin size) (incidence : Nat → Finset (Fin size))
    (sources : Finset (Fin size)) (reads : List CurrentXorSearchCandidateRead) :
    Except Nat (Finset (Fin size) × List CurrentXorSearchCandidateRead) :=
  match reads with
  | .bitOrdinal ordinal::rest =>
    let bits := currentXorSourceBitLoop (rows target).1
    match bits[ordinal]? with
    | none => .error 1
    | some bit =>
      let sharing := incidence bit
      if sharing.card>1 then
        match rest with
        | .sourceChoice selected::tail =>
          if bound : selected<size then
            let source : Fin size := ⟨selected,bound⟩
            if source∈sharing then
              .ok ((if source=target then sources else insert source sources),tail)
            else .error 3
          else .error 3
        | _ => .error 2
      else .ok (sources,rest)
  | _ => .error 0

/-- Literal candidate/attempt conditions and pre-sampling attempt increment.
    The decreasing fuel is the source's own finite candidates*8 cap. Error 4
    records inconsistent fuel; prove it unreachable from the exact initializer.
    No bank, chosen-source validity or tuple permutation oracle is assumed. -/
def currentXorSearchCandidateLoop {size : Nat} (rows : CurrentXorSearchRows size)
    (target : Fin size) (incidence : Nat → Finset (Fin size)) (candidates : Int) :
    Nat → Nat → Finset (Fin size) → List CurrentXorSearchCandidateRead →
      Except Nat (CurrentXorSearchCandidateResult size)
  | 0,attempts,sources,reads =>
    if (sources.card : Int)<candidates ∧ (attempts : Int)<candidates*8 then .error 4
    else .ok (sources,attempts,reads)
  | fuel+1,attempts,sources,reads =>
    if (sources.card : Int)<candidates ∧ (attempts : Int)<candidates*8 then
      match currentXorSearchCandidateAttempt rows target incidence sources reads with
      | .error code => .error code
      | .ok (next,remaining) =>
        currentXorSearchCandidateLoop rows target incidence candidates fuel (attempts+1) next remaining
    else .ok (sources,attempts,reads)

/-- Source EMPTY candidate set, zero attempts and its exact signed finite cap. -/
def currentXorSearchCandidateCollect {size : Nat} (rows : CurrentXorSearchRows size)
    (target : Fin size) (incidence : Nat → Finset (Fin size)) (candidates : Int)
    (reads : List CurrentXorSearchCandidateRead) : Except Nat (CurrentXorSearchCandidateResult size) :=
  currentXorSearchCandidateLoop rows target incidence candidates (candidates*8).toNat 0 ∅ reads

theorem current_xor_search_candidate_collect_disabled {size : Nat}
    (rows : CurrentXorSearchRows size) (target : Fin size)
    (incidence : Nat → Finset (Fin size)) (candidates : Int) (disabled : candidates≤0)
    (reads : List CurrentXorSearchCandidateRead) :
    currentXorSearchCandidateCollect rows target incidence candidates reads=.ok (∅,0,reads) := by
  have cap : (candidates*8).toNat=0 := Int.toNat_eq_zero.mpr (by omega)
  unfold currentXorSearchCandidateCollect
  rw [cap,currentXorSearchCandidateLoop]
  have stopped : ¬((0 : Int)<candidates ∧ (0 : Int)<candidates*8) := by omega
  simp only [Finset.card_empty,Nat.cast_zero,ite_eq_right stopped]


/-- Successful observations expose the exact two branches and call order of
    the source attempt. Membership is read from SAME recomputed incidence. -/
theorem current_xor_search_candidate_attempt_protocol {size : Nat}
    (rows : CurrentXorSearchRows size) (target : Fin size)
    (sources next : Finset (Fin size)) (reads remaining : List CurrentXorSearchCandidateRead)
    (success : currentXorSearchCandidateAttempt rows target
      (currentXorSearchIncidence rows) sources reads=.ok (next,remaining)) :
    ∃ ordinal bit,(currentXorSourceBitLoop (rows target).1)[ordinal]?=some bit ∧
      (rows target).1.testBit bit=true ∧
      ((currentXorSearchIncidence rows bit).card≤1 ∧ next=sources ∧
        reads=.bitOrdinal ordinal::remaining ∨
       ∃ source : Fin size,1<(currentXorSearchIncidence rows bit).card ∧
         source∈currentXorSearchIncidence rows bit ∧
         reads=.bitOrdinal ordinal::.sourceChoice source.val::remaining ∧
         next=(if source=target then sources else insert source sources)) := by
  cases reads with
  | nil => simp [currentXorSearchCandidateAttempt] at success
  | cons event rest =>
    cases event with
    | sourceChoice selected => simp [currentXorSearchCandidateAttempt] at success
    | bitOrdinal ordinal =>
      cases lookup : (currentXorSourceBitLoop (rows target).1)[ordinal]? with
      | none => simp [currentXorSearchCandidateAttempt,lookup] at success
      | some bit =>
        have trueBit : (rows target).1.testBit bit=true := by
          have member := List.mem_of_getElem? lookup
          rw [← List.mem_toFinset,current_xor_source_bit_loop_support] at member
          simpa only [currentXorMaskSourceSupport,List.mem_toFinset,Nat.mem_bitIndices] using member
        refine ⟨ordinal,bit,lookup,trueBit,?_⟩
        by_cases many : 1<(currentXorSearchIncidence rows bit).card
        · cases rest with
          | nil => simp [currentXorSearchCandidateAttempt,lookup,many] at success
          | cons event tail =>
            cases event with
            | bitOrdinal second => simp [currentXorSearchCandidateAttempt,lookup,many] at success
            | sourceChoice selected =>
              by_cases bound : selected<size
              · by_cases inside : (⟨selected,bound⟩ : Fin size)∈currentXorSearchIncidence rows bit
                · have equal : ((if (⟨selected,bound⟩ : Fin size)=target then sources
                      else insert ⟨selected,bound⟩ sources),tail)=(next,remaining) := by
                    simpa [currentXorSearchCandidateAttempt,lookup,many,bound,inside] using success
                  rcases Prod.mk.inj equal with ⟨rfl,rfl⟩
                  exact Or.inr ⟨⟨selected,bound⟩,many,inside,rfl,rfl⟩
                · simp [currentXorSearchCandidateAttempt,lookup,many,bound,inside] at success
              · simp [currentXorSearchCandidateAttempt,lookup,many,bound] at success
        · have equal : (sources,rest)=(next,remaining) := by
            simpa [currentXorSearchCandidateAttempt,lookup,many] using success
          rcases Prod.mk.inj equal with ⟨rfl,rfl⟩
          exact Or.inl ⟨by omega,rfl,rfl⟩

/-- Candidate validity is a consequence of actual incidence reads and the
    source's explicit target exclusion, not an assumed candidate bank. -/
def currentXorSearchCandidateSound {size : Nat} (rows : CurrentXorSearchRows size)
    (target : Fin size) (sources : Finset (Fin size)) : Prop :=
  ∀ source∈sources,source≠target ∧ ∃ bit,
    (rows target).1.testBit bit=true ∧ (rows source).1.testBit bit=true

/-- Every successful attempt preserves soundness, only adds sources, increases
    cardinality by at most one and consumes exactly one or two ordered events. -/
theorem current_xor_search_candidate_attempt_invariants {size : Nat}
    (rows : CurrentXorSearchRows size) (target : Fin size)
    (sources next : Finset (Fin size)) (reads remaining : List CurrentXorSearchCandidateRead)
    (sound : currentXorSearchCandidateSound rows target sources)
    (success : currentXorSearchCandidateAttempt rows target
      (currentXorSearchIncidence rows) sources reads=.ok (next,remaining)) :
    currentXorSearchCandidateSound rows target next ∧ sources⊆next ∧
      next.card≤sources.card+1 ∧ remaining.IsSuffix reads ∧
      (reads.length=remaining.length+1 ∨ reads.length=remaining.length+2) := by
  obtain ⟨ordinal,bit,_,targetBit,branch⟩ :=
    current_xor_search_candidate_attempt_protocol rows target sources next reads remaining success
  rcases branch with ⟨_,rfl,rfl⟩ | ⟨source,_,inside,rfl,rfl⟩
  · exact ⟨sound,Finset.Subset.refl _,by omega,
      ⟨[.bitOrdinal ordinal],rfl⟩,Or.inl rfl⟩
  · refine ⟨?_,?_,?_,⟨[.bitOrdinal ordinal,.sourceChoice source.val],rfl⟩,Or.inr rfl⟩
    · by_cases same : source=target
      · simpa only [same,ite_true] using sound
      · rw [ite_eq_right same]
        intro chosen member
        rcases Finset.mem_insert.mp member with rfl | old
        · exact ⟨same,bit,targetBit,(current_xor_search_incidence_member rows bit chosen).mp inside⟩
        · exact sound chosen old
    · split
      · exact Finset.Subset.refl _
      · exact Finset.subset_insert _ _
    · split
      · omega
      · exact Finset.card_insert_le _ _

/-- The source attempt never manufactures the collector's fuel-error code. -/
theorem current_xor_search_candidate_attempt_no_fuel_error {size : Nat}
    (rows : CurrentXorSearchRows size) (target : Fin size)
    (incidence : Nat → Finset (Fin size)) (sources : Finset (Fin size))
    (reads : List CurrentXorSearchCandidateRead) :
    currentXorSearchCandidateAttempt rows target incidence sources reads≠.error 4 := by
  cases reads with
  | nil => simp [currentXorSearchCandidateAttempt]
  | cons event rest =>
    cases event with
    | sourceChoice selected => simp [currentXorSearchCandidateAttempt]
    | bitOrdinal ordinal =>
      cases lookup : (currentXorSourceBitLoop (rows target).1)[ordinal]? with
      | none => simp [currentXorSearchCandidateAttempt,lookup]
      | some bit =>
        by_cases many : 1<(incidence bit).card
        · cases rest with
          | nil => simp [currentXorSearchCandidateAttempt,lookup,many]
          | cons event tail =>
            cases event with
            | bitOrdinal second => simp [currentXorSearchCandidateAttempt,lookup,many]
            | sourceChoice selected =>
              by_cases bound : selected<size
              · by_cases inside : (⟨selected,bound⟩ : Fin size)∈incidence bit <;>
                  simp [currentXorSearchCandidateAttempt,lookup,many,bound,inside]
              · simp [currentXorSearchCandidateAttempt,lookup,many,bound]
        · simp [currentXorSearchCandidateAttempt,lookup,many]

/-- Exact finite cap makes fuel exhaustion unreachable for arbitrary reads;
    malformed RNG observations retain their explicit parser errors. -/
theorem current_xor_search_candidate_loop_no_fuel_error {size : Nat}
    (rows : CurrentXorSearchRows size) (target : Fin size)
    (incidence : Nat → Finset (Fin size)) (candidates : Int) (fuel attempts : Nat)
    (sources : Finset (Fin size)) (reads : List CurrentXorSearchCandidateRead)
    (enough : (candidates*8).toNat≤attempts+fuel) :
    currentXorSearchCandidateLoop rows target incidence candidates fuel attempts sources reads≠.error 4 := by
  induction fuel generalizing attempts sources reads with
  | zero =>
    rw [currentXorSearchCandidateLoop]
    have stopped : ¬((sources.card : Int)<candidates ∧ (attempts : Int)<candidates*8) := by omega
    simp [stopped]
  | succ fuel ih =>
    rw [currentXorSearchCandidateLoop]
    split
    · cases observed : currentXorSearchCandidateAttempt rows target incidence sources reads with
      | error code =>
        change Except.error code≠(Except.error 4 : Except Nat (CurrentXorSearchCandidateResult size))
        have notFour := current_xor_search_candidate_attempt_no_fuel_error rows target incidence sources reads
        intro equal
        have codeEqual : code=4 := Except.error.inj equal
        exact notFour (by simpa only [codeEqual] using observed)
      | ok result =>
        rcases result with ⟨next,remaining⟩
        exact ih (attempts+1) next remaining (by omega)
    · simp

/-- In particular, the actual EMPTY/zero/exact-cap initializer cannot exhaust. -/
theorem current_xor_search_candidate_collect_no_fuel_error {size : Nat}
    (rows : CurrentXorSearchRows size) (target : Fin size)
    (incidence : Nat → Finset (Fin size)) (candidates : Int)
    (reads : List CurrentXorSearchCandidateRead) :
    currentXorSearchCandidateCollect rows target incidence candidates reads≠.error 4 := by
  exact current_xor_search_candidate_loop_no_fuel_error rows target incidence candidates
    (candidates*8).toNat 0 ∅ reads (by omega)

/-- Successful finite collection derives candidate soundness, both stopping
    guards, the exact attempt count, and ordered event-suffix consumption. -/
theorem current_xor_search_candidate_loop_invariants {size : Nat}
    (rows : CurrentXorSearchRows size) (target : Fin size) (candidates : Int)
    (fuel attempts : Nat) (sources next : Finset (Fin size))
    (reads remaining : List CurrentXorSearchCandidateRead) (finished : Nat)
    (sound : currentXorSearchCandidateSound rows target sources)
    (success : currentXorSearchCandidateLoop rows target (currentXorSearchIncidence rows)
      candidates fuel attempts sources reads=.ok (next,finished,remaining)) :
    currentXorSearchCandidateSound rows target next ∧ sources⊆next ∧
      ∃ count,finished=attempts+count ∧ count≤fuel ∧ next.card≤sources.card+count ∧
        remaining.IsSuffix reads ∧ remaining.length+count≤reads.length ∧
        reads.length≤remaining.length+2*count ∧
        ¬((next.card : Int)<candidates ∧ (finished : Int)<candidates*8) := by
  induction fuel generalizing attempts sources reads with
  | zero =>
    rw [currentXorSearchCandidateLoop] at success
    split at success
    · cases success
    · rename_i stopped
      have equal := Except.ok.inj success
      have nextEqual : sources=next := congrArg Prod.fst equal
      have finishedEqual : attempts=finished := congrArg (fun value => value.2.1) equal
      have remainingEqual : reads=remaining := congrArg (fun value => value.2.2) equal
      subst next
      subst finished
      subst remaining
      exact ⟨sound,Finset.Subset.refl _,0,rfl,Nat.zero_le _,by omega,
        ⟨[],rfl⟩,by omega,by omega,stopped⟩
  | succ fuel ih =>
    rw [currentXorSearchCandidateLoop] at success
    split at success
    · cases observed : currentXorSearchCandidateAttempt rows target
        (currentXorSearchIncidence rows) sources reads with
      | error code => simp only [observed] at success; cases success
      | ok result =>
        rcases result with ⟨after,rest⟩
        rw [observed] at success
        obtain ⟨soundAfter,subsetAfter,cardAfter,suffixAfter,lengthAfter⟩ :=
          current_xor_search_candidate_attempt_invariants rows target sources after reads rest sound observed
        obtain ⟨soundNext,subsetNext,count,attemptCount,countBound,cardBound,suffixNext,
            consumedLower,consumedUpper,stopped⟩ :=
          ih (attempts+1) after rest soundAfter success
        refine ⟨soundNext,Finset.Subset.trans subsetAfter subsetNext,count+1,?_,by omega,
          by omega,List.IsSuffix.trans suffixNext suffixAfter,?_,?_,stopped⟩
        · omega
        · rcases lengthAfter with one | two <;> omega
        · rcases lengthAfter with one | two <;> omega
    · rename_i stopped
      have equal := Except.ok.inj success
      have nextEqual : sources=next := congrArg Prod.fst equal
      have finishedEqual : attempts=finished := congrArg (fun value => value.2.1) equal
      have remainingEqual : reads=remaining := congrArg (fun value => value.2.2) equal
      subst next
      subst finished
      subst remaining
      exact ⟨sound,Finset.Subset.refl _,0,rfl,Nat.zero_le _,by omega,
        ⟨[],rfl⟩,by omega,by omega,stopped⟩

/-- The actual EMPTY/zero/candidates*8 initializer yields sound distinct
    sources, its exact attempt cap, and completion by one of the source guards.
    No validity, source-bank or semantic-preservation oracle is supplied. -/
theorem current_xor_search_candidate_collect_invariants {size : Nat}
    (rows : CurrentXorSearchRows size) (target : Fin size) (candidates : Int)
    (reads remaining : List CurrentXorSearchCandidateRead)
    (sources : Finset (Fin size)) (attempts : Nat)
    (success : currentXorSearchCandidateCollect rows target (currentXorSearchIncidence rows)
      candidates reads=.ok (sources,attempts,remaining)) :
    currentXorSearchCandidateSound rows target sources ∧
      sources.card≤attempts ∧ attempts≤(candidates*8).toNat ∧
      ((candidates : Int)≤sources.card ∨ attempts=(candidates*8).toNat) ∧
      remaining.IsSuffix reads ∧ remaining.length+attempts≤reads.length ∧
      reads.length≤remaining.length+2*attempts := by
  have emptySound : currentXorSearchCandidateSound rows target (∅ : Finset (Fin size)) := by
    intro source member
    exact False.elim (Finset.notMem_empty source member)
  obtain ⟨sound,_,count,attemptCount,countBound,cardBound,suffix,lower,upper,stopped⟩ :=
    current_xor_search_candidate_loop_invariants rows target candidates (candidates*8).toNat
      0 ∅ sources reads remaining attempts emptySound success
  have countEqual : count=attempts := by omega
  subst count
  refine ⟨sound,?_,countBound,?_,suffix,lower,upper⟩
  · simpa only [Finset.card_empty,Nat.zero_add] using cardBound
  · by_cases reached : candidates≤(sources.card : Int)
    · exact Or.inl reached
    · exact Or.inr (by omega)


/-- Every legal bounded bit-call result realizes the parser's one-call branch;
    each member returned by the SAME sharing container realizes its two-call
    branch. This is the exact RNG API-result contract, not a seed, distribution,
    tuple-order implementation or independently supplied candidate bank. -/
theorem current_xor_search_candidate_bounded_calls_realized {size : Nat}
    (rows : CurrentXorSearchRows size) (target : Fin size)
    (nonzero : (rows target).1≠0) (ordinal : Nat)
    (bounded : ordinal<currentXorMaskSourceWeight (rows target).1)
    (sources : Finset (Fin size)) (rest : List CurrentXorSearchCandidateRead) :
    ∃ bit,(currentXorSourceBitLoop (rows target).1)[ordinal]?=some bit ∧
      (rows target).1.testBit bit=true ∧
      ((currentXorSearchIncidence rows bit).card≤1 →
        currentXorSearchCandidateAttempt rows target (currentXorSearchIncidence rows)
          sources (.bitOrdinal ordinal::rest)=.ok (sources,rest)) ∧
      (∀ source∈currentXorSearchIncidence rows bit,
        1<(currentXorSearchIncidence rows bit).card →
        currentXorSearchCandidateAttempt rows target (currentXorSearchIncidence rows)
          sources (.bitOrdinal ordinal::.sourceChoice source.val::rest)=
            .ok ((if source=target then sources else insert source sources),rest)) := by
  obtain ⟨bit,lookup,trueBit⟩ :=
    (current_xor_search_random_bit_protocol_complete (rows target).1 nonzero).2 ordinal bounded
  refine ⟨bit,lookup,trueBit,?_,?_⟩
  · intro small
    have notMany : ¬1<(currentXorSearchIncidence rows bit).card := by omega
    simp [currentXorSearchCandidateAttempt,lookup,notMany]
  · intro source inside many
    simp [currentXorSearchCandidateAttempt,lookup,many,source.isLt,inside]

/-- Candidate-set capacity is derived from the same source while guard and
    at-most-one insertion; this includes zero and negative candidate options. -/
theorem current_xor_search_candidate_loop_capacity {size : Nat}
    (rows : CurrentXorSearchRows size) (target : Fin size) (candidates : Int)
    (fuel attempts : Nat) (sources next : Finset (Fin size))
    (reads remaining : List CurrentXorSearchCandidateRead) (finished : Nat)
    (sound : currentXorSearchCandidateSound rows target sources)
    (capacity : sources.card≤candidates.toNat)
    (success : currentXorSearchCandidateLoop rows target (currentXorSearchIncidence rows)
      candidates fuel attempts sources reads=.ok (next,finished,remaining)) :
    next.card≤candidates.toNat := by
  induction fuel generalizing attempts sources reads with
  | zero =>
    rw [currentXorSearchCandidateLoop] at success
    split at success
    · cases success
    · have nextEqual : sources=next := congrArg Prod.fst (Except.ok.inj success)
      simpa only [← nextEqual] using capacity
  | succ fuel ih =>
    rw [currentXorSearchCandidateLoop] at success
    split at success
    · rename_i active
      cases observed : currentXorSearchCandidateAttempt rows target
        (currentXorSearchIncidence rows) sources reads with
      | error code => simp only [observed] at success; cases success
      | ok result =>
        rcases result with ⟨after,rest⟩
        rw [observed] at success
        obtain ⟨soundAfter,_,cardAfter,_,_⟩ :=
          current_xor_search_candidate_attempt_invariants rows target sources after reads rest sound observed
        exact ih (attempts+1) after rest soundAfter (by omega) success
    · have nextEqual : sources=next := congrArg Prod.fst (Except.ok.inj success)
      simpa only [← nextEqual] using capacity

/-- The EMPTY initializer also derives the exact candidate capacity. -/
theorem current_xor_search_candidate_collect_capacity {size : Nat}
    (rows : CurrentXorSearchRows size) (target : Fin size) (candidates : Int)
    (reads remaining : List CurrentXorSearchCandidateRead)
    (sources : Finset (Fin size)) (attempts : Nat)
    (success : currentXorSearchCandidateCollect rows target (currentXorSearchIncidence rows)
      candidates reads=.ok (sources,attempts,remaining)) :
    sources.card≤candidates.toNat := by
  apply current_xor_search_candidate_loop_capacity rows target candidates (candidates*8).toNat
    0 ∅ sources reads remaining attempts ?_ (by simp) success
  intro source member
  exact False.elim (Finset.notMem_empty source member)

end CryptoQUBO
