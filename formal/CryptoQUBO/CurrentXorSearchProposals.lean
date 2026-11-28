module
public import CryptoQUBO.CurrentXorSourceCostPartition
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option backward.isDefEq.respectTransparency false
namespace CryptoQUBO

/-- The source ordered dataclass has exactly these three signed fields. -/
def CurrentXorSourceProxyCost := Int × Int × Int

def currentXorSourceProxyLess (left right : CurrentXorSourceProxyCost) : Bool :=
  decide (left.1<right.1 ∨ left.1=right.1 ∧
    (left.2.1<right.2.1 ∨ left.2.1=right.2.1 ∧ left.2.2<right.2.2))

/-- Source tuple min compares the full proxy, source index, then new mask. -/
def CurrentXorSearchProposal (size : Nat) := CurrentXorSourceProxyCost × Fin size × Nat

def currentXorSearchProposalLess {size : Nat} (left right : CurrentXorSearchProposal size) : Bool :=
  decide (left.1.1<right.1.1 ∨ left.1.1=right.1.1 ∧
    (left.1.2.1<right.1.2.1 ∨ left.1.2.1=right.1.2.1 ∧
      (left.1.2.2<right.1.2.2 ∨ left.1.2.2=right.1.2.2 ∧
        (left.2.1.val<right.2.1.val ∨ left.2.1.val=right.2.1.val ∧ left.2.2<right.2.2))))

def currentXorSearchProposalMin {size : Nat} : List (CurrentXorSearchProposal size) →
    Option (CurrentXorSearchProposal size)
  | [] => none
  | first::rest =>
    match currentXorSearchProposalMin rest with
    | none => some first
    | some best => some (if currentXorSearchProposalLess best first then best else first)

theorem current_xor_search_proposal_less_irrefl {size : Nat}
    (proposal : CurrentXorSearchProposal size) : currentXorSearchProposalLess proposal proposal=false := by
  simp [currentXorSearchProposalLess]

theorem current_xor_search_proposal_less_asymm {size : Nat}
    (left right : CurrentXorSearchProposal size)
    (less : currentXorSearchProposalLess left right=true) :
    currentXorSearchProposalLess right left=false := by
  simp only [currentXorSearchProposalLess,decide_eq_true_eq,decide_eq_false_iff_not] at *
  omega

/-- Strict comparison followed by the source tuple's weak comparison. -/
theorem current_xor_search_proposal_less_le {size : Nat}
    (left middle right : CurrentXorSearchProposal size)
    (less : currentXorSearchProposalLess left middle=true)
    (noSmaller : currentXorSearchProposalLess right middle=false) :
    currentXorSearchProposalLess left right=true := by
  simp only [currentXorSearchProposalLess,decide_eq_true_eq,decide_eq_false_iff_not] at *
  omega

theorem current_xor_search_proposal_min_none {size : Nat}
    (proposals : List (CurrentXorSearchProposal size)) :
    currentXorSearchProposalMin proposals=none ↔ proposals=[] := by
  cases proposals with
  | nil => simp [currentXorSearchProposalMin]
  | cons first rest =>
    rw [currentXorSearchProposalMin]
    cases currentXorSearchProposalMin rest <;> simp

/-- Full tuple minimum is a real proposal and has no strictly better member.
    No selected-source or minimum oracle is supplied. Equal tuples retain the
    earlier source-list occurrence, matching Python min's ordinary behavior. -/
theorem current_xor_search_proposal_min_correct {size : Nat}
    (proposals : List (CurrentXorSearchProposal size)) (chosen : CurrentXorSearchProposal size)
    (success : currentXorSearchProposalMin proposals=some chosen) :
    chosen∈proposals ∧ ∀ proposal∈proposals,currentXorSearchProposalLess proposal chosen=false := by
  induction proposals generalizing chosen with
  | nil => cases success
  | cons first rest ih =>
    rw [currentXorSearchProposalMin] at success
    cases observed : currentXorSearchProposalMin rest with
    | none =>
      rw [observed] at success
      have empty := (current_xor_search_proposal_min_none rest).mp observed
      subst rest
      have equal : first=chosen := Option.some.inj success
      subst chosen
      exact ⟨by simp,by simpa using current_xor_search_proposal_less_irrefl first⟩
    | some best =>
      rw [observed] at success
      obtain ⟨member,minimal⟩ := ih best observed
      by_cases better : currentXorSearchProposalLess best first=true
      · simp only [better,ite_true] at success
        have equal : best=chosen := Option.some.inj success
        subst chosen
        refine ⟨List.mem_cons_of_mem first member,?_⟩
        intro proposal inside
        rcases List.mem_cons.mp inside with rfl | old
        · exact current_xor_search_proposal_less_asymm best proposal better
        · exact minimal proposal old
      · have notBetter : currentXorSearchProposalLess best first=false := Bool.eq_false_iff.mpr better
        simp only [notBetter,Bool.false_eq_true,ite_false] at success
        have equal : first=chosen := Option.some.inj success
        subst chosen
        refine ⟨by simp,?_⟩
        intro proposal inside
        rcases List.mem_cons.mp inside with rfl | old
        · exact current_xor_search_proposal_less_irrefl proposal
        · by_cases bad : currentXorSearchProposalLess proposal first=true
          · have contradiction := current_xor_search_proposal_less_le proposal first best bad notBetter
            rw [minimal proposal old] at contradiction
            cases contradiction
          · exact Bool.eq_false_iff.mpr bad

/-- One source proposal: literal zero/maximum-weight filter, helper-computed
    signed proxy deltas, and exact tabu default -1/best_proxy guard. Outer None
    means a cost helper has no finite return; some none is an actual rejection. -/
def currentXorSearchProposalOne {size : Nat} (rows : CurrentXorSearchRows size)
    (target : Fin size) (maximumWeight : Nat) (limit : Option Int) (iteration : Int)
    (current best : CurrentXorSourceProxyCost) (tabu : Fin size → Fin size → Option Int)
    (oldAuxiliaries oldTerms : Int) (source : Fin size) :
    Option (Option (CurrentXorSearchProposal size)) :=
  let newRow := (rows target).1 ^^^ (rows source).1
  let newWeight := currentXorMaskSourceWeight newRow
  if newRow=0 ∨ maximumWeight<newWeight then some none
  else
    match currentXorSourceAuxiliaries (newWeight : Int) limit with
    | none => none
    | some newAuxiliaries =>
      match currentXorSourceProxy (newWeight : Int) limit with
      | none => none
      | some newTerms =>
        let proposed : CurrentXorSourceProxyCost :=
          (current.1+newAuxiliaries-oldAuxiliaries,current.2.1+newTerms-oldTerms,
            current.2.2+(newWeight : Int)-(currentXorMaskSourceWeight (rows target).1 : Int))
        if (tabu target source).getD (-1)>iteration ∧ currentXorSourceProxyLess proposed best=false
        then some none else some (some (proposed,source,newRow))

/-- All fields/guards of a retained proposal derive from its exact source call. -/
theorem current_xor_search_proposal_one_sound {size : Nat} (rows : CurrentXorSearchRows size)
    (target : Fin size) (maximumWeight : Nat) (limit : Option Int) (iteration : Int)
    (current best : CurrentXorSourceProxyCost) (tabu : Fin size → Fin size → Option Int)
    (oldAuxiliaries oldTerms : Int) (source : Fin size) (chosen : CurrentXorSearchProposal size)
    (success : currentXorSearchProposalOne rows target maximumWeight limit iteration current best tabu
      oldAuxiliaries oldTerms source=some (some chosen)) :
    chosen.2.1=source ∧ chosen.2.2=(rows target).1 ^^^ (rows source).1 ∧ chosen.2.2≠0 ∧
      currentXorMaskSourceWeight chosen.2.2≤maximumWeight ∧
      ¬((tabu target source).getD (-1)>iteration ∧ currentXorSourceProxyLess chosen.1 best=false) ∧
      ∃ auxiliaries terms,
        currentXorSourceAuxiliaries (currentXorMaskSourceWeight chosen.2.2 : Int) limit=some auxiliaries ∧
        currentXorSourceProxy (currentXorMaskSourceWeight chosen.2.2 : Int) limit=some terms ∧
        chosen.1=(current.1+auxiliaries-oldAuxiliaries,current.2.1+terms-oldTerms,
          current.2.2+(currentXorMaskSourceWeight chosen.2.2 : Int)-
            (currentXorMaskSourceWeight (rows target).1 : Int)) := by
  unfold currentXorSearchProposalOne at success
  dsimp only at success
  split at success
  · cases success
  · rename_i kept
    cases auxiliary : currentXorSourceAuxiliaries
        (currentXorMaskSourceWeight ((rows target).1 ^^^ (rows source).1) : Int) limit with
    | none => simp only [auxiliary] at success; cases success
    | some auxiliaries =>
      cases proxy : currentXorSourceProxy
          (currentXorMaskSourceWeight ((rows target).1 ^^^ (rows source).1) : Int) limit with
      | none => simp only [auxiliary,proxy] at success; cases success
      | some terms =>
        simp only [auxiliary,proxy] at success
        split at success
        · cases success
        · rename_i notTabu
          have equal := Option.some.inj (Option.some.inj success)
          subst chosen
          refine ⟨rfl,rfl,?_,?_,notTabu,auxiliaries,terms,auxiliary,proxy,rfl⟩
          · exact fun zero => kept (Or.inl zero)
          · change currentXorMaskSourceWeight ((rows target).1 ^^^ (rows source).1)≤maximumWeight
            omega

/-- Literal ordered source for/append loop, retaining helper nontermination. -/
def currentXorSearchProposalLoop {size : Nat} (rows : CurrentXorSearchRows size)
    (target : Fin size) (maximumWeight : Nat) (limit : Option Int) (iteration : Int)
    (current best : CurrentXorSourceProxyCost) (tabu : Fin size → Fin size → Option Int)
    (oldAuxiliaries oldTerms : Int) : List (Fin size) → Option (List (CurrentXorSearchProposal size))
  | [] => some []
  | source::rest =>
    match currentXorSearchProposalOne rows target maximumWeight limit iteration current best tabu
        oldAuxiliaries oldTerms source with
    | none => none
    | some proposed =>
      match currentXorSearchProposalLoop rows target maximumWeight limit iteration current best tabu
          oldAuxiliaries oldTerms rest with
      | none => none
      | some remaining => some (proposed.toList++remaining)

/-- Every appended proposal comes from exactly an iterated source and its
    successful guarded helper computation, with no omitted valid result. -/
theorem current_xor_search_proposal_loop_member {size : Nat} (rows : CurrentXorSearchRows size)
    (target : Fin size) (maximumWeight : Nat) (limit : Option Int) (iteration : Int)
    (current best : CurrentXorSourceProxyCost) (tabu : Fin size → Fin size → Option Int)
    (oldAuxiliaries oldTerms : Int) (sources : List (Fin size))
    (proposals : List (CurrentXorSearchProposal size)) (chosen : CurrentXorSearchProposal size)
    (success : currentXorSearchProposalLoop rows target maximumWeight limit iteration current best tabu
      oldAuxiliaries oldTerms sources=some proposals) :
    chosen∈proposals ↔ ∃ source∈sources,
      currentXorSearchProposalOne rows target maximumWeight limit iteration current best tabu
        oldAuxiliaries oldTerms source=some (some chosen) := by
  induction sources generalizing proposals with
  | nil =>
    have equal : ([] : List (CurrentXorSearchProposal size))=proposals := Option.some.inj success
    subst proposals
    simp
  | cons source rest ih =>
    rw [currentXorSearchProposalLoop] at success
    cases headResult : currentXorSearchProposalOne rows target maximumWeight limit iteration current best tabu
        oldAuxiliaries oldTerms source with
    | none => simp only [headResult] at success; cases success
    | some head =>
      rw [headResult] at success
      cases tailResult : currentXorSearchProposalLoop rows target maximumWeight limit iteration current best tabu
          oldAuxiliaries oldTerms rest with
      | none => simp only [tailResult] at success; cases success
      | some tail =>
        rw [tailResult] at success
        have equal : head.toList++tail=proposals := Option.some.inj success
        subst proposals
        have inductionResult := ih tail tailResult
        cases head with
        | none =>
          simp only [Option.toList_none,List.nil_append]
          rw [inductionResult]
          constructor
          · rintro ⟨selected,inside,accepted⟩
            exact ⟨selected,List.mem_cons_of_mem source inside,accepted⟩
          · rintro ⟨selected,inside,accepted⟩
            rcases List.mem_cons.mp inside with same | old
            · subst selected
              rw [headResult] at accepted
              cases accepted
            · exact ⟨selected,old,accepted⟩
        | some proposal =>
          simp only [Option.toList_some,List.singleton_append,List.mem_cons]
          constructor
          · rintro (same | old)
            · subst chosen
              exact ⟨source,by simp,headResult⟩
            · obtain ⟨selected,inside,accepted⟩ := inductionResult.mp old
              exact ⟨selected,Or.inr inside,accepted⟩
          · rintro ⟨selected,inside,accepted⟩
            rcases inside with same | old
            · subst selected
              have equal : proposal=chosen := Option.some.inj (Option.some.inj (headResult.symm.trans accepted))
              exact Or.inl equal.symm
            · exact Or.inr (inductionResult.mpr ⟨selected,old,accepted⟩)

/-- Source old helper calls happen even for an EMPTY sources set. The finite
    set's list is only a model enumeration; min correctness is order-independent,
    and this does not assert a Python set iteration order or seed trace. -/
def currentXorSearchProposalList {size : Nat} (rows : CurrentXorSearchRows size)
    (target : Fin size) (maximumWeight : Nat) (limit : Option Int) (iteration : Int)
    (current best : CurrentXorSourceProxyCost) (tabu : Fin size → Fin size → Option Int)
    (sources : Finset (Fin size)) : Option (List (CurrentXorSearchProposal size)) :=
  match currentXorSourceAuxiliaries (currentXorMaskSourceWeight (rows target).1 : Int) limit with
  | none => none
  | some oldAuxiliaries =>
    match currentXorSourceProxy (currentXorMaskSourceWeight (rows target).1 : Int) limit with
    | none => none
    | some oldTerms => currentXorSearchProposalLoop rows target maximumWeight limit iteration current best tabu
        oldAuxiliaries oldTerms (sources.sort (·≤·))

/-- The actual list construction exposes source helper results and membership. -/
theorem current_xor_search_proposal_list_member {size : Nat} (rows : CurrentXorSearchRows size)
    (target : Fin size) (maximumWeight : Nat) (limit : Option Int) (iteration : Int)
    (current best : CurrentXorSourceProxyCost) (tabu : Fin size → Fin size → Option Int)
    (sources : Finset (Fin size)) (proposals : List (CurrentXorSearchProposal size))
    (success : currentXorSearchProposalList rows target maximumWeight limit iteration current best tabu sources=
      some proposals) :
    ∃ oldAuxiliaries oldTerms,
      currentXorSourceAuxiliaries (currentXorMaskSourceWeight (rows target).1 : Int) limit=some oldAuxiliaries ∧
      currentXorSourceProxy (currentXorMaskSourceWeight (rows target).1 : Int) limit=some oldTerms ∧
      ∀ chosen,chosen∈proposals ↔ ∃ source∈sources,
        currentXorSearchProposalOne rows target maximumWeight limit iteration current best tabu
          oldAuxiliaries oldTerms source=some (some chosen) := by
  unfold currentXorSearchProposalList at success
  cases auxiliary : currentXorSourceAuxiliaries (currentXorMaskSourceWeight (rows target).1 : Int) limit with
  | none => simp only [auxiliary] at success; cases success
  | some auxiliaries =>
    cases proxy : currentXorSourceProxy (currentXorMaskSourceWeight (rows target).1 : Int) limit with
    | none => simp only [auxiliary,proxy] at success; cases success
    | some terms =>
      simp only [auxiliary,proxy] at success
      refine ⟨auxiliaries,terms,rfl,rfl,?_⟩
      intro chosen
      simpa only [Finset.mem_sort] using current_xor_search_proposal_loop_member rows target
        maximumWeight limit iteration current best tabu auxiliaries terms (sources.sort (·≤·)) proposals chosen success

def currentXorSearchSelectProposal {size : Nat} (rows : CurrentXorSearchRows size)
    (target : Fin size) (maximumWeight : Nat) (limit : Option Int) (iteration : Int)
    (current best : CurrentXorSourceProxyCost) (tabu : Fin size → Fin size → Option Int)
    (sources : Finset (Fin size)) : Option (Option (CurrentXorSearchProposal size)) :=
  (currentXorSearchProposalList rows target maximumWeight limit iteration current best tabu sources).map
    currentXorSearchProposalMin

/-- Entire successful source candidate collection → computed proposal list →
    exact tuple minimum derives the original row-equation equivalence. No
    chosen-source/proxy/minimum/semantic-preservation oracle is supplied. -/
theorem current_xor_search_selected_proposal_semantics {size : Nat}
    (names : List String) (distinct : names.Nodup) (rows : CurrentXorSearchRows size)
    (target : Fin size) (maximumWeight : Nat) (limit : Option Int) (iteration candidates : Int)
    (current best : CurrentXorSourceProxyCost) (tabu : Fin size → Fin size → Option Int)
    (reads remaining : List CurrentXorSearchCandidateRead) (sources : Finset (Fin size)) (attempts : Nat)
    (collected : currentXorSearchCandidateCollect rows target (currentXorSearchIncidence rows)
      candidates reads=.ok (sources,attempts,remaining))
    (chosen : CurrentXorSearchProposal size)
    (selected : currentXorSearchSelectProposal rows target maximumWeight limit iteration current best tabu sources=
      some (some chosen)) :
    chosen.2.1∈sources ∧ chosen.2.1≠target ∧ chosen.2.2=(rows target).1 ^^^ (rows chosen.2.1).1 ∧
      chosen.2.2≠0 ∧ currentXorMaskSourceWeight chosen.2.2≤maximumWeight ∧
      (∃ bit,(rows target).1.testBit bit=true ∧ chosen.2.1∈currentXorSearchIncidence rows bit) ∧
      ∀ value,CurrentXorSearchTruth names (currentXorSearchRowWrite rows target chosen.2.1) value ↔
        CurrentXorSearchTruth names rows value := by
  unfold currentXorSearchSelectProposal at selected
  cases listed : currentXorSearchProposalList rows target maximumWeight limit iteration current best tabu sources with
  | none => simp only [listed,Option.map_none] at selected; cases selected
  | some proposals =>
    have minimum : currentXorSearchProposalMin proposals=some chosen := by
      simpa only [listed,Option.map_some,Option.some.injEq] using selected
    have member := (current_xor_search_proposal_min_correct proposals chosen minimum).1
    obtain ⟨oldAuxiliaries,oldTerms,_,_,membership⟩ :=
      current_xor_search_proposal_list_member rows target maximumWeight limit iteration current best tabu
        sources proposals listed
    obtain ⟨source,inside,accepted⟩ := (membership chosen).mp member
    obtain ⟨same,row,nonzero,bounded,_,_⟩ := current_xor_search_proposal_one_sound rows target
      maximumWeight limit iteration current best tabu oldAuxiliaries oldTerms source chosen accepted
    have sound := (current_xor_search_candidate_collect_invariants rows target candidates reads remaining
      sources attempts collected).1
    obtain ⟨different,bit,targetBit,sourceBit⟩ := sound source inside
    rw [same]
    refine ⟨inside,different,row,nonzero,bounded,⟨bit,targetBit,?_⟩,?_⟩
    · exact (current_xor_search_incidence_member rows bit source).mpr sourceBit
    · intro value
      exact current_xor_search_row_write_truth names distinct rows target source different value


/-- Equal minimal values do not depend on a supplied set-iteration order. -/
theorem current_xor_search_proposal_order_eq {size : Nat}
    (left right : CurrentXorSearchProposal size)
    (noLeft : currentXorSearchProposalLess left right=false)
    (noRight : currentXorSearchProposalLess right left=false) : left=right := by
  simp only [currentXorSearchProposalLess,decide_eq_false_iff_not] at noLeft noRight
  apply Prod.ext
  · apply Prod.ext
    · omega
    · apply Prod.ext <;> omega
  · apply Prod.ext
    · apply Fin.ext
      omega
    · omega

/-- Complete tuple-min value is invariant under any enumeration with the
    same members. This is an intrinsic algorithm theorem, not an assertion
    that Python emits a particular set order or an assumed runtime permutation. -/
theorem current_xor_search_proposal_min_value {size : Nat}
    (left right : List (CurrentXorSearchProposal size))
    (sameMembers : ∀ proposal,proposal∈left ↔ proposal∈right)
    (leftChosen rightChosen : CurrentXorSearchProposal size)
    (leftRun : currentXorSearchProposalMin left=some leftChosen)
    (rightRun : currentXorSearchProposalMin right=some rightChosen) : leftChosen=rightChosen := by
  obtain ⟨leftMember,leftMinimal⟩ := current_xor_search_proposal_min_correct left leftChosen leftRun
  obtain ⟨rightMember,rightMinimal⟩ := current_xor_search_proposal_min_correct right rightChosen rightRun
  exact current_xor_search_proposal_order_eq leftChosen rightChosen
    (rightMinimal leftChosen ((sameMembers leftChosen).mp leftMember))
    (leftMinimal rightChosen ((sameMembers rightChosen).mpr rightMember))

end CryptoQUBO
