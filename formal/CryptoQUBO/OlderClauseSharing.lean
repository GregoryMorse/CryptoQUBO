module
public import CryptoQUBO.OlderSharedSelection
public import CryptoQUBO.SharedWeighted
public import CryptoQUBO.QuadraticTransport
@[expose] public section
namespace CryptoQUBO

structure SharedTernaryClause (n : Nat) where
  tag : Fin 8
  third : Fin n
  weight : Int

def extendSharedAssignment {n : Nat} (x : Assignment n) (s : Bool) : Assignment (n+1) :=
  fun i => if h : i.val < n then x ⟨i.val,h⟩ else s

def sharedClauseIndex {n : Nat} (a b c : Fin n) : Fin 4 → Fin (n+1) :=
  fun i => if i.val = 0 then a.castSucc else if i.val = 1 then b.castSucc
    else if i.val = 2 then c.castSucc else Fin.last n

theorem shared_clause_assignment {n : Nat} (a b c : Fin n)
    (x : Assignment n) (s : Bool) :
    (fun i => extendSharedAssignment x s (sharedClauseIndex a b c i)) =
      ternaryAuxiliaryAssignment (x a) (x b) (x c) s := by
  funext i
  have hi : i.val = 0 ∨ i.val = 1 ∨ i.val = 2 ∨ i.val = 3 := by omega
  rcases hi with h | h | h | h <;>
    simp [sharedClauseIndex,extendSharedAssignment,ternaryAuxiliaryAssignment,h]

def sharedClauseEnergy {n : Nat} (a b : Fin n) (x : Assignment n)
    (c : SharedTernaryClause n) (s : Bool) : Int :=
  (olderSharedSelectedQubo c.tag).eval
    (ternaryAuxiliaryAssignment (x a) (x b) (x c.third) s)

def sharedClauseCost {n : Nat} (a b : Fin n) (x : Assignment n)
    (c : SharedTernaryClause n) : Int :=
  if olderSharedSelectedPredicate c.tag (x a) (x b) (x c.third) then 0 else 1

def sharedClauseTerms {n : Nat} (a b : Fin n) (c : SharedTernaryClause n) :
    List (QTerm (n+1)) :=
  scaleTerms c.weight
    (reindexTerms (sharedClauseIndex a b c.third) (olderSharedSelectedTerms c.tag))

def sharedClauseFamilyQubo {n : Nat} (a b : Fin n) (cs : List (SharedTernaryClause n)) :
    Quadratic (n+1) :=
  termsCompile (cs.flatMap (sharedClauseTerms a b))

theorem shared_clause_terms_correct {n : Nat} (a b : Fin n)
    (c : SharedTernaryClause n) (x : Assignment n) (s : Bool) :
    termsEval (sharedClauseTerms a b c) (extendSharedAssignment x s) =
      c.weight * sharedClauseEnergy a b x c s := by
  simp only [sharedClauseTerms,scale_terms_eval,reindex_terms_eval]
  rw [shared_clause_assignment]
  simp only [sharedClauseEnergy,olderSharedSelectedQubo,termsCompile_correct]

theorem shared_clause_family_qubo_correct {n : Nat} (a b : Fin n)
    (cs : List (SharedTernaryClause n)) (x : Assignment n) (s : Bool) :
    (sharedClauseFamilyQubo a b cs).eval (extendSharedAssignment x s) =
      sharedWeightedEnergy SharedTernaryClause.weight (sharedClauseEnergy a b) cs x s := by
  simp only [sharedClauseFamilyQubo,termsCompile_correct,flatmap_terms_eval,
    shared_clause_terms_correct,sharedWeightedEnergy]

/-- One NIMPLY auxiliary preserves arbitrary nonnegative weighted clause costs. -/
theorem older_shared_pair_weighted_maxsat {n : Nat} (a b : Fin n)
    (cs : List (SharedTernaryClause n)) (hw : ∀ c ∈ cs, 0 ≤ c.weight) :
    RealizesCost
      (fun x s => (sharedClauseFamilyQubo a b cs).eval (extendSharedAssignment x s))
      (sharedWeightedCost SharedTernaryClause.weight (sharedClauseCost a b) cs) := by
  have h := shared_weighted_realizes_cost SharedTernaryClause.weight
    (sharedClauseEnergy a b) (sharedClauseCost a b)
    (fun x => x a && !x b) cs hw
    (fun c _ x s => (older_shared_selected_cost c.tag (x a) (x b) (x c.third) s).1)
    (fun c _ x => (older_shared_selected_cost c.tag (x a) (x b) (x c.third) false).2)
  simpa only [shared_clause_family_qubo_correct] using h

/-- Positive weights make zero energy equivalent to satisfying every clause. -/
theorem older_shared_pair_sat {n : Nat} (a b : Fin n)
    (cs : List (SharedTernaryClause n)) (hw : ∀ c ∈ cs, 0 < c.weight) :
    Encodes
      (fun x s => (sharedClauseFamilyQubo a b cs).eval (extendSharedAssignment x s))
      (fun x => ∀ c ∈ cs, olderSharedSelectedPredicate c.tag (x a) (x b) (x c.third) = true) := by
  have hc := older_shared_pair_weighted_maxsat a b cs (fun c h => by have := hw c h; omega)
  have hn : ∀ x, 0 ≤ sharedWeightedCost SharedTernaryClause.weight (sharedClauseCost a b) cs x := by
    intro x
    apply list_sum_nonnegative
    intro value hv
    obtain ⟨c,hc,hvalue⟩ := List.mem_map.mp hv
    subst value
    apply Int.mul_nonneg
    · have := hw c hc
      omega
    · unfold sharedClauseCost
      split <;> omega
  have hz : ∀ x, sharedWeightedCost SharedTernaryClause.weight (sharedClauseCost a b) cs x = 0 ↔
      ∀ c ∈ cs, olderSharedSelectedPredicate c.tag (x a) (x b) (x c.third) = true := by
    intro x
    have hnm : ∀ v ∈ cs.map (fun c => c.weight * sharedClauseCost a b x c), 0 ≤ v := by
      intro v hv
      obtain ⟨c,hc,hvalue⟩ := List.mem_map.mp hv
      subst v
      apply Int.mul_nonneg
      · have := hw c hc
        omega
      · unfold sharedClauseCost
        split <;> omega
    have hsum := list_sum_zero_iff (cs.map (fun c => c.weight * sharedClauseCost a b x c)) hnm
    constructor
    · intro hzero c hc
      have hp0 := hsum.mp hzero (c.weight * sharedClauseCost a b x c)
        (List.mem_map.mpr ⟨c,hc,rfl⟩)
      have hwc := hw c hc
      cases hp : olderSharedSelectedPredicate c.tag (x a) (x b) (x c.third) <;>
        simp [sharedClauseCost,hp] at hp0 ⊢ <;> omega
    · intro hp
      apply hsum.mpr
      intro v hv
      obtain ⟨c,hc,hvalue⟩ := List.mem_map.mp hv
      subst v
      simp [sharedClauseCost,hp c hc]
  refine ⟨?_,?_⟩
  · intro x s
    change 0 ≤ (sharedClauseFamilyQubo a b cs).eval (extendSharedAssignment x s)
    have := hc.lower_bound x s
    have := hn x
    omega
  · intro x
    constructor
    · rintro ⟨s,hs⟩
      have := hc.lower_bound x s
      have := hn x
      exact (hz x).mp (by omega)
    · intro hp
      obtain ⟨s,hs⟩ := hc.attained x
      exact ⟨s,by rw [hs,(hz x).mpr hp]⟩

end CryptoQUBO
