module
public import CryptoQUBO.IndexedClauses
public import CryptoQUBO.Composition
@[expose] public section
namespace CryptoQUBO

structure WeightedIndexedClause (n : Nat) where
  literals : List (IndexedClauseLiteral n)
  weight : Int

abbrev indexedFamilyAuxiliaryCount {n : Nat} (cs : List (WeightedIndexedClause n)) : Nat :=
  match cs with
  | [] => 0
  | c::cs => indexedClauseAuxiliaryCount c.literals + indexedFamilyAuxiliaryCount cs

def familyLeftWires (n m k : Nat) : Fin (n+m) → Fin (n+(m+k)) :=
  fun i => ⟨i.val,by have hi := i.isLt; omega⟩

def familyTailWires (n m k : Nat) : Fin (n+k) → Fin (n+(m+k)) :=
  fun i => if h : i.val < n then ⟨i.val,by omega⟩ else
    ⟨i.val+m,by have hi := i.isLt; omega⟩

theorem join_assignment_split (n m : Nat) (s : Assignment (n+m)) :
    joinAssignment (fun i => s (inputIndex n m i)) (fun i => s (auxIndex n m i)) = s := by
  funext i
  by_cases hi : i.val < n
  · simp [joinAssignment,hi,inputIndex]
  · simp only [joinAssignment,hi,dite_false,auxIndex]
    apply congrArg s
    apply Fin.ext
    change n+(i.val-n) = i.val
    omega

theorem family_left_wires_assignment (n m k : Nat) (x : Assignment n)
    (s : Assignment m) (t : Assignment k) :
    (fun i => joinAssignment x (joinAssignment s t) (familyLeftWires n m k i)) =
      joinAssignment x s := by
  funext i
  by_cases hi : i.val < n
  · simp [familyLeftWires,joinAssignment,hi]
  · have hin : i.val-n < m := by have hb := i.isLt; omega
    simp [familyLeftWires,joinAssignment,hi,hin]

theorem family_tail_wires_assignment (n m k : Nat) (x : Assignment n)
    (s : Assignment m) (t : Assignment k) :
    (fun i => joinAssignment x (joinAssignment s t) (familyTailWires n m k i)) =
      joinAssignment x t := by
  funext i
  by_cases hi : i.val < n
  · simp [familyTailWires,joinAssignment,hi]
  · have hg : ¬ i.val+m < n := by omega
    have hin : ¬ i.val+m-n < m := by omega
    have he : i.val+m-n-m = i.val-n := by omega
    simp [familyTailWires,joinAssignment,hi,hg,hin,he]

def indexedFamilyTerms {n : Nat} :
    (cs : List (WeightedIndexedClause n)) → List (QTerm (n+indexedFamilyAuxiliaryCount cs))
  | [] => []
  | c::cs =>
    reindexTerms
      (familyLeftWires n (indexedClauseAuxiliaryCount c.literals) (indexedFamilyAuxiliaryCount cs))
      (scaleTerms c.weight (quadraticTermList (indexedClauseQubo c.literals))) ++
    reindexTerms
      (familyTailWires n (indexedClauseAuxiliaryCount c.literals) (indexedFamilyAuxiliaryCount cs))
      (indexedFamilyTerms cs)

def indexedFamilyQubo {n : Nat} (cs : List (WeightedIndexedClause n)) :
    Quadratic (n+indexedFamilyAuxiliaryCount cs) :=
  termsCompile (indexedFamilyTerms cs)

def indexedFamilyCost {n : Nat} (cs : List (WeightedIndexedClause n)) (x : Assignment n) : Int :=
  (cs.map (fun c => c.weight*(if indexedClauseHolds c.literals x then 0 else 1))).sum

theorem indexed_family_cost_cons {n : Nat} (c : WeightedIndexedClause n)
    (cs : List (WeightedIndexedClause n)) (x : Assignment n) :
    indexedFamilyCost (c::cs) x =
      c.weight*(if indexedClauseHolds c.literals x then 0 else 1)+indexedFamilyCost cs x := by
  rfl

theorem indexed_family_terms_join {n : Nat} (c : WeightedIndexedClause n)
    (cs : List (WeightedIndexedClause n)) (x : Assignment n)
    (s : Assignment (indexedClauseAuxiliaryCount c.literals))
    (t : Assignment (indexedFamilyAuxiliaryCount cs)) :
    termsEval (indexedFamilyTerms (c::cs)) (joinAssignment x (joinAssignment s t)) =
      c.weight*(indexedClauseQubo c.literals).eval (joinAssignment x s) +
      termsEval (indexedFamilyTerms cs) (joinAssignment x t) := by
  rw [indexedFamilyTerms,termsEval_append,reindex_terms_eval,reindex_terms_eval,
    family_left_wires_assignment,family_tail_wires_assignment,
    scale_terms_eval,quadratic_term_list_eval]

theorem indexed_family_weighted_cost {n : Nat} (cs : List (WeightedIndexedClause n))
    (hw : ∀ c ∈ cs, 0 ≤ c.weight) :
    RealizesCost
      (fun (x : Assignment n) (s : Assignment (indexedFamilyAuxiliaryCount cs)) =>
        (indexedFamilyQubo cs).eval (joinAssignment x s))
      (indexedFamilyCost cs) := by
  induction cs with
  | nil =>
    refine ⟨?_,?_⟩
    · intro x s; simp [indexedFamilyQubo,indexedFamilyTerms,termsCompile_correct,termsEval,indexedFamilyCost]
    · intro x; exact ⟨(fun _ => false),by
        simp [indexedFamilyQubo,indexedFamilyTerms,termsCompile_correct,termsEval,indexedFamilyCost]⟩
  | cons c cs ih =>
    have hc : 0 ≤ c.weight := hw c (by simp)
    have ht : ∀ d ∈ cs, 0 ≤ d.weight := by intro d hd; exact hw d (by simp [hd])
    have htail := ih ht
    have hhead := indexed_clause_unit_cost c.literals
    refine ⟨?_,?_⟩
    · intro x s
      let a : Assignment (indexedClauseAuxiliaryCount c.literals) :=
        fun i => s (inputIndex (indexedClauseAuxiliaryCount c.literals) (indexedFamilyAuxiliaryCount cs) i)
      let b : Assignment (indexedFamilyAuxiliaryCount cs) :=
        fun i => s (auxIndex (indexedClauseAuxiliaryCount c.literals) (indexedFamilyAuxiliaryCount cs) i)
      have hs : joinAssignment a b = s := join_assignment_split _ _ s
      have hh := Int.mul_le_mul_of_nonneg_left (hhead.lower_bound x a) hc
      have hh' := htail.lower_bound x b
      rw [indexedFamilyQubo,termsCompile_correct,← hs,
        indexed_family_terms_join,indexed_family_cost_cons]
      rw [indexedFamilyQubo,termsCompile_correct] at hh'
      omega
    · intro x
      obtain ⟨a,ha⟩ := hhead.attained x
      obtain ⟨b,hb⟩ := htail.attained x
      refine ⟨joinAssignment a b,?_⟩
      rw [indexedFamilyQubo,termsCompile_correct,indexed_family_terms_join,
        indexed_family_cost_cons,ha]
      rw [indexedFamilyQubo,termsCompile_correct] at hb
      rw [hb]

theorem indexed_family_cost_nonnegative {n : Nat} (cs : List (WeightedIndexedClause n))
    (hw : ∀ c ∈ cs, 0 ≤ c.weight) (x : Assignment n) :
    0 ≤ indexedFamilyCost cs x := by
  apply list_sum_nonnegative
  intro v hv
  obtain ⟨c,hc,he⟩ := List.mem_map.mp hv
  subst v
  apply Int.mul_nonneg (hw c hc)
  split <;> omega

theorem indexed_family_cost_zero_iff {n : Nat} (cs : List (WeightedIndexedClause n))
    (hw : ∀ c ∈ cs, 0 < c.weight) (x : Assignment n) :
    indexedFamilyCost cs x = 0 ↔
      ∀ c ∈ cs, indexedClauseHolds c.literals x = true := by
  have hn : ∀ v ∈ cs.map (fun c => c.weight*(if indexedClauseHolds c.literals x then 0 else 1)), 0 ≤ v := by
    intro v hv
    obtain ⟨c,hc,he⟩ := List.mem_map.mp hv
    subst v
    have hc' := hw c hc
    cases indexedClauseHolds c.literals x <;> simp <;> omega
  have hz := list_sum_zero_iff _ hn
  constructor
  · intro he c hc
    have he' := hz.mp he _ (List.mem_map.mpr ⟨c,hc,rfl⟩)
    have hw' := hw c hc
    cases hp : indexedClauseHolds c.literals x <;> simp [hp] at he' ⊢ <;> omega
  · intro h
    apply hz.mpr
    intro v hv
    obtain ⟨c,hc,he⟩ := List.mem_map.mp hv
    subst v
    simp [h c hc]

theorem indexed_family_sat {n : Nat} (cs : List (WeightedIndexedClause n))
    (hw : ∀ c ∈ cs, 0 < c.weight) :
    Encodes
      (fun (x : Assignment n) (s : Assignment (indexedFamilyAuxiliaryCount cs)) =>
        (indexedFamilyQubo cs).eval (joinAssignment x s))
      (fun x => ∀ c ∈ cs, indexedClauseHolds c.literals x = true) := by
  have hw' : ∀ c ∈ cs, 0 ≤ c.weight := by
    intro c hc; have := hw c hc; omega
  have he := indexed_family_weighted_cost cs hw'
  refine ⟨?_,?_⟩
  · intro x s
    change 0 ≤ (indexedFamilyQubo cs).eval (joinAssignment x s)
    have hn := indexed_family_cost_nonnegative cs hw' x
    have hl := he.lower_bound x s
    omega
  · intro x
    constructor
    · rintro ⟨s,hs⟩
      have hn := indexed_family_cost_nonnegative cs hw' x
      have hl := he.lower_bound x s
      exact (indexed_family_cost_zero_iff cs hw x).mp (by omega)
    · intro hx
      obtain ⟨s,hs⟩ := he.attained x
      exact ⟨s,by rw [hs,(indexed_family_cost_zero_iff cs hw x).mpr hx]⟩



theorem indexed_family_auxiliary_count {n : Nat} (cs : List (WeightedIndexedClause n)) :
    indexedFamilyAuxiliaryCount cs =
      (cs.map (fun c => (c.literals.length-1).log2)).sum := by
  induction cs with
  | nil => rfl
  | cons c cs ih => simp [indexedFamilyAuxiliaryCount,indexedClauseAuxiliaryCount,ih]

theorem realizes_cost_global_minimum_iff {X A : Type} (energy : X → A → Int)
    (cost : X → Int) (h : RealizesCost energy cost) (x : X) (a : A) :
    (∀ y b, energy x a ≤ energy y b) ↔
      energy x a = cost x ∧ ∀ y, cost x ≤ cost y := by
  constructor
  · intro hg
    obtain ⟨b,hb⟩ := h.attained x
    have hl := h.lower_bound x a
    have hu := hg x b
    rw [hb] at hu
    have he : energy x a = cost x := by omega
    refine ⟨he,?_⟩
    intro y
    obtain ⟨c,hc⟩ := h.attained y
    have hi := hg y c
    rwa [he,hc] at hi
  · rintro ⟨he,hg⟩ y b
    have hl := h.lower_bound y b
    have hi := hg y
    omega

theorem indexed_family_global_minimum_iff {n : Nat}
    (cs : List (WeightedIndexedClause n)) (hw : ∀ c ∈ cs, 0 ≤ c.weight)
    (x : Assignment n) (s : Assignment (indexedFamilyAuxiliaryCount cs)) :
    (∀ y t, (indexedFamilyQubo cs).eval (joinAssignment x s) ≤
      (indexedFamilyQubo cs).eval (joinAssignment y t)) ↔
      (indexedFamilyQubo cs).eval (joinAssignment x s) = indexedFamilyCost cs x ∧
      ∀ y, indexedFamilyCost cs x ≤ indexedFamilyCost cs y :=
  realizes_cost_global_minimum_iff _ _ (indexed_family_weighted_cost cs hw) x s

end CryptoQUBO
