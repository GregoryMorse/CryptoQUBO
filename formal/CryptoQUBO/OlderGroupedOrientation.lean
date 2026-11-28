module
public import CryptoQUBO.OlderClauseSharing
public import CryptoQUBO.OlderGreedyGrouping
@[expose] public section
namespace CryptoQUBO

abbrev GroupedLiteral (n : Nat) := Fin n × Bool
abbrev GroupedLiteralPair (n : Nat) := GroupedLiteral n × GroupedLiteral n

structure GroupedTernaryClause (n : Nat) where
  first : GroupedLiteral n
  second : GroupedLiteral n
  third : GroupedLiteral n
  weight : Int

def groupedLiteralEval {n : Nat} (literal : GroupedLiteral n) (x : Assignment n) : Bool :=
  Bool.xor (x literal.1) literal.2

def groupedClauseHolds {n : Nat} (c : GroupedTernaryClause n) (x : Assignment n) : Bool :=
  (groupedLiteralEval c.first x || groupedLiteralEval c.second x) ||
    groupedLiteralEval c.third x

def groupedLiteralCode {n : Nat} (literal : GroupedLiteral n) : Nat :=
  2*literal.1.val+(if literal.2 then 1 else 0)

def groupedCanonicalPair {n : Nat} (a b : GroupedLiteral n) : GroupedLiteralPair n :=
  if groupedLiteralCode a≤groupedLiteralCode b then (a,b) else (b,a)

def groupedClauseIncidence {n : Nat} (c : GroupedTernaryClause n) :
    PairIncidenceRow (GroupedTernaryClause n) (GroupedLiteralPair n) :=
  ternaryPairIncidenceRow c (groupedCanonicalPair c.first c.second)
    (groupedCanonicalPair c.first c.third) (groupedCanonicalPair c.second c.third)

theorem grouped_clause_candidate_pairs {n : Nat} (c : GroupedTernaryClause n) :
    pairIncidenceKeys (groupedClauseIncidence c)=
      [groupedCanonicalPair c.first c.second,groupedCanonicalPair c.first c.third,
        groupedCanonicalPair c.second c.third] := rfl

theorem grouped_clause_incidence_payload {n : Nat} (c : GroupedTernaryClause n) :
    (groupedClauseIncidence c).payload=c := rfl

theorem grouped_canonical_pair_disjunction {n : Nat}
    (a b : GroupedLiteral n) (x : Assignment n) :
    (groupedLiteralEval (groupedCanonicalPair a b).1 x ||
      groupedLiteralEval (groupedCanonicalPair a b).2 x)=
      (groupedLiteralEval a x || groupedLiteralEval b x) := by
  unfold groupedCanonicalPair
  split
  · rfl
  · exact Bool.or_comm _ _

def groupedPairRemainingLiteral {n : Nat} (c : GroupedTernaryClause n)
    (p : GroupedLiteralPair n) : GroupedLiteral n :=
  if p=groupedCanonicalPair c.first c.second then c.third
  else if p=groupedCanonicalPair c.first c.third then c.second
  else c.first

theorem grouped_pair_orientation_predicate {n : Nat}
    (c : GroupedTernaryClause n) (p : GroupedLiteralPair n)
    (hp : p∈pairIncidenceKeys (groupedClauseIncidence c)) (x : Assignment n) :
    ((groupedLiteralEval p.1 x || groupedLiteralEval p.2 x) ||
      groupedLiteralEval (groupedPairRemainingLiteral c p) x)=groupedClauseHolds c x := by
  rw [grouped_clause_candidate_pairs] at hp
  by_cases hfirst : p=groupedCanonicalPair c.first c.second
  · subst p
    rw [groupedPairRemainingLiteral,ite_eq_left rfl,grouped_canonical_pair_disjunction]
    rfl
  · by_cases hsecond : p=groupedCanonicalPair c.first c.third
    · subst p
      rw [groupedPairRemainingLiteral,ite_eq_right hfirst,ite_eq_left rfl,
        grouped_canonical_pair_disjunction]
      simp only [groupedClauseHolds]
      cases groupedLiteralEval c.first x <;> cases groupedLiteralEval c.second x <;>
        cases groupedLiteralEval c.third x <;> rfl
    · have hthird : p=groupedCanonicalPair c.second c.third := by
        simpa only [List.mem_cons,List.mem_nil_iff,or_false,hfirst,hsecond,false_or] using hp
      subst p
      rw [groupedPairRemainingLiteral,ite_eq_right hfirst,ite_eq_right hsecond,
        grouped_canonical_pair_disjunction]
      simp only [groupedClauseHolds]
      cases groupedLiteralEval c.first x <;> cases groupedLiteralEval c.second x <;>
        cases groupedLiteralEval c.third x <;> rfl

def groupedSharedSignTag (a b c : Bool) : Fin 8 :=
  match a,b,c with
  | false,false,false => 0
  | false,false,true => 1
  | false,true,false => 2
  | true,false,false => 3
  | false,true,true => 4
  | true,false,true => 5
  | true,true,false => 6
  | true,true,true => 7

theorem grouped_shared_sign_tag_predicate (a b c xa xb xc : Bool) :
    olderSharedSelectedPredicate (groupedSharedSignTag a b c) xa xb xc=
      ((Bool.xor xa a || Bool.xor xb b) || Bool.xor xc c) := by
  have h : ∀ a b c xa xb xc : Bool,
    olderSharedSelectedPredicate (groupedSharedSignTag a b c) xa xb xc=
      ((Bool.xor xa a || Bool.xor xb b) || Bool.xor xc c) := by decide
  exact h a b c xa xb xc

def groupedPairSharedClause {n : Nat} (c : GroupedTernaryClause n)
    (p : GroupedLiteralPair n) : SharedTernaryClause n :=
  { tag := groupedSharedSignTag p.1.2 p.2.2 (groupedPairRemainingLiteral c p).2
    third := (groupedPairRemainingLiteral c p).1
    weight := c.weight }

theorem grouped_pair_shared_weight {n : Nat} (c : GroupedTernaryClause n)
    (p : GroupedLiteralPair n) : (groupedPairSharedClause c p).weight=c.weight := rfl

theorem grouped_pair_shared_predicate {n : Nat}
    (c : GroupedTernaryClause n) (p : GroupedLiteralPair n)
    (hp : p∈pairIncidenceKeys (groupedClauseIncidence c)) (x : Assignment n) :
    olderSharedSelectedPredicate (groupedPairSharedClause c p).tag
      (x p.1.1) (x p.2.1) (x (groupedPairSharedClause c p).third)=
        groupedClauseHolds c x := by
  rw [groupedPairSharedClause,grouped_shared_sign_tag_predicate]
  exact grouped_pair_orientation_predicate c p hp x

def groupedClauseUnitCost {n : Nat} (c : GroupedTernaryClause n) (x : Assignment n) : Int :=
  if groupedClauseHolds c x then 0 else 1

theorem grouped_pair_shared_unit_cost {n : Nat}
    (c : GroupedTernaryClause n) (p : GroupedLiteralPair n)
    (hp : p∈pairIncidenceKeys (groupedClauseIncidence c)) (x : Assignment n) :
    sharedClauseCost p.1.1 p.2.1 x (groupedPairSharedClause c p)=
      groupedClauseUnitCost c x := by
  unfold sharedClauseCost groupedClauseUnitCost
  rw [grouped_pair_shared_predicate c p hp x]

def groupedClauseInputRows {n : Nat} (cs : List (GroupedTernaryClause n)) :
    List (PairIncidenceRow (GroupedTernaryClause n) (GroupedLiteralPair n)) :=
  cs.map groupedClauseIncidence

def groupedGreedyChunks {n : Nat} (cs : List (GroupedTernaryClause n)) :
    List (GroupedLiteralPair n ×
      List (PairIncidenceRow (GroupedTernaryClause n) (GroupedLiteralPair n))) :=
  pairIncidenceGreedy (groupedClauseInputRows cs)

theorem grouped_greedy_chunk_compatibility {n : Nat}
    (cs : List (GroupedTernaryClause n)) (p : GroupedLiteralPair n)
    (rows : List (PairIncidenceRow (GroupedTernaryClause n) (GroupedLiteralPair n)))
    (hg : (p,rows)∈groupedGreedyChunks cs) :
    rows≠[] ∧ ∀ r∈rows,r∈groupedClauseInputRows cs ∧
      p∈pairIncidenceKeys r := by
  obtain ⟨hn,hr⟩ := pair_incidence_greedy_group_sound
    (groupedClauseInputRows cs).length (groupedClauseInputRows cs) p rows hg
  refine ⟨hn,?_⟩
  intro r hmem
  obtain ⟨hin,hh⟩ := hr r hmem
  exact ⟨hin,(pair_incidence_hit_iff p r).mp hh⟩

theorem grouped_greedy_chunk_row_original {n : Nat}
    (cs : List (GroupedTernaryClause n))
    (r : PairIncidenceRow (GroupedTernaryClause n) (GroupedLiteralPair n))
    (hr : r∈groupedClauseInputRows cs) :
    r=groupedClauseIncidence r.payload ∧ r.payload∈cs := by
  obtain ⟨c,hc,he⟩ := List.mem_map.mp hr
  subst r
  exact ⟨rfl,hc⟩

theorem grouped_greedy_auxiliary_bound {n : Nat} (cs : List (GroupedTernaryClause n)) :
    (groupedGreedyChunks cs).length≤cs.length := by
  have h := pair_incidence_greedy_group_bound
    (groupedClauseInputRows cs).length (groupedClauseInputRows cs)
  simpa only [groupedGreedyChunks,pairIncidenceGreedy,groupedClauseInputRows,
    List.length_map] using h

theorem grouped_greedy_variable_bound {n : Nat} (cs : List (GroupedTernaryClause n)) :
    n+(groupedGreedyChunks cs).length≤n+cs.length :=
  Nat.add_le_add_left (grouped_greedy_auxiliary_bound cs) n

def groupedOriginalCost {n : Nat} (cs : List (GroupedTernaryClause n))
    (x : Assignment n) : Int :=
  (cs.map (fun c => c.weight*groupedClauseUnitCost c x)).sum

theorem grouped_greedy_cost_partition {n : Nat} (cs : List (GroupedTernaryClause n))
    (x : Assignment n) :
    ((groupedGreedyChunks cs).map (fun chunk =>
      pairIncidenceValueSum (fun c => c.weight*groupedClauseUnitCost c x) chunk.2)).sum=
      groupedOriginalCost cs x := by
  have h := pair_incidence_greedy_value_preserved
    (groupedClauseInputRows cs).length (groupedClauseInputRows cs) (Nat.le_refl _)
    (fun c => c.weight*groupedClauseUnitCost c x)
  have hpayload : pairIncidenceValueSum
      (fun c => c.weight*groupedClauseUnitCost c x) (groupedClauseInputRows cs)=
      groupedOriginalCost cs x := by
    unfold pairIncidenceValueSum groupedClauseInputRows groupedOriginalCost
    rw [List.map_map]
    rfl
  exact h.trans hpayload

end CryptoQUBO
