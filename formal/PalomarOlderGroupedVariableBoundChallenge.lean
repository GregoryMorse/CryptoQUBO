module
public import Std

/-! The greedy shared-pair compiler adds one auxiliary per chunk,
with at most as many chunks as input clauses. The order and tie rule in
the grouping algorithm are part of the construction. -/

@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

structure PairIncidenceRow (α κ : Type) where
  payload : α
  first : κ
  rest : List κ

variable {α κ : Type} [BEq κ]

variable {α κ : Type} [BEq κ]

def pairIncidenceKeys (r : PairIncidenceRow α κ) : List κ := r.first::r.rest

def pairIncidenceHit (p : κ) (r : PairIncidenceRow α κ) : Bool :=
  (pairIncidenceKeys r).contains p

def pairIncidenceCandidates (rs : List (PairIncidenceRow α κ)) : List κ :=
  rs.flatMap pairIncidenceKeys

def pairIncidenceTake (rs : List (PairIncidenceRow α κ)) (p : κ) :
    List (PairIncidenceRow α κ) := rs.filter (pairIncidenceHit p)

def pairIncidenceLeave (rs : List (PairIncidenceRow α κ)) (p : κ) :
    List (PairIncidenceRow α κ) := rs.filter (fun r => !pairIncidenceHit p r)

def pairIncidenceFrequency (rs : List (PairIncidenceRow α κ)) (p : κ) : Nat :=
  (pairIncidenceTake rs p).length

def pairIncidenceBestFrom (rs : List (PairIncidenceRow α κ)) :
    κ → List κ → κ
  | best,[] => best
  | best,p::ps =>
    pairIncidenceBestFrom rs
      (if pairIncidenceFrequency rs best<pairIncidenceFrequency rs p then p else best) ps

def pairIncidenceChosen (r : PairIncidenceRow α κ)
    (rs : List (PairIncidenceRow α κ)) : κ :=
  pairIncidenceBestFrom (r::rs) r.first (pairIncidenceCandidates (r::rs))

theorem pair_incidence_first_hit [LawfulBEq κ] (r : PairIncidenceRow α κ) :
    pairIncidenceHit r.first r=true := by
  simp [pairIncidenceHit,pairIncidenceKeys]

theorem pair_incidence_best_score_lower (rs : List (PairIncidenceRow α κ))
    (best : κ) (ps : List κ) :
    pairIncidenceFrequency rs best≤
      pairIncidenceFrequency rs (pairIncidenceBestFrom rs best ps) := by
  induction ps generalizing best with
  | nil => exact Nat.le_refl _
  | cons p ps ih =>
    simp only [pairIncidenceBestFrom]
    by_cases h : pairIncidenceFrequency rs best<pairIncidenceFrequency rs p
    · rw [ite_eq_left h]
      exact Nat.le_trans (Nat.le_of_lt h) (ih p)
    · rw [ite_eq_right h]
      exact ih best

theorem pair_incidence_partition_lengths (rs : List (PairIncidenceRow α κ))
    (p : κ) :
    (pairIncidenceTake rs p).length+(pairIncidenceLeave rs p).length=rs.length := by
  induction rs with
  | nil => rfl
  | cons r rs ih =>
    cases h : pairIncidenceHit p r <;>
      simp [pairIncidenceTake,pairIncidenceLeave,h] at ih ⊢ <;> omega

theorem pair_incidence_first_frequency_positive [LawfulBEq κ] (r : PairIncidenceRow α κ)
    (rs : List (PairIncidenceRow α κ)) :
    0<pairIncidenceFrequency (r::rs) r.first := by
  apply List.length_pos_of_mem
  exact List.mem_filter.mpr ⟨by simp,pair_incidence_first_hit r⟩

theorem pair_incidence_chosen_positive [LawfulBEq κ] (r : PairIncidenceRow α κ)
    (rs : List (PairIncidenceRow α κ)) :
    0<pairIncidenceFrequency (r::rs) (pairIncidenceChosen r rs) := by
  have hp := pair_incidence_first_frequency_positive r rs
  have hm := pair_incidence_best_score_lower (r::rs) r.first
    (pairIncidenceCandidates (r::rs))
  exact Nat.lt_of_lt_of_le hp hm

theorem pair_incidence_chosen_remainder_smaller [LawfulBEq κ] (r : PairIncidenceRow α κ)
    (rs : List (PairIncidenceRow α κ)) :
    (pairIncidenceLeave (r::rs) (pairIncidenceChosen r rs)).length<(r::rs).length := by
  have hp := pair_incidence_chosen_positive r rs
  have hs := pair_incidence_partition_lengths (r::rs) (pairIncidenceChosen r rs)
  unfold pairIncidenceFrequency at hp
  omega

def pairIncidenceGreedyFuel : Nat → List (PairIncidenceRow α κ) →
    List (κ × List (PairIncidenceRow α κ))
  | 0,_ => []
  | _+1,[] => []
  | fuel+1,r::rs =>
    let p := pairIncidenceChosen r rs
    (p,pairIncidenceTake (r::rs) p)::
      pairIncidenceGreedyFuel fuel (pairIncidenceLeave (r::rs) p)

def pairIncidenceGreedy (rs : List (PairIncidenceRow α κ)) :
    List (κ × List (PairIncidenceRow α κ)) := pairIncidenceGreedyFuel rs.length rs

theorem pair_incidence_greedy_group_bound [LawfulBEq κ] (fuel : Nat)
    (rs : List (PairIncidenceRow α κ)) :
    (pairIncidenceGreedyFuel fuel rs).length≤rs.length := by
  induction fuel generalizing rs with
  | zero => simp [pairIncidenceGreedyFuel]
  | succ fuel ih =>
    cases rs with
    | nil => simp [pairIncidenceGreedyFuel]
    | cons r rs =>
      have hl := pair_incidence_chosen_remainder_smaller r rs
      have hi := ih (pairIncidenceLeave (r::rs) (pairIncidenceChosen r rs))
      simp only [List.length_cons] at hl
      simp only [pairIncidenceGreedyFuel,List.length_cons]
      omega

def ternaryPairIncidenceRow (payload : α) (ab ac bc : κ) : PairIncidenceRow α κ :=
  ⟨payload,ab,[ac,bc]⟩

omit [BEq κ] in

abbrev GroupedLiteral (n : Nat) := Fin n × Bool

abbrev GroupedLiteralPair (n : Nat) := GroupedLiteral n × GroupedLiteral n

structure GroupedTernaryClause (n : Nat) where
  first : GroupedLiteral n
  second : GroupedLiteral n
  third : GroupedLiteral n
  weight : Int

def groupedLiteralCode {n : Nat} (literal : GroupedLiteral n) : Nat :=
  2*literal.1.val+(if literal.2 then 1 else 0)

def groupedCanonicalPair {n : Nat} (a b : GroupedLiteral n) : GroupedLiteralPair n :=
  if groupedLiteralCode a≤groupedLiteralCode b then (a,b) else (b,a)

def groupedClauseIncidence {n : Nat} (c : GroupedTernaryClause n) :
    PairIncidenceRow (GroupedTernaryClause n) (GroupedLiteralPair n) :=
  ternaryPairIncidenceRow c (groupedCanonicalPair c.first c.second)
    (groupedCanonicalPair c.first c.third) (groupedCanonicalPair c.second c.third)

def groupedClauseInputRows {n : Nat} (cs : List (GroupedTernaryClause n)) :
    List (PairIncidenceRow (GroupedTernaryClause n) (GroupedLiteralPair n)) :=
  cs.map groupedClauseIncidence

def groupedGreedyChunks {n : Nat} (cs : List (GroupedTernaryClause n)) :
    List (GroupedLiteralPair n ×
      List (PairIncidenceRow (GroupedTernaryClause n) (GroupedLiteralPair n))) :=
  pairIncidenceGreedy (groupedClauseInputRows cs)

theorem grouped_greedy_auxiliary_bound {n : Nat} (cs : List (GroupedTernaryClause n)) :
    (groupedGreedyChunks cs).length≤cs.length := by
  have h := pair_incidence_greedy_group_bound
    (groupedClauseInputRows cs).length (groupedClauseInputRows cs)
  simpa only [groupedGreedyChunks,pairIncidenceGreedy,groupedClauseInputRows,
    List.length_map] using h

theorem grouped_greedy_variable_bound {n : Nat} (cs : List (GroupedTernaryClause n)) :
    n+(groupedGreedyChunks cs).length≤n+cs.length :=
  Nat.add_le_add_left (grouped_greedy_auxiliary_bound cs) n

abbrev GroupedChunk (n : Nat) := GroupedLiteralPair n ×
  List (PairIncidenceRow (GroupedTernaryClause n) (GroupedLiteralPair n))

abbrev groupedChunksAuxiliaryCount {n : Nat} : List (GroupedChunk n) → Nat
  | [] => 0
  | _::chunks => 1+groupedChunksAuxiliaryCount chunks

theorem grouped_chunks_auxiliary_count {n : Nat} (chunks : List (GroupedChunk n)) :
    groupedChunksAuxiliaryCount chunks=chunks.length := by
  induction chunks with
  | nil => rfl
  | cons chunk chunks ih => simp [groupedChunksAuxiliaryCount,ih,Nat.add_comm]

theorem grouped_greedy_compiler_variable_bound {n : Nat} (cs : List (GroupedTernaryClause n)) :
    n+groupedChunksAuxiliaryCount (groupedGreedyChunks cs)≤n+cs.length := by
  rw [grouped_chunks_auxiliary_count]
  exact grouped_greedy_variable_bound cs

end CryptoQUBO
