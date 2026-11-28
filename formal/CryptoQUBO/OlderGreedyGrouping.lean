module
public import CryptoQUBO.Basic
@[expose] public section
namespace CryptoQUBO

structure PairIncidenceRow (α κ : Type) where
  payload : α
  first : κ
  rest : List κ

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

theorem pair_incidence_hit_iff [LawfulBEq κ] (p : κ) (r : PairIncidenceRow α κ) :
    pairIncidenceHit p r=true ↔ p∈pairIncidenceKeys r := by
  exact List.contains_iff_mem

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

theorem pair_incidence_best_score_member (rs : List (PairIncidenceRow α κ))
    (best : κ) (ps : List κ) (p : κ) (hp : p∈ps) :
    pairIncidenceFrequency rs p≤
      pairIncidenceFrequency rs (pairIncidenceBestFrom rs best ps) := by
  induction ps generalizing best with
  | nil => simp at hp
  | cons q qs ih =>
    simp only [List.mem_cons] at hp
    simp only [pairIncidenceBestFrom]
    by_cases h : pairIncidenceFrequency rs best<pairIncidenceFrequency rs q
    · rw [ite_eq_left h]
      rcases hp with hp|hp
      · subst p
        exact pair_incidence_best_score_lower rs q qs
      · exact ih q hp
    · rw [ite_eq_right h]
      rcases hp with hp|hp
      · subst p
        exact Nat.le_trans (by omega) (pair_incidence_best_score_lower rs best qs)
      · exact ih best hp

theorem pair_incidence_best_key_member (rs : List (PairIncidenceRow α κ))
    (best : κ) (ps : List κ) :
    pairIncidenceBestFrom rs best ps∈best::ps := by
  induction ps generalizing best with
  | nil => simp [pairIncidenceBestFrom]
  | cons p ps ih =>
    simp only [pairIncidenceBestFrom]
    by_cases h : pairIncidenceFrequency rs best<pairIncidenceFrequency rs p
    · rw [ite_eq_left h]
      have hi := ih p
      simp only [List.mem_cons] at hi ⊢
      rcases hi with hi|hi
      · exact Or.inr (Or.inl hi)
      · exact Or.inr (Or.inr hi)
    · rw [ite_eq_right h]
      have hi := ih best
      simp only [List.mem_cons] at hi ⊢
      rcases hi with hi|hi
      · exact Or.inl hi
      · exact Or.inr (Or.inr hi)

theorem pair_incidence_partition_lengths (rs : List (PairIncidenceRow α κ))
    (p : κ) :
    (pairIncidenceTake rs p).length+(pairIncidenceLeave rs p).length=rs.length := by
  induction rs with
  | nil => rfl
  | cons r rs ih =>
    cases h : pairIncidenceHit p r <;>
      simp [pairIncidenceTake,pairIncidenceLeave,h] at ih ⊢ <;> omega

theorem pair_incidence_taken_members (rs : List (PairIncidenceRow α κ))
    (p : κ) (r : PairIncidenceRow α κ) (hr : r∈pairIncidenceTake rs p) :
    r∈rs ∧ pairIncidenceHit p r=true := by
  exact List.mem_filter.mp hr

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

theorem pair_incidence_chosen_maximum (r : PairIncidenceRow α κ)
    (rs : List (PairIncidenceRow α κ)) (p : κ)
    (hp : p∈pairIncidenceCandidates (r::rs)) :
    pairIncidenceFrequency (r::rs) p≤
      pairIncidenceFrequency (r::rs) (pairIncidenceChosen r rs) :=
  pair_incidence_best_score_member (r::rs) r.first
    (pairIncidenceCandidates (r::rs)) p hp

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

def pairIncidenceRemainderFuel : Nat → List (PairIncidenceRow α κ) →
    List (PairIncidenceRow α κ)
  | 0,rs => rs
  | _+1,[] => []
  | fuel+1,r::rs =>
    pairIncidenceRemainderFuel fuel
      (pairIncidenceLeave (r::rs) (pairIncidenceChosen r rs))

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

theorem pair_incidence_greedy_terminates [LawfulBEq κ] (fuel : Nat)
    (rs : List (PairIncidenceRow α κ)) (hf : rs.length≤fuel) :
    pairIncidenceRemainderFuel fuel rs=[] := by
  induction fuel generalizing rs with
  | zero =>
    cases rs with
    | nil => rfl
    | cons r rs => simp at hf
  | succ fuel ih =>
    cases rs with
    | nil => rfl
    | cons r rs =>
      have hl := pair_incidence_chosen_remainder_smaller r rs
      simp only [pairIncidenceRemainderFuel]
      exact ih _ (by omega)

theorem pair_incidence_greedy_group_sound [LawfulBEq κ] (fuel : Nat)
    (rs : List (PairIncidenceRow α κ)) (p : κ)
    (group : List (PairIncidenceRow α κ))
    (hg : (p,group)∈pairIncidenceGreedyFuel fuel rs) :
    group≠[] ∧ ∀ r∈group,r∈rs ∧ pairIncidenceHit p r=true := by
  induction fuel generalizing rs with
  | zero => simp [pairIncidenceGreedyFuel] at hg
  | succ fuel ih =>
    cases rs with
    | nil => simp [pairIncidenceGreedyFuel] at hg
    | cons r rs =>
      simp only [pairIncidenceGreedyFuel,List.mem_cons] at hg
      rcases hg with hg|hg
      · have he := Prod.mk.inj hg
        obtain ⟨hp,hgroup⟩ := he
        subst p
        subst group
        refine ⟨List.ne_nil_of_length_pos (pair_incidence_chosen_positive r rs),?_⟩
        intro a ha
        exact pair_incidence_taken_members _ _ _ ha
      · obtain ⟨hn,hs⟩ := ih _ hg
        refine ⟨hn,?_⟩
        intro a ha
        obtain ⟨hmem,hh⟩ := hs a ha
        exact ⟨(List.mem_filter.mp hmem).1,hh⟩

def pairIncidenceValueSum (f : α → Int) (rs : List (PairIncidenceRow α κ)) : Int :=
  (rs.map (fun r => f r.payload)).sum

theorem pair_incidence_partition_value (f : α → Int)
    (rs : List (PairIncidenceRow α κ)) (p : κ) :
    pairIncidenceValueSum f (pairIncidenceTake rs p)+
      pairIncidenceValueSum f (pairIncidenceLeave rs p)=pairIncidenceValueSum f rs := by
  induction rs with
  | nil => rfl
  | cons r rs ih =>
    cases h : pairIncidenceHit p r <;>
      simp [pairIncidenceValueSum,pairIncidenceTake,pairIncidenceLeave,h] at ih ⊢ <;> omega

theorem pair_incidence_greedy_value_preserved [LawfulBEq κ] (fuel : Nat)
    (rs : List (PairIncidenceRow α κ)) (hf : rs.length≤fuel) (f : α → Int) :
    ((pairIncidenceGreedyFuel fuel rs).map
      (fun group => pairIncidenceValueSum f group.2)).sum=pairIncidenceValueSum f rs := by
  induction fuel generalizing rs with
  | zero =>
    cases rs with
    | nil => rfl
    | cons r rs => simp at hf
  | succ fuel ih =>
    cases rs with
    | nil => rfl
    | cons r rs =>
      have hl := pair_incidence_chosen_remainder_smaller r rs
      have hi := ih (pairIncidenceLeave (r::rs) (pairIncidenceChosen r rs)) (by omega)
      have hp := pair_incidence_partition_value f (r::rs) (pairIncidenceChosen r rs)
      simp only [pairIncidenceGreedyFuel,List.map_cons,List.sum_cons,hi]
      exact hp

theorem pair_incidence_greedy_variable_bound [LawfulBEq κ] (n : Nat)
    (rs : List (PairIncidenceRow α κ)) :
    n+(pairIncidenceGreedy rs).length≤n+rs.length :=
  Nat.add_le_add_left (pair_incidence_greedy_group_bound rs.length rs) n

theorem pair_incidence_four_clause_baseline (n m : Nat) (hm : m=4*n) :
    n+m=5*n := by omega

theorem pair_incidence_four_per_group_scale (n m g : Nat)
    (hm : m=4*n) (hg : m=4*g) : n+g=2*n := by omega


theorem pair_incidence_greedy_covers [LawfulBEq κ] (fuel : Nat)
    (rs : List (PairIncidenceRow α κ)) (hf : rs.length≤fuel)
    (r : PairIncidenceRow α κ) (hr : r∈rs) :
    ∃ group∈pairIncidenceGreedyFuel fuel rs,r∈group.2 := by
  induction fuel generalizing rs with
  | zero =>
    cases rs with
    | nil => simp at hr
    | cons a rs => simp at hf
  | succ fuel ih =>
    cases rs with
    | nil => simp at hr
    | cons a rs =>
      let p := pairIncidenceChosen a rs
      by_cases hh : pairIncidenceHit p r=true
      · refine ⟨(p,pairIncidenceTake (a::rs) p),?_,?_⟩
        · exact List.mem_cons.mpr (Or.inl rfl)
        · exact List.mem_filter.mpr ⟨hr,hh⟩
      · have hl := pair_incidence_chosen_remainder_smaller a rs
        have hmem : r∈pairIncidenceLeave (a::rs) p := by
          apply List.mem_filter.mpr
          refine ⟨hr,?_⟩
          cases h : pairIncidenceHit p r <;> simp_all
        obtain ⟨group,hgroup,hrow⟩ := ih (pairIncidenceLeave (a::rs) p)
          (by change (pairIncidenceLeave (a::rs) (pairIncidenceChosen a rs)).length≤fuel;omega) hmem
        refine ⟨group,?_,hrow⟩
        exact List.mem_cons.mpr (Or.inr hgroup)

theorem pair_incidence_greedy_row_count [LawfulBEq κ] (fuel : Nat)
    (rs : List (PairIncidenceRow α κ)) (hf : rs.length≤fuel) :
    ((pairIncidenceGreedyFuel fuel rs).map (fun group => group.2.length)).sum=rs.length := by
  induction fuel generalizing rs with
  | zero =>
    cases rs with
    | nil => rfl
    | cons r rs => simp at hf
  | succ fuel ih =>
    cases rs with
    | nil => rfl
    | cons r rs =>
      have hl := pair_incidence_chosen_remainder_smaller r rs
      have hi := ih (pairIncidenceLeave (r::rs) (pairIncidenceChosen r rs)) (by omega)
      have hp := pair_incidence_partition_lengths (r::rs) (pairIncidenceChosen r rs)
      simp only [pairIncidenceGreedyFuel,List.map_cons,List.sum_cons,hi]
      exact hp

def ternaryPairIncidenceRow (payload : α) (ab ac bc : κ) : PairIncidenceRow α κ :=
  ⟨payload,ab,[ac,bc]⟩

omit [BEq κ] in
theorem pair_incidence_ternary_dictionary_entries (payload : α) (ab ac bc : κ) :
    pairIncidenceKeys (ternaryPairIncidenceRow payload ab ac bc)=[ab,ac,bc] := rfl

end CryptoQUBO
