module
public import Std
@[expose] public section
set_option autoImplicit false

namespace CryptoQUBO

structure PairIncidenceRow (α κ : Type) where
  payload : α
  first : κ
  rest : List κ

variable {α κ : Type} [BEq κ]

def pairIncidenceKeys (r : PairIncidenceRow α κ) : List κ :=
  r.first :: r.rest

def pairIncidenceHit (p : κ) (r : PairIncidenceRow α κ) : Bool :=
  (pairIncidenceKeys r).contains p

def pairIncidenceCandidates (rs : List (PairIncidenceRow α κ)) : List κ :=
  rs.flatMap pairIncidenceKeys

def pairIncidenceTake (rs : List (PairIncidenceRow α κ)) (p : κ) :
    List (PairIncidenceRow α κ) :=
  rs.filter (pairIncidenceHit p)

def pairIncidenceLeave (rs : List (PairIncidenceRow α κ)) (p : κ) :
    List (PairIncidenceRow α κ) :=
  rs.filter (fun r => !pairIncidenceHit p r)

def pairIncidenceFrequency (rs : List (PairIncidenceRow α κ)) (p : κ) : Nat :=
  (pairIncidenceTake rs p).length

def pairIncidenceBestFrom (rs : List (PairIncidenceRow α κ)) :
    κ → List κ → κ
  | best, [] => best
  | best, p :: ps =>
    pairIncidenceBestFrom rs
      (if pairIncidenceFrequency rs best < pairIncidenceFrequency rs p then p else best) ps

def pairIncidenceChosen (r : PairIncidenceRow α κ)
    (rs : List (PairIncidenceRow α κ)) : κ :=
  pairIncidenceBestFrom (r :: rs) r.first (pairIncidenceCandidates (r :: rs))

def pairIncidenceRemainderFuel : Nat → List (PairIncidenceRow α κ) →
    List (PairIncidenceRow α κ)
  | 0, rs => rs
  | _ + 1, [] => []
  | fuel + 1, r :: rs =>
    pairIncidenceRemainderFuel fuel
      (pairIncidenceLeave (r :: rs) (pairIncidenceChosen r rs))

def pairIncidenceGreedyFuel : Nat → List (PairIncidenceRow α κ) →
    List (κ × List (PairIncidenceRow α κ))
  | 0, _ => []
  | _ + 1, [] => []
  | fuel + 1, r :: rs =>
    let p := pairIncidenceChosen r rs
    (p, pairIncidenceTake (r :: rs) p) ::
      pairIncidenceGreedyFuel fuel (pairIncidenceLeave (r :: rs) p)

def pairIncidenceGreedy (rs : List (PairIncidenceRow α κ)) :
    List (κ × List (PairIncidenceRow α κ)) :=
  pairIncidenceGreedyFuel rs.length rs

private theorem scanNeverDrops (rs : List (PairIncidenceRow α κ)) (ps : List κ)
    (best : κ) : pairIncidenceFrequency rs best ≤
      pairIncidenceFrequency rs (pairIncidenceBestFrom rs best ps) := by
  induction ps generalizing best with
  | nil => exact Nat.le_refl _
  | cons p ps ih =>
    by_cases hp : pairIncidenceFrequency rs best < pairIncidenceFrequency rs p
    · simp only [pairIncidenceBestFrom, ite_eq_left hp]
      exact Nat.le_trans (Nat.le_of_lt hp) (ih p)
    · simpa only [pairIncidenceBestFrom, ite_eq_right hp] using ih best

private theorem leaveShorter [LawfulBEq κ] (r : PairIncidenceRow α κ)
    (rs : List (PairIncidenceRow α κ)) :
    (pairIncidenceLeave (r :: rs) (pairIncidenceChosen r rs)).length < (r :: rs).length := by
  let p := pairIncidenceChosen r rs
  have initial : 0 < pairIncidenceFrequency (r :: rs) r.first := by
    have found : r ∈ pairIncidenceTake (r :: rs) r.first :=
      List.mem_filter.mpr ⟨by simp, by simp [pairIncidenceHit, pairIncidenceKeys]⟩
    exact List.length_pos_of_mem found
  have chosen : 0 < (pairIncidenceTake (r :: rs) p).length :=
    Nat.lt_of_lt_of_le initial (scanNeverDrops _ _ _)
  obtain ⟨covered, hm⟩ := List.exists_mem_of_ne_nil _ (List.ne_nil_of_length_pos chosen)
  have ⟨hrow, hhit⟩ := List.mem_filter.mp hm
  change ((r :: rs).filter (fun row => !pairIncidenceHit p row)).length < (r :: rs).length
  apply Nat.lt_of_le_of_ne (List.length_filter_le _ _)
  intro he
  have hkeep := (List.length_filter_eq_length_iff.mp he) covered hrow
  simp [hhit] at hkeep

theorem pair_incidence_greedy_terminates [LawfulBEq κ] (fuel : Nat)
    (rs : List (PairIncidenceRow α κ)) (hf : rs.length ≤ fuel) :
    pairIncidenceRemainderFuel fuel rs = [] := by
  induction fuel generalizing rs with
  | zero =>
    cases rs with
    | nil => rfl
    | cons r rs => simp at hf
  | succ fuel ih =>
    cases rs with
    | nil => rfl
    | cons r rs =>
      exact ih _ (Nat.le_of_lt_succ (Nat.lt_of_lt_of_le (leaveShorter r rs) hf))

private theorem groupsLeFuel (fuel : Nat) (rs : List (PairIncidenceRow α κ)) :
    (pairIncidenceGreedyFuel fuel rs).length ≤ fuel := by
  induction fuel generalizing rs with
  | zero => exact Nat.le_refl 0
  | succ fuel ih =>
    cases rs with
    | nil => exact Nat.zero_le _
    | cons r rs => exact Nat.succ_le_succ (ih _)

theorem pair_incidence_greedy_variable_bound [LawfulBEq κ] (n : Nat)
    (rs : List (PairIncidenceRow α κ)) :
    n + (pairIncidenceGreedy rs).length ≤ n + rs.length :=
  Nat.add_le_add_left (groupsLeFuel rs.length rs) n

end CryptoQUBO
