module
public import CryptoQUBO.CurrentCnfShortEmission
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Exact corrected residual dispatch. Excluded records the caller's group-membership test.
def cnfShortTerms {N : Nat} (excluded : Bool) (C : List (Bool × Fin N)) : List (QTerm N) :=
  if excluded then [] else
    match C with
    | [] => [.constant 1]
    | [p] => cnfShortUnaryTerms p.2 p.1
    | [p,q] => cnfShortBinaryTerms p.2 q.2 p.1 q.1
    | _ => []

def cnfShortEvents {α : Type} (excluded : Bool) (C : List (Bool × α)) :
    List (PesNamedEmissionEvent α) :=
  if excluded then [] else
    match C with
    | [] => [.inl 1]
    | [p] => if p.1 then [.inr (1,p.2,p.2)] else [.inr (-1,p.2,p.2),.inl 1]
    | [p,q] => cnfShortBinaryEvents p.2 q.2 p.1 q.1
    | _ => []

def cnfShortPenalty {α : Type} (excluded : Bool) (C : List (Bool × α)) (x : α → Bool) : Int :=
  if excluded || decide (2<C.length) then 0
  else if C.any (fun p => Bool.xor (x p.2) p.1) then 0 else 1

theorem current_cnf_short_dispatch_guard {α : Type} (excluded : Bool) (C : List (Bool × α)) :
    cnfShortEvents excluded C=
      if 2<C.length ∨ excluded=true then [] else
        match C with
        | [] => [.inl 1]
        | [p] => if p.1 then [.inr (1,p.2,p.2)] else [.inr (-1,p.2,p.2),.inl 1]
        | [p,q] => cnfShortBinaryEvents p.2 q.2 p.1 q.1
        | _ => [] := by
  cases excluded <;> cases C with
  | nil => simp [cnfShortEvents]
  | cons p rest =>
    cases rest with
    | nil => simp [cnfShortEvents]
    | cons q tail =>
      cases tail with
      | nil => simp [cnfShortEvents]
      | cons r rs => simp [cnfShortEvents]

theorem current_cnf_short_event_map {α : Type} {N : Nat} (names : Fin N → α)
    (excluded : Bool) (C : List (Bool × Fin N)) :
    (cnfShortTerms excluded C).map (pesNamedEmissionEvent names)=
      cnfShortEvents excluded (C.map (fun p => (p.1,names p.2))) := by
  cases excluded <;> cases C with
  | nil => simp [cnfShortTerms,cnfShortEvents,pesNamedEmissionEvent]
  | cons p rest =>
    cases rest with
    | nil => simpa [cnfShortTerms,cnfShortEvents] using current_cnf_short_unary_map names p.2 p.1
    | cons q tail =>
      cases tail with
      | nil => simpa [cnfShortTerms,cnfShortEvents] using current_cnf_short_binary_map names p.2 q.2 p.1 q.1
      | cons r rs => simp [cnfShortTerms,cnfShortEvents]

theorem current_cnf_short_terms_energy {N : Nat} (excluded : Bool)
    (C : List (Bool × Fin N)) (x : Assignment N) :
    termsEval (cnfShortTerms excluded C) x=cnfShortPenalty excluded C x := by
  cases excluded with
  | true => simp [cnfShortTerms,cnfShortPenalty,termsEval]
  | false =>
    cases C with
    | nil => simp [cnfShortTerms,cnfShortPenalty,termsEval,termEval]
    | cons p rest =>
      cases rest with
      | nil =>
        simp only [cnfShortTerms,Bool.false_eq_true,ite_false]
        rw [current_cnf_short_unary_energy]
        cases hn : p.1 <;> cases h : x p.2 <;> simp [cnfShortPenalty,hn,h,bit]
      | cons q tail =>
        cases tail with
        | nil =>
          simp only [cnfShortTerms,Bool.false_eq_true,ite_false]
          rw [current_cnf_short_binary_energy]
          cases hn : p.1 <;> cases hm : q.1 <;> cases hp : x p.2 <;> cases hq : x q.2 <;>
            simp [cnfShortPenalty,hn,hm,hp,hq,bit]
        | cons r rs => simp [cnfShortTerms,cnfShortPenalty,termsEval]

theorem current_cnf_short_penalty_nonnegative {α : Type} (excluded : Bool)
    (C : List (Bool × α)) (x : α → Bool) : 0≤cnfShortPenalty excluded C x := by
  unfold cnfShortPenalty
  split
  · omega
  · split <;> omega

theorem current_cnf_short_penalty_zero (excluded : Bool) (C : List (Bool × String))
    (x : String → Bool) :
    cnfShortPenalty excluded C x=0 ↔
      excluded=true ∨ 2<C.length ∨ CnfSourceClause C x := by
  rw [current_cnf_source_clause_exists]
  simp only [cnfShortPenalty,List.any_eq_true,Bool.or_eq_true,decide_eq_true_eq]
  split <;> rename_i h
  · constructor
    · intro _
      exact h.elim Or.inl (fun hh => Or.inr (Or.inl hh))
    · intro _; rfl
  · split <;> rename_i hc
    · constructor
      · intro _; exact Or.inr (Or.inr hc)
      · intro _; rfl
    · constructor
      · intro hh; norm_num at hh
      · intro hh
        rcases hh with he | hl | ht
        · exact (h (Or.inl he)).elim
        · exact (h (Or.inr hl)).elim
        · exact (hc ht).elim

theorem current_cnf_short_old_binary_skipped {α : Type} (a b : α) :
    (if 2≤([(false,a),(false,b)] : List (Bool × α)).length then
      ([] : List (PesNamedEmissionEvent α)) else cnfShortBinaryEvents a b false false)=[] := by
  rfl

theorem current_cnf_short_corrected_binary_cost (a b : String) (x : String → Bool)
    (ha : x a=false) (hb : x b=false) :
    cnfShortPenalty false [(false,a),(false,b)] x=1 := by
  simp [cnfShortPenalty,ha,hb]

end CryptoQUBO
