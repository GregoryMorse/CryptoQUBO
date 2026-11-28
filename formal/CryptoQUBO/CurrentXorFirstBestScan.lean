module
public import CryptoQUBO.CurrentXorCandidateIncidence
public import CryptoQUBO.CurrentXorNameMaskArithmetic
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Literal forward scan: a strictly larger score replaces the incumbent. -/
def currentXorSourceGreedyScan (inputs : Finset String) :
    List (Finset String × Bool) → Option (Finset String × Bool) → Option (Finset String × Bool)
  | [],best => best
  | pivot::rest,none => currentXorSourceGreedyScan inputs rest
      (if 0<currentXorGreedyScore inputs pivot then some pivot else none)
  | pivot::rest,some best => currentXorSourceGreedyScan inputs rest
      (if currentXorGreedyScore inputs best<currentXorGreedyScore inputs pivot
        then some pivot else some best)

theorem current_xor_source_scan_incumbent (inputs : Finset String)
    (bank : List (Finset String × Bool)) (incumbent : Finset String × Bool)
    (positive : 0<currentXorGreedyScore inputs incumbent) :
    currentXorSourceGreedyScan inputs bank (some incumbent)=
      match currentXorGreedyBest inputs bank with
      | none => some incumbent
      | some best => if currentXorGreedyScore inputs incumbent<currentXorGreedyScore inputs best
          then some best else some incumbent := by
  induction bank generalizing incumbent with
  | nil => rfl
  | cons pivot rest ih =>
    change currentXorSourceGreedyScan inputs rest
      (if currentXorGreedyScore inputs incumbent<currentXorGreedyScore inputs pivot
        then some pivot else some incumbent)=_
    by_cases improves : currentXorGreedyScore inputs incumbent<currentXorGreedyScore inputs pivot
    · rw [ite_eq_left improves,ih pivot (lt_trans positive improves)]
      cases tail : currentXorGreedyBest inputs rest with
      | none =>
        simp only [currentXorGreedyBest,tail]
        split_ifs <;> dsimp only <;> (try split_ifs) <;> first | rfl | omega
      | some best =>
        simp only [currentXorGreedyBest,tail]
        split_ifs <;> dsimp only <;> (try split_ifs) <;> first | rfl | omega
    · rw [ite_eq_right improves,ih incumbent positive]
      cases tail : currentXorGreedyBest inputs rest with
      | none =>
        simp only [currentXorGreedyBest,tail]
        split_ifs <;> simp [improves]
      | some best =>
        simp only [currentXorGreedyBest,tail]
        split_ifs <;> dsimp only <;> (try split_ifs) <;> first | rfl | omega

theorem current_xor_source_scan_first_best (inputs : Finset String)
    (bank : List (Finset String × Bool)) :
    currentXorSourceGreedyScan inputs bank none=currentXorGreedyBest inputs bank := by
  induction bank with
  | nil => rfl
  | cons pivot rest ih =>
    rw [currentXorSourceGreedyScan]
    by_cases positive : 0<currentXorGreedyScore inputs pivot
    · rw [ite_eq_left positive,current_xor_source_scan_incumbent inputs rest pivot positive]
      cases tail : currentXorGreedyBest inputs rest with
      | none => simp [currentXorGreedyBest,tail,positive]
      | some best =>
        simp only [currentXorGreedyBest,tail]
        split_ifs <;> first | rfl | omega
    · rw [ite_eq_right positive,ih]
      cases tail : currentXorGreedyBest inputs rest with
      | none => simp [currentXorGreedyBest,tail,positive]
      | some best =>
        have good := (current_xor_greedy_best_sound inputs rest best tail).2
        simp only [currentXorGreedyBest,tail]
        split_ifs <;> first | rfl | omega

theorem current_xor_greedy_positive_overlap (inputs : Finset String)
    (pivot : Finset String × Bool) (positive : 0<currentXorGreedyScore inputs pivot) :
    (inputs∩pivot.1).Nonempty := by
  by_contra empty
  have zero : inputs∩pivot.1=∅ := Finset.not_nonempty_iff_eq_empty.mp empty
  rw [currentXorGreedyScore,zero,Finset.card_empty] at positive
  omega

theorem current_xor_greedy_best_filter (inputs : Finset String)
    (bank : List (Finset String × Bool)) (keep : (Finset String × Bool) → Bool)
    (preserve : ∀ pivot∈bank,0<currentXorGreedyScore inputs pivot → keep pivot=true) :
    currentXorGreedyBest inputs (bank.filter keep)=currentXorGreedyBest inputs bank := by
  induction bank with
  | nil => rfl
  | cons pivot rest ih =>
    have tailPreserve : ∀ candidate∈rest,0<currentXorGreedyScore inputs candidate → keep candidate=true :=
      fun candidate member => preserve candidate (List.mem_cons_of_mem _ member)
    by_cases retained : keep pivot=true
    · simp only [List.filter_cons,retained,ite_true,currentXorGreedyBest,ih tailPreserve]
    · have nonpositive : ¬0<currentXorGreedyScore inputs pivot :=
        fun positive => retained (preserve pivot (by simp) positive)
      have discarded : keep pivot=false := Bool.eq_false_iff.mpr retained
      simp only [List.filter_cons,discarded,Bool.false_eq_true,ite_false,ih tailPreserve]
      cases tail : currentXorGreedyBest inputs rest with
      | none => simp [currentXorGreedyBest,tail,nonpositive]
      | some best =>
        have good := (current_xor_greedy_best_sound inputs rest best tail).2
        simp only [currentXorGreedyBest,tail]
        split_ifs <;> first | rfl | omega

theorem current_xor_source_scan_overlap_filter (inputs : Finset String)
    (bank : List (Finset String × Bool)) :
    currentXorSourceGreedyScan inputs
      (bank.filter (fun pivot => decide ((inputs∩pivot.1).Nonempty))) none=
      currentXorGreedyBest inputs bank := by
  rw [current_xor_source_scan_first_best]
  apply current_xor_greedy_best_filter
  intro pivot _ positive
  exact decide_eq_true (current_xor_greedy_positive_overlap inputs pivot positive)

end CryptoQUBO
