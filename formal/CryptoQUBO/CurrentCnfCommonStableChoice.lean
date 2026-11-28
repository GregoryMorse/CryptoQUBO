module
public import CryptoQUBO.CurrentCnfCommonAuxCandidates
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCommonStableStep (score : Fin 10 → Nat) (best next : Fin 10) : Fin 10 :=
  if score best<score next then next else best

def cnfCommonStableBest (score : Fin 10 → Nat) (columns : List (Fin 10)) : Option (Fin 10) :=
  match columns with
  | [] => none
  | first::rest => some (rest.foldl (cnfCommonStableStep score) first)

theorem current_cnf_common_fold_mem (score : Fin 10 → Nat) (rest : List (Fin 10))
    (best : Fin 10) : rest.foldl (cnfCommonStableStep score) best∈best::rest := by
  induction rest generalizing best with
  | nil => simp
  | cons next rest ih =>
    have h := ih (cnfCommonStableStep score best next)
    simp only [List.foldl_cons]
    rcases List.mem_cons.mp h with h | h
    · rw [h]; unfold cnfCommonStableStep; split <;> simp
    · simp [h]

theorem current_cnf_common_fold_dominates (score : Fin 10 → Nat) (rest : List (Fin 10))
    (best : Fin 10) : ∀ c∈best::rest,score c≤score (rest.foldl (cnfCommonStableStep score) best) := by
  induction rest generalizing best with
  | nil => simp
  | cons next rest ih =>
    have h := ih (cnfCommonStableStep score best next)
    have hb : score best≤score (cnfCommonStableStep score best next) := by
      unfold cnfCommonStableStep; split <;> omega
    have hn : score next≤score (cnfCommonStableStep score best next) := by
      unfold cnfCommonStableStep; split <;> omega
    intro c hc
    simp only [List.foldl_cons]
    have hh := h _ (List.mem_cons_self ..)
    rcases List.mem_cons.mp hc with rfl | hc
    · exact le_trans hb hh
    rcases List.mem_cons.mp hc with rfl | hc
    · exact le_trans hn hh
    · exact h c (List.mem_cons_of_mem _ hc)

theorem current_cnf_common_fold_keeps (score : Fin 10 → Nat) (rest : List (Fin 10))
    (best : Fin 10) (h : ∀ c∈rest,score c≤score best) :
    rest.foldl (cnfCommonStableStep score) best=best := by
  induction rest with
  | nil => rfl
  | cons next rest ih =>
    have hn := h next (by simp)
    have hs : cnfCommonStableStep score best next=best := by simp [cnfCommonStableStep,not_lt.mpr hn]
    simpa only [List.foldl_cons,hs] using ih (fun c hc => h c (by simp [hc]))

theorem current_cnf_common_fold_strict_bound (score : Fin 10 → Nat) (rest : List (Fin 10))
    (best : Fin 10) (bound : Nat) (hb : score best<bound)
    (h : ∀ c∈rest,score c<bound) : score (rest.foldl (cnfCommonStableStep score) best)<bound := by
  have hm := current_cnf_common_fold_mem score rest best
  rcases List.mem_cons.mp hm with hm | hm
  · rw [hm]; exact hb
  · exact h _ hm

theorem current_cnf_common_best_selected (score : Fin 10 → Nat) (columns : List (Fin 10))
    (hne : columns≠[]) : ∃ best,cnfCommonStableBest score columns=some best ∧ best∈columns ∧
      ∀ c∈columns,score c≤score best := by
  cases columns with
  | nil => contradiction
  | cons first rest =>
    exact ⟨rest.foldl (cnfCommonStableStep score) first,rfl,
      current_cnf_common_fold_mem score rest first,current_cnf_common_fold_dominates score rest first⟩

theorem current_cnf_common_best_first_maximum (score : Fin 10 → Nat)
    (before after : List (Fin 10)) (winner : Fin 10)
    (hb : ∀ c∈before,score c<score winner) (ha : ∀ c∈after,score c≤score winner) :
    cnfCommonStableBest score (before++winner::after)=some winner := by
  cases before with
  | nil => simp [cnfCommonStableBest,current_cnf_common_fold_keeps score after winner ha]
  | cons first rest =>
    have hi : score (rest.foldl (cnfCommonStableStep score) first)<score winner :=
      current_cnf_common_fold_strict_bound score rest first (score winner)
        (hb first (by simp)) (fun c hc => hb c (by simp [hc]))
    simp only [List.cons_append,cnfCommonStableBest,List.foldl_append,List.foldl_cons]
    rw [show cnfCommonStableStep score (rest.foldl (cnfCommonStableStep score) first) winner=winner
      from by simp [cnfCommonStableStep,hi]]
    rw [current_cnf_common_fold_keeps score after winner ha]

end CryptoQUBO
