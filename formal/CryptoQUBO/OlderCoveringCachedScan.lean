module
public import CryptoQUBO.OlderCoveringCachedEvaluation
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- The counter records exactly the zero comparisons performed by this scan.
-- An empty or exhausted row returns none; no default value certifies a zero.
def olderCoveringFirstZero : List Int → Option Nat × Nat
  | [] => (none,0)
  | x::xs => if x = 0 then (some 0,1) else
      let rest := olderCoveringFirstZero xs
      (rest.1.map Nat.succ,rest.2+1)

def olderCoveringCachedScanChoice (n : Nat) (i : Fin n) : Nat :=
  (olderCoveringFirstZero
    ((olderCoveringSourceCachedSc n).getD i.val [])).1.getD 0

def olderCoveringCachedScanComparisons (n : Nat) : Nat :=
  ((olderCoveringSourceCachedSc n).map (fun row =>
    (olderCoveringFirstZero row).2)).sum

-- These lists are the ascending, duplicate-free representation of the returned
-- sets. Conversion to a mathematical Finset below is a semantic comparison.
def olderCoveringSelectedList (n : Nat) (choose : Fin n → Nat)
    (k : Fin (olderCoveringSourceWeights n).length) : List Nat :=
  ((List.finRange n).filter (fun i => (choose i &&& 2^k.val) ≠ 0)).map
    (fun i => i.val+1)

theorem older_covering_cached_actual_width (n : Nat) (hn : 3 ≤ n) :
    (olderCoveringSourceWeights n).length = (n-1).log2 ∧
    2^(olderCoveringSourceWeights n).length ≤ n ∧
    n ≤ 2 * 2^(olderCoveringSourceWeights n).length := by
  have hw := (older_covering_source_loop_contract n hn).2.2.2.1
  obtain ⟨hl,hu⟩ := log2_power_bracket (n-1) (by omega)
  refine ⟨hw, ?_, ?_⟩
  · rw [hw]
    omega
  · rw [hw]
    rw [Nat.pow_succ] at hu
    omega

theorem older_covering_cached_actual_budget (n : Nat) (hn : 3 ≤ n) :
    olderCoveringCachedArithmeticBudget n (olderCoveringSourceWeights n).length ≤
      288*n*2^(olderCoveringSourceWeights n).length := by
  exact older_covering_cached_arithmetic_budget_bound n _
    (older_covering_cached_actual_width n hn).2.1

theorem older_covering_first_zero_contract (xs : List Int) :
    (olderCoveringFirstZero xs).2 ≤ xs.length ∧
    ((olderCoveringFirstZero xs).1 = none ↔ 0 ∉ xs) ∧
    (∀ j, (olderCoveringFirstZero xs).1 = some j →
      j < xs.length ∧ xs.getD j 1 = 0) := by
  induction xs with
  | nil => simp [olderCoveringFirstZero]
  | cons x xs ih =>
    by_cases hx : x = 0
    · subst x
      simp [olderCoveringFirstZero]
    · simp only [olderCoveringFirstZero, ite_eq_right hx]
      refine ⟨by simpa using Nat.add_le_add_right ih.1 1, ?_, ?_⟩
      · simpa [Ne.symm hx] using ih.2.1
      · intro j hj
        cases he : (olderCoveringFirstZero xs).1 with
        | none => simp [he] at hj
        | some k =>
          have hjk : k+1 = j := by simpa [he] using hj
          subst j
          obtain ⟨hk,hzero⟩ := ih.2.2 k he
          exact ⟨by simpa using Nat.succ_lt_succ hk, by simpa using hzero⟩

theorem older_covering_first_zero_exists (xs : List Int) (hz : 0 ∈ xs) :
    ∃ j, (olderCoveringFirstZero xs).1 = some j ∧
      j < xs.length ∧ xs.getD j 1 = 0 := by
  have h := older_covering_first_zero_contract xs
  cases he : (olderCoveringFirstZero xs).1 with
  | none => exact False.elim ((h.2.1.mp he) hz)
  | some j => exact ⟨j,rfl,h.2.2 j he⟩

theorem older_covering_scan_rows_comparisons (rows : List (List Int)) :
    (rows.map (fun row => (olderCoveringFirstZero row).2)).sum ≤
      (rows.map List.length).sum := by
  induction rows with
  | nil => rfl
  | cons row rows ih =>
    simp only [List.map_cons, List.sum_cons]
    exact Nat.add_le_add (older_covering_first_zero_contract row).1 ih

theorem older_covering_cached_scan_comparisons (n : Nat) :
    olderCoveringCachedScanComparisons n ≤
      n*2^(olderCoveringSourceWeights n).length := by
  have h := older_covering_scan_rows_comparisons (olderCoveringSourceCachedSc n)
  have dims : ((olderCoveringSourceCachedSc n).map List.length).sum =
      n*2^(olderCoveringSourceWeights n).length := by
    rw [older_covering_cached_entire_table_eq]
    simp [olderCoveringSourceSc, olderCoveringSourceRow, List.map_map,
      Function.comp_def]
  simpa only [olderCoveringCachedScanComparisons, dims] using h

theorem older_covering_cached_scan_selector (n : Nat) (hn : 3 ≤ n) :
    OlderCoveringSourceSelector n (olderCoveringCachedScanChoice n) := by
  apply (older_covering_cached_any_source_selector n _).mp
  intro i
  have row : (olderCoveringSourceCachedSc n).getD i.val [] =
      olderCoveringSourceRow n (i.val+1) :=
    (older_covering_cached_all_dimensions n).2.2 i
  have hz := older_covering_source_row_zero n (i.val+1) hn (by omega)
    (by have h := i.isLt; omega)
  obtain ⟨j,hj,hbound,hzero⟩ := older_covering_first_zero_exists _ hz
  have chosen : olderCoveringCachedScanChoice n i = j := by
    unfold olderCoveringCachedScanChoice
    rw [row, hj]
    rfl
  rw [chosen, row]
  constructor
  · simpa [olderCoveringSourceRow] using hbound
  · have hb : j < (olderCoveringSourceRow n (i.val+1)).length := hbound
    simpa [List.getD_eq_getElem?_getD, hb] using hzero

theorem older_covering_selected_list_set (n : Nat) (choose : Fin n → Nat)
    (k : Fin (olderCoveringSourceWeights n).length) :
    (olderCoveringSelectedList n choose k).toFinset =
      olderCoveringSourceSet n choose k := by
  ext p
  simp [olderCoveringSelectedList, olderCoveringSourceSet]

theorem older_covering_selected_list_nodup (n : Nat) (choose : Fin n → Nat)
    (k : Fin (olderCoveringSourceWeights n).length) :
    (olderCoveringSelectedList n choose k).Nodup := by
  apply List.Nodup.map
  · intro i j h
    apply Fin.ext
    change i.val+1 = j.val+1 at h
    omega
  · exact (List.nodup_finRange n).filter _

theorem older_covering_cached_scan_full_semantics (n : Nat) (hn : 3 ≤ n) :
    OlderCoveringSourceSelector n (olderCoveringCachedScanChoice n) ∧
    olderCoveringCachedScanComparisons n ≤
      n*2^(olderCoveringSourceWeights n).length ∧
    (∀ k : Fin (olderCoveringSourceWeights n).length,
      (olderCoveringSelectedList n (olderCoveringCachedScanChoice n) k).Nodup ∧
      (olderCoveringSelectedList n (olderCoveringCachedScanChoice n) k).toFinset =
        olderCoveringSourceSet n (olderCoveringCachedScanChoice n) k) ∧
    (∀ x : Assignment n,
      (olderCoveringSourceQubo n).eval
        (joinAssignment x (olderCoveringSourceAssignment n
          (olderCoveringCachedScanChoice n) (population n x))) = 0 ↔
      disjunction n x = true) := by
  have hs := older_covering_cached_scan_selector n hn
  exact ⟨hs,older_covering_cached_scan_comparisons n,
    fun k => ⟨older_covering_selected_list_nodup n _ k,
      older_covering_selected_list_set n _ k⟩,
    fun x => older_covering_source_chosen_zero_iff n hn _ hs x⟩

end CryptoQUBO
