module
public import CryptoQUBO.OlderCoveringSourceRecords
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Only the two mask-dependent sums are cached. Every mask and every population
-- count remains in the exact source order, including zero/empty boundaries.
def olderCoveringSourceMaskCache (n : Nat) : List (Int × Int) :=
  let ws := olderCoveringSourceWeights n
  let aux := olderCoveringSourceAux n ws
  (List.range (2 ^ ws.length)).map (fun j =>
    let s := coveringSourceBits ws.length j
    (weightedSum ws.length (fun i => (ws.get i : Int)) s, termsEval aux s))

def olderCoveringCachedCell (b : List Int) (p : Nat) (stats : Int × Int) : Int :=
  -(b.getD 0 0 * (p : Int) + b.getD 1 0 * (p : Int) * ((p : Int)-1)/2 +
    b.getD 2 0 + (p : Int)*stats.1 + stats.2)

def olderCoveringSourceCachedSc (n : Nat) : List (List Int) :=
  let b := olderCoveringSourceB n
  let cache := olderCoveringSourceMaskCache n
  (List.range n).map (fun i => cache.map (olderCoveringCachedCell b (i+1)))

theorem older_covering_cached_row_eq (n p : Nat) :
    (olderCoveringSourceMaskCache n).map
      (olderCoveringCachedCell (olderCoveringSourceB n) p) =
      olderCoveringSourceRow n p := by
  simp only [olderCoveringSourceMaskCache, List.map_map,
    olderCoveringSourceRow]
  rfl

theorem older_covering_cached_entire_table_eq (n : Nat) :
    olderCoveringSourceCachedSc n = olderCoveringSourceSc n := by
  simp only [olderCoveringSourceCachedSc, olderCoveringSourceSc,
    older_covering_cached_row_eq]

theorem older_covering_cached_all_dimensions (n : Nat) :
    (olderCoveringSourceMaskCache n).length =
      2 ^ (olderCoveringSourceWeights n).length ∧
    (olderCoveringSourceCachedSc n).length = n ∧
    ∀ i : Fin n, (olderCoveringSourceCachedSc n).getD i.val [] =
      olderCoveringSourceRow n (i.val+1) := by
  simp only [older_covering_cached_entire_table_eq]
  exact ⟨by simp [olderCoveringSourceMaskCache],
    by simp [olderCoveringSourceSc], fun i => (older_covering_source_sc_order n i).2.1⟩

theorem older_covering_cached_any_source_selector (n : Nat) (choose : Fin n → Nat) :
    (∀ i, choose i < 2 ^ (olderCoveringSourceWeights n).length ∧
      ((olderCoveringSourceCachedSc n).getD i.val []).getD (choose i) 0 = 0) ↔
      OlderCoveringSourceSelector n choose := by
  simp only [OlderCoveringSourceSelector, older_covering_cached_entire_table_eq]
  have read (p j : Nat) (bound : j < 2 ^ (olderCoveringSourceWeights n).length) :
      (olderCoveringSourceRow n p).getD j 0 = olderCoveringSourceDiagnostic n p j := by
    simp [olderCoveringSourceRow, List.getD_eq_getElem?_getD, bound]
  constructor
  · intro h i
    obtain ⟨bound, zero⟩ := h i
    rw [(older_covering_source_sc_order n i).2.1] at zero
    exact ⟨bound, by rwa [read (i.val+1) (choose i) bound] at zero⟩
  · intro h i
    obtain ⟨bound, zero⟩ := h i
    rw [(older_covering_source_sc_order n i).2.1]
    exact ⟨bound, by rw [read (i.val+1) (choose i) bound]; exact zero⟩

-- Explicit arithmetic-operation budgets for the cached schedule. This is a
-- bound on a stated schedule, not a bit-complexity or empirical timing theorem.
-- The full source-to-operation-count bridge is a separate acceptance obligation.
def olderCoveringCachedArithmeticBudget (n s : Nat) : Nat :=
  32 * (s+1)^2 + 24 * 2^s * (s+1)^2 + 32 * n * 2^s + 8 * n * (s+1)

theorem older_covering_width_square_power_bound (s : Nat) :
    (s+1)^2 ≤ 4 * 2^s := by
  induction s with
  | zero => decide
  | succ s ih =>
    by_cases hs : s < 2
    · have cases : s = 0 ∨ s = 1 := by omega
      rcases cases with rfl | rfl <;> norm_num
    · have hs : 2 ≤ s := by omega
      have step : (s+2)^2 ≤ 2 * (s+1)^2 := by nlinarith
      calc
        (s+1+1)^2 = (s+2)^2 := by congr 1
        _ ≤ 2 * (s+1)^2 := step
        _ ≤ 2 * (4 * 2^s) := Nat.mul_le_mul_left 2 ih
        _ = 4 * 2^(s+1) := by rw [Nat.pow_succ]; omega

theorem older_covering_cached_arithmetic_budget_bound (n s : Nat)
    (dimension : 2^s ≤ n) :
    olderCoveringCachedArithmeticBudget n s ≤ 288 * n * 2^s := by
  have positive : 0 < 2^s := by positivity
  have square := older_covering_width_square_power_bound s
  have linear : s+1 ≤ (s+1)^2 := by nlinarith
  have sn : (s+1)^2 ≤ 4*n := by omega
  have a : 32*(s+1)^2 ≤ 128*n*2^s := by
    calc
      _ ≤ 32*(4*n) := Nat.mul_le_mul_left 32 sn
      _ = 128*n := by omega
      _ ≤ 128*n*2^s := Nat.le_mul_of_pos_right _ positive
  have b : 24*2^s*(s+1)^2 ≤ 96*n*2^s := by
    calc
      _ ≤ (24*2^s)*(4*n) := Nat.mul_le_mul_left (24*2^s) sn
      _ = 96*n*2^s := by ring
  have c : 8*n*(s+1) ≤ 32*n*2^s := by
    calc
      _ ≤ (8*n)*(4*2^s) := Nat.mul_le_mul_left (8*n) (by omega)
      _ = 32*n*2^s := by ring
  unfold olderCoveringCachedArithmeticBudget
  calc
    _ ≤ 128*n*2^s + 96*n*2^s + 32*n*2^s + 32*n*2^s := by omega
    _ = 288*n*2^s := by ring

end CryptoQUBO
