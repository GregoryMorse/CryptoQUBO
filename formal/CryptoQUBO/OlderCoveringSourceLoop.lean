module
public import CryptoQUBO.OlderCoveringReturnedSets
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def OlderCoveringSourceState := List Nat × Nat × Nat

def olderCoveringSourceStep (s : OlderCoveringSourceState) : OlderCoveringSourceState :=
  if s.2.2 = 0 then s else
    let w := s.1.getD s.2.1 0
    if w < s.2.2 then
      (s.1.set s.2.1 (2*w), s.2.1-1, s.2.2-w)
    else
      (s.1.set s.2.1 (w+s.2.2), s.2.1, 0)

def olderCoveringSourceRun : Nat → OlderCoveringSourceState → OlderCoveringSourceState
  | 0,s => s
  | fuel+1,s =>
    if s.2.2 = 0 then s else olderCoveringSourceRun fuel (olderCoveringSourceStep s)

def OlderCoveringSourceSafe : Nat → OlderCoveringSourceState → Prop
  | 0,s => s.2.2 = 0
  | fuel+1,s => s.2.2 = 0 ∨
    (s.2.1 < s.1.length ∧
      (s.1.getD s.2.1 0 < s.2.2 → 0 < s.2.1) ∧
      OlderCoveringSourceSafe fuel (olderCoveringSourceStep s))

def olderCoveringSourceInitial (n : Nat) : OlderCoveringSourceState :=
  (((List.range (n-1).log2).reverse.map (fun i => 2^i)),
    (n-1).log2-1, n-1-2^(n-1).log2)

def olderCoveringSourceWeights (n : Nat) : List Nat :=
  (olderCoveringSourceRun (n-1).log2 (olderCoveringSourceInitial n)).1

theorem older_covering_source_get_current (xs tail : List Nat) (w : Nat) :
    (xs ++ w::tail).getD xs.length 0 = w := by
  simp

theorem older_covering_source_set_current (xs tail : List Nat) (w v : Nat) :
    (xs ++ w::tail).set xs.length v = xs ++ v::tail := by
  simp

theorem older_covering_doubling_power_range (m w : Nat) :
    doublingWeights m w = (List.range m).map (fun i => w*2^i) := by
  induction m generalizing w with
  | zero => rfl
  | succ m ih =>
    simp only [doublingWeights, ih, List.range_succ_eq_map, List.map_cons,
      List.map_map, Nat.pow_zero, Nat.mul_one]
    congr 1
    apply List.map_congr_left
    intro i _
    simp [Nat.pow_succ, Nat.mul_assoc, Nat.mul_comm]

theorem older_covering_source_run_stopped (fuel : Nat) (s : OlderCoveringSourceState)
    (hs : s.2.2 = 0) : olderCoveringSourceRun fuel s = s := by
  cases fuel <;> simp [olderCoveringSourceRun, hs]

theorem older_covering_source_safe_stopped (fuel : Nat) (s : OlderCoveringSourceState)
    (hs : s.2.2 = 0) : OlderCoveringSourceSafe fuel s := by
  cases fuel <;> simp [OlderCoveringSourceSafe, hs]

theorem older_covering_source_run_model (m w c : Nat) (tail : List Nat)
    (hw : 0 < w) (hc : c ≤ w*(2^m-1)) :
    OlderCoveringSourceSafe m ((doublingWeights m w).reverse ++ tail, m-1, c) ∧
    (olderCoveringSourceRun m ((doublingWeights m w).reverse ++ tail, m-1, c)).1 =
      (correctedCoveringWeights m w c).reverse ++ tail ∧
    (olderCoveringSourceRun m ((doublingWeights m w).reverse ++ tail, m-1, c)).2.2 = 0 := by
  induction m generalizing w c tail with
  | zero =>
    have hc0 : c = 0 := by simpa using hc
    subst c
    simp [OlderCoveringSourceSafe, olderCoveringSourceRun, doublingWeights,
      correctedCoveringWeights]
  | succ m ih =>
    let xs := (doublingWeights m (2*w)).reverse
    let s : OlderCoveringSourceState := (xs ++ w::tail, m, c)
    have hrepr : ((doublingWeights (m+1) w).reverse ++ tail, m+1-1, c) = s := by
      simp [s, xs, doublingWeights, List.reverse_cons, List.append_assoc]
    simp only [hrepr]
    by_cases hc0 : c = 0
    · subst c
      simp [OlderCoveringSourceSafe, olderCoveringSourceRun, s, xs,
        correctedCoveringWeights, List.reverse_cons, List.append_assoc]
    · have hlen : xs.length = m := by simp [xs, doubling_weights_length]
      have hread : s.1.getD s.2.1 0 = w := by
        simp [s, ← hlen]
      have hidx : s.2.1 < s.1.length := by simp [s, hlen]
      by_cases hcw : c ≤ w
      · let post : OlderCoveringSourceState := (xs ++ (w+c)::tail, m, 0)
        have hstep : olderCoveringSourceStep s = post := by
          simp [olderCoveringSourceStep, hc0, s, post,
            show ¬ w < c by omega, ← hlen]
          rfl
        have hrun : olderCoveringSourceRun (m+1) s = post := by
          change (if c = 0 then s else olderCoveringSourceRun m (olderCoveringSourceStep s)) = post
          rw [ite_eq_right hc0, hstep, older_covering_source_run_stopped m post rfl]
        refine ⟨Or.inr ⟨hidx, ?_, ?_⟩, ?_, ?_⟩
        · intro hcarry
          rw [hread] at hcarry
          change w < c at hcarry
          omega
        · rw [hstep]
          exact older_covering_source_safe_stopped m post rfl
        · simp [hrun, post, xs, correctedCoveringWeights, hcw,
            List.reverse_cons, List.append_assoc]
        · simp [hrun, post]
      · have hcarry : w < c := by omega
        have hm : 0 < m := by
          by_contra h
          have hm0 : m = 0 := by omega
          simp [hm0] at hc
          omega
        have hcnext := corrected_covering_capacity_after_carry m w c hc
        let next : OlderCoveringSourceState := (xs ++ (2*w)::tail, m-1, c-w)
        have hnext := ih (2*w) (c-w) ((2*w)::tail) (by omega) hcnext
        have hstep : olderCoveringSourceStep s = next := by
          simp [olderCoveringSourceStep, hc0, s, next, hcarry, ← hlen]
          rfl
        have hrun : olderCoveringSourceRun (m+1) s = olderCoveringSourceRun m next := by
          change (if c = 0 then s else olderCoveringSourceRun m (olderCoveringSourceStep s)) = _
          rw [ite_eq_right hc0, hstep]
        refine ⟨Or.inr ⟨hidx, by intro _; exact hm, ?_⟩, ?_, ?_⟩
        · rw [hstep]
          exact hnext.1
        · simpa [hrun, next, xs, correctedCoveringWeights, hcw,
            List.reverse_cons, List.append_assoc] using hnext.2.1
        · simpa [hrun, next, xs] using hnext.2.2

theorem older_covering_source_initial_reverse (n : Nat) :
    olderCoveringSourceInitial n =
      ((doublingWeights (n-1).log2 1).reverse, (n-1).log2-1, n-1-2^(n-1).log2) := by
  simp [olderCoveringSourceInitial, older_covering_doubling_power_range, List.map_reverse]
  rfl

theorem older_covering_source_loop_contract (n : Nat) (hn : 3 ≤ n) :
    OlderCoveringSourceSafe (n-1).log2 (olderCoveringSourceInitial n) ∧
    (olderCoveringSourceRun (n-1).log2 (olderCoveringSourceInitial n)).2.2 = 0 ∧
    olderCoveringSourceWeights n = (olderComputedCoveringWeights n).reverse ∧
    (olderCoveringSourceWeights n).length = (n-1).log2 ∧
    (olderCoveringSourceWeights n).sum = n-2 := by
  obtain ⟨hl, hu⟩ := log2_power_bracket (n-1) (by omega)
  have hc : n-1-2^(n-1).log2 ≤ 1*(2^(n-1).log2-1) := by
    simp only [Nat.pow_succ] at hu
    omega
  have h := older_covering_source_run_model (n-1).log2 1
    (n-1-2^(n-1).log2) [] (by omega) hc
  have hs : OlderCoveringSourceSafe (n-1).log2 (olderCoveringSourceInitial n) := by
    simpa [older_covering_source_initial_reverse] using h.1
  have hz : (olderCoveringSourceRun (n-1).log2 (olderCoveringSourceInitial n)).2.2 = 0 := by
    simpa [older_covering_source_initial_reverse] using h.2.2
  have hw : olderCoveringSourceWeights n = (olderComputedCoveringWeights n).reverse := by
    simpa [olderCoveringSourceWeights, older_covering_source_initial_reverse,
      olderComputedCoveringWeights] using h.2.1
  refine ⟨hs, hz, hw, ?_, ?_⟩
  · rw [hw, List.length_reverse, older_computed_covering_auxiliary_count]
  · rw [hw, List.sum_reverse]
    exact (corrected_covering_weight_loop n hn).2.2

end CryptoQUBO
