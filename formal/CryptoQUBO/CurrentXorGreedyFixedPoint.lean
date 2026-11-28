module
public import CryptoQUBO.CurrentXorGreedyPass
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def currentXorGreedyWeight (rows : List (String × (Finset String × Bool))) : Nat :=
  (rows.map (fun row => row.2.1.card)).sum

/-- Return the previous best, including on equal-weight candidates. -/
def currentXorGreedyFixedPoint (rows : List (String × (Finset String × Bool))) :
    List (String × (Finset String × Bool)) :=
  let candidate := currentXorGreedyPass [] rows
  if _lower : currentXorGreedyWeight candidate < currentXorGreedyWeight rows then
    currentXorGreedyFixedPoint candidate
  else rows
termination_by currentXorGreedyWeight rows

theorem current_xor_greedy_fixed_point_complete
    (rows : List (String × (Finset String × Bool))) :
    (∀ value,CurrentXorGreedyTruth (currentXorGreedyFixedPoint rows) value ↔
      CurrentXorGreedyTruth rows value) ∧
    (currentXorGreedyFixedPoint rows).map Prod.fst=rows.map Prod.fst := by
  have correct : ∀ n,∀ rows : List (String × (Finset String × Bool)),
      currentXorGreedyWeight rows=n →
      (∀ value,CurrentXorGreedyTruth (currentXorGreedyFixedPoint rows) value ↔
        CurrentXorGreedyTruth rows value) ∧
      (currentXorGreedyFixedPoint rows).map Prod.fst=rows.map Prod.fst := by
    intro n
    induction n using Nat.strong_induction_on with
    | h n ih =>
      intro rows hn
      rw [currentXorGreedyFixedPoint]
      split
      · next lower =>
        have prior := ih _ (by simpa only [← hn] using lower) _ rfl
        exact ⟨fun value => (prior.1 value).trans
          (current_xor_greedy_empty_bank_complete rows value),
          prior.2.trans (current_xor_greedy_pass_output_order [] rows)⟩
      · exact ⟨fun _ => Iff.rfl,rfl⟩
  exact correct _ rows rfl

def currentXorGreedyNonOptimizingReturn (fixedPoint : Bool)
    (rows : List (String × (Finset String × Bool))) :
    List (String × (Finset String × Bool)) :=
  if fixedPoint then currentXorGreedyFixedPoint rows else rows

theorem current_xor_greedy_nonoptimizing_return_complete (fixedPoint : Bool)
    (rows : List (String × (Finset String × Bool))) :
    (∀ value,CurrentXorGreedyTruth (currentXorGreedyNonOptimizingReturn fixedPoint rows) value ↔
      CurrentXorGreedyTruth rows value) ∧
    (currentXorGreedyNonOptimizingReturn fixedPoint rows).map Prod.fst=rows.map Prod.fst := by
  cases fixedPoint with
  | false => exact ⟨fun _ => Iff.rfl,rfl⟩
  | true => exact current_xor_greedy_fixed_point_complete rows

end CryptoQUBO
