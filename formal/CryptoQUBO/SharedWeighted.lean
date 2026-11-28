module
public import CryptoQUBO.Composition
@[expose] public section
namespace CryptoQUBO

def sharedWeightedEnergy {X A C : Type} (weight : C → Int)
    (energy : X → C → A → Int) (clauses : List C) (x : X) (a : A) : Int :=
  (clauses.map (fun c => weight c * energy x c a)).sum

def sharedWeightedCost {X C : Type} (weight : C → Int)
    (cost : X → C → Int) (clauses : List C) (x : X) : Int :=
  (clauses.map (fun c => weight c * cost x c)).sum

/-- A common minimizer permits auxiliary reuse even for unsatisfiable objectives. -/
theorem shared_weighted_realizes_cost {X A C : Type}
    (weight : C → Int) (energy : X → C → A → Int)
    (cost : X → C → Int) (witness : X → A) (clauses : List C)
    (hw : ∀ c ∈ clauses, 0 ≤ weight c)
    (hl : ∀ c ∈ clauses, ∀ x a, cost x c ≤ energy x c a)
    (ha : ∀ c ∈ clauses, ∀ x, energy x c (witness x) = cost x c) :
    RealizesCost (sharedWeightedEnergy weight energy clauses)
      (sharedWeightedCost weight cost clauses) := by
  refine ⟨?_,?_⟩
  · intro x a
    induction clauses with
    | nil => simp [sharedWeightedEnergy,sharedWeightedCost]
    | cons c cs ih =>
      have hwc := hw c (by simp)
      have hlc := hl c (by simp) x a
      have hc := Int.mul_le_mul_of_nonneg_left hlc hwc
      have ht := ih
        (fun d hd => hw d (by simp [hd]))
        (fun d hd => hl d (by simp [hd]))
        (fun d hd => ha d (by simp [hd]))
      simp only [sharedWeightedEnergy,sharedWeightedCost,List.map_cons,List.sum_cons] at *
      omega
  · intro x
    refine ⟨witness x,?_⟩
    unfold sharedWeightedEnergy sharedWeightedCost
    congr 1
    apply List.map_congr_left
    intro c hc
    rw [ha c hc x]

end CryptoQUBO
