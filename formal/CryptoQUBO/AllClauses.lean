module
public import CryptoQUBO.SignedGeneralClause
@[expose] public section
namespace CryptoQUBO

def smallDisjunctionQubo (n : Nat) : Quadratic (n+(n-1).log2) :=
  { constant := 1, linear := fun _ => -1, pair := fun _ _ => 1 }

theorem small_disjunction_eval (n : Nat) (hn : n ≤ 2)
    (x : Assignment n) (s : Assignment (n-1).log2) :
    (smallDisjunctionQubo n).eval (joinAssignment x s) =
      if disjunction n x then 0 else 1 := by
  have hcases : n=0 ∨ n=1 ∨ n=2 := by omega
  rcases hcases with h | h | h <;> subst n
  · simp [smallDisjunctionQubo,Quadratic.eval,joinAssignment,disjunction]
  · cases hx : x 0 <;> simp [smallDisjunctionQubo,Quadratic.eval,joinAssignment,
      disjunction,List.ofFn_succ,bit,hx]
  · cases hx : x 0 <;> cases hy : x 1 <;>
      simp [smallDisjunctionQubo,Quadratic.eval,joinAssignment,disjunction,
        List.ofFn_succ,bit,hx,hy]

theorem small_disjunction_unit_cost (n : Nat) (hn : n ≤ 2) :
    RealizesCost
      (fun (x : Assignment n) (s : Assignment (n-1).log2) =>
        (smallDisjunctionQubo n).eval (joinAssignment x s))
      (fun x => if disjunction n x then 0 else 1) := by
  refine ⟨?_,?_⟩
  · intro x s
    rw [small_disjunction_eval n hn]
    exact Int.le_refl _
  · intro x; exact ⟨(fun _ => false),small_disjunction_eval n hn x _⟩

def optimalDisjunctionQubo (n : Nat) : Quadratic (n+(n-1).log2) :=
  if 3 ≤ n then olderGeneralClauseQubo n else smallDisjunctionQubo n

theorem optimal_disjunction_unit_cost (n : Nat) :
    RealizesCost
      (fun (x : Assignment n) (s : Assignment (n-1).log2) =>
        (optimalDisjunctionQubo n).eval (joinAssignment x s))
      (fun x => if disjunction n x then 0 else 1) := by
  by_cases hn : 3 ≤ n
  · simpa only [optimalDisjunctionQubo,hn,ite_true] using older_general_clause_realizes_cost n hn
  · simpa only [optimalDisjunctionQubo,hn,ite_false] using small_disjunction_unit_cost n (by omega)

def optimalSignedClauseQubo (n : Nat) (flags : Assignment n) :
    Quadratic (n+(n-1).log2) :=
  flipInputQubo n (n-1).log2 flags (optimalDisjunctionQubo n)

theorem optimal_signed_clause_unit_cost (n : Nat) (flags : Assignment n) :
    RealizesCost
      (fun (x : Assignment n) (s : Assignment (n-1).log2) =>
        (optimalSignedClauseQubo n flags).eval (joinAssignment x s))
      (fun x => if disjunction n (clauseLiteralAssignment flags x) then 0 else 1) := by
  exact flip_input_realizes_cost n (n-1).log2 flags (optimalDisjunctionQubo n)
    (fun x => if disjunction n x then 0 else 1) (optimal_disjunction_unit_cost n)

theorem optimal_signed_clause_encodes (n : Nat) (flags : Assignment n) :
    Encodes
      (fun (x : Assignment n) (s : Assignment (n-1).log2) =>
        (optimalSignedClauseQubo n flags).eval (joinAssignment x s))
      (fun x => disjunction n (clauseLiteralAssignment flags x) = true) :=
  unit_cost_encodes _ _ (optimal_signed_clause_unit_cost n flags)

theorem optimal_signed_clause_auxiliary_minimum (n m : Nat) (flags : Assignment n)
    (q : Quadratic (n+m))
    (he : Encodes
      (fun (x : Assignment n) (s : Assignment m) => q.eval (joinAssignment x s))
      (fun x => disjunction n (clauseLiteralAssignment flags x) = true)) :
    (n-1).log2 ≤ m := by
  by_cases hn : 2 ≤ n
  · exact signed_disjunction_auxiliary_log_lower_bound n m flags hn q he
  · have hcases : n=0 ∨ n=1 := by omega
    rcases hcases with h | h <;> subst n <;> simp

theorem optimal_signed_clause_optimal (n : Nat) (flags : Assignment n) :
    RealizesCost
      (fun (x : Assignment n) (s : Assignment (n-1).log2) =>
        (optimalSignedClauseQubo n flags).eval (joinAssignment x s))
      (fun x => if disjunction n (clauseLiteralAssignment flags x) then 0 else 1) ∧
    ∀ m (q : Quadratic (n+m)),
      Encodes (fun (x : Assignment n) (s : Assignment m) => q.eval (joinAssignment x s))
        (fun x => disjunction n (clauseLiteralAssignment flags x) = true) →
        (n-1).log2 ≤ m :=
  ⟨optimal_signed_clause_unit_cost n flags,
    fun m q he => optimal_signed_clause_auxiliary_minimum n m flags q he⟩
end CryptoQUBO
