module
public import CryptoQUBO.OlderCovering
@[expose] public section
namespace CryptoQUBO

def clauseLiteralAssignment {n : Nat} (flags x : Assignment n) : Assignment n :=
  fun i => Bool.xor (x i) (flags i)

theorem clause_literal_assignment_involution {n : Nat} (flags x : Assignment n) :
    clauseLiteralAssignment flags (clauseLiteralAssignment flags x) = x := by
  funext i
  exact xor_complement_involution (x i) (flags i)

theorem complement_join_assignment (n m : Nat) (flags x : Assignment n)
    (s : Assignment m) :
    (fun i => Bool.xor (joinAssignment x s i)
      (joinAssignment flags (fun _ => false : Assignment m) i)) =
      joinAssignment (clauseLiteralAssignment flags x) s := by
  funext i
  by_cases hi : i.val < n <;>
    simp [joinAssignment,hi,clauseLiteralAssignment]

def flipInputQubo (n m : Nat) (flags : Assignment n)
    (q : Quadratic (n+m)) : Quadratic (n+m) :=
  termsCompile (complementTerms (joinAssignment flags (fun _ => false : Assignment m))
    (quadraticTermList q))

theorem flip_input_qubo_eval (n m : Nat) (flags x : Assignment n)
    (q : Quadratic (n+m)) (s : Assignment m) :
    (flipInputQubo n m flags q).eval (joinAssignment x s) =
      q.eval (joinAssignment (clauseLiteralAssignment flags x) s) := by
  rw [flipInputQubo,termsCompile_correct,complement_terms_eval,
    complement_join_assignment,quadratic_term_list_eval]

def olderSignedGeneralClauseQubo (n : Nat) (flags : Assignment n) :
    Quadratic (n+(n-1).log2) :=
  flipInputQubo n (n-1).log2 flags (olderGeneralClauseQubo n)

theorem older_signed_general_clause_realizes_cost (n : Nat) (flags : Assignment n)
    (hn : 3 ≤ n) :
    RealizesCost
      (fun (x : Assignment n) (s : Assignment (n-1).log2) =>
        (olderSignedGeneralClauseQubo n flags).eval (joinAssignment x s))
      (fun x => if disjunction n (clauseLiteralAssignment flags x) then 0 else 1) := by
  have he := older_general_clause_realizes_cost n hn
  refine ⟨?_,?_⟩
  · intro x s
    rw [olderSignedGeneralClauseQubo,flip_input_qubo_eval]
    exact he.lower_bound (clauseLiteralAssignment flags x) s
  · intro x
    obtain ⟨s,hs⟩ := he.attained (clauseLiteralAssignment flags x)
    refine ⟨s,?_⟩
    rw [olderSignedGeneralClauseQubo,flip_input_qubo_eval]
    exact hs

theorem older_signed_general_clause_encodes (n : Nat) (flags : Assignment n)
    (hn : 3 ≤ n) :
    Encodes
      (fun (x : Assignment n) (s : Assignment (n-1).log2) =>
        (olderSignedGeneralClauseQubo n flags).eval (joinAssignment x s))
      (fun x => disjunction n (clauseLiteralAssignment flags x) = true) :=
  unit_cost_encodes _ _ (older_signed_general_clause_realizes_cost n flags hn)

theorem signed_disjunction_auxiliary_log_lower_bound (n m : Nat)
    (flags : Assignment n) (hn : 2 ≤ n) (q : Quadratic (n+m))
    (he : Encodes (fun (x : Assignment n) (s : Assignment m) =>
        q.eval (joinAssignment x s))
      (fun x => disjunction n (clauseLiteralAssignment flags x) = true)) :
    (n-1).log2 ≤ m := by
  apply disjunction_auxiliary_log_lower_bound n m hn (flipInputQubo n m flags q)
  refine ⟨?_,?_⟩
  · intro x s
    change 0 ≤ (flipInputQubo n m flags q).eval (joinAssignment x s)
    rw [flip_input_qubo_eval]
    exact he.nonnegative (clauseLiteralAssignment flags x) s
  · intro x
    simp only [flip_input_qubo_eval]
    have hz := he.zero_iff (clauseLiteralAssignment flags x)
    rw [clause_literal_assignment_involution] at hz
    exact hz

theorem older_signed_general_clause_optimal (n : Nat) (flags : Assignment n)
    (hn : 3 ≤ n) :
    RealizesCost
      (fun (x : Assignment n) (s : Assignment (n-1).log2) =>
        (olderSignedGeneralClauseQubo n flags).eval (joinAssignment x s))
      (fun x => if disjunction n (clauseLiteralAssignment flags x) then 0 else 1) ∧
    (∀ (m : Nat) (q : Quadratic (n+m)),
      Encodes (fun (x : Assignment n) (s : Assignment m) => q.eval (joinAssignment x s))
        (fun x => disjunction n (clauseLiteralAssignment flags x) = true) →
      (n-1).log2 ≤ m) := by
  refine ⟨older_signed_general_clause_realizes_cost n flags hn,?_⟩
  intro m q he
  exact signed_disjunction_auxiliary_log_lower_bound n m flags (by omega) q he


theorem flip_input_encodes (n m : Nat) (flags : Assignment n)
    (q : Quadratic (n+m)) (relation : Assignment n → Prop)
    (he : Encodes (fun (x : Assignment n) (s : Assignment m) => q.eval (joinAssignment x s))
      relation) :
    Encodes
      (fun (x : Assignment n) (s : Assignment m) => (flipInputQubo n m flags q).eval (joinAssignment x s))
      (fun x => relation (clauseLiteralAssignment flags x)) := by
  refine ⟨?_,?_⟩
  · intro x s
    change 0 ≤ (flipInputQubo n m flags q).eval (joinAssignment x s)
    rw [flip_input_qubo_eval]
    exact he.nonnegative (clauseLiteralAssignment flags x) s
  · intro x
    simp only [flip_input_qubo_eval]
    exact he.zero_iff (clauseLiteralAssignment flags x)

theorem flip_input_realizes_cost (n m : Nat) (flags : Assignment n)
    (q : Quadratic (n+m)) (cost : Assignment n → Int)
    (he : RealizesCost
      (fun (x : Assignment n) (s : Assignment m) => q.eval (joinAssignment x s)) cost) :
    RealizesCost
      (fun (x : Assignment n) (s : Assignment m) => (flipInputQubo n m flags q).eval (joinAssignment x s))
      (fun x => cost (clauseLiteralAssignment flags x)) := by
  refine ⟨?_,?_⟩
  · intro x s
    rw [flip_input_qubo_eval]
    exact he.lower_bound (clauseLiteralAssignment flags x) s
  · intro x
    obtain ⟨s,hs⟩ := he.attained (clauseLiteralAssignment flags x)
    refine ⟨s,?_⟩
    rw [flip_input_qubo_eval]
    exact hs

end CryptoQUBO
