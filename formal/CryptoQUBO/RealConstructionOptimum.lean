module
public import CryptoQUBO.RealParityPhase
public import CryptoQUBO.RealIntegerQubo
public import CryptoQUBO.AllClauses
public import CryptoQUBO.XorOutput
@[expose] public section
namespace CryptoQUBO
open scoped BigOperators
open Finset

noncomputable def realJoinedIntegerMatrixEnergy {n m : Nat} (q : Quadratic (n+m))
    (x : Assignment n) (a : Assignment m) : ℝ :=
  (q.constant : ℝ)+realBoolMatrixEnergy (realIntegerQuadraticMatrix q)
    (realBooleanDegreeJoin x a)

theorem real_degree_join_assignment {n m : Nat} (x : Assignment n) (a : Assignment m) :
    realBooleanDegreeJoin x a=joinAssignment x a := by
  rfl

theorem real_joined_integer_matrix_eval {n m : Nat} (q : Quadratic (n+m))
    (x : Assignment n) (a : Assignment m) :
    realJoinedIntegerMatrixEnergy q x a=(q.eval (joinAssignment x a) : ℝ) := by
  unfold realJoinedIntegerMatrixEnergy
  rw [←real_integer_quadratic_matrix_energy,real_integer_quadratic_energy,
    real_degree_join_assignment]

theorem real_joined_matrix_encodes_of_int {n m : Nat} (q : Quadratic (n+m))
    (relation : Assignment n → Prop)
    (he : Encodes (fun (x : Assignment n) (a : Assignment m) =>
      q.eval (joinAssignment x a)) relation) :
    RealEncodes (realJoinedIntegerMatrixEnergy q) relation := by
  constructor
  · intro x a
    rw [real_joined_integer_matrix_eval]
    exact (real_cast_int_nonnegative_iff _).mpr (he.nonnegative x a)
  · intro x
    simp only [real_joined_integer_matrix_eval,real_cast_int_zero_iff]
    exact he.zero_iff x

theorem real_joined_matrix_realizes_cost_of_int {n m : Nat} (q : Quadratic (n+m))
    (cost : Assignment n → Int)
    (he : RealizesCost (fun (x : Assignment n) (a : Assignment m) =>
      q.eval (joinAssignment x a)) cost) :
    RealRealizesCost (realJoinedIntegerMatrixEnergy q) (fun x => (cost x : ℝ)) := by
  constructor
  · intro x a
    rw [real_joined_integer_matrix_eval]
    exact (real_cast_int_le_iff _ _).mpr (he.lower_bound x a)
  · intro x
    obtain ⟨a,ha⟩:=he.attained x
    refine ⟨a,?_⟩
    rw [real_joined_integer_matrix_eval,ha]

theorem real_boolean_degree_sign_nonzero {n : Nat} (x : Assignment n) :
    realBooleanDegreeSign x≠0 := by
  rcases real_boolean_degree_sign_values x with h|h <;> rw [h] <;> simp

theorem real_boolean_vertex_polynomial_degree_lower_bound {n : Nat}
    (p : MvPolynomial (Fin n) ℝ) (v : Assignment n)
    (hzero : MvPolynomial.eval (realBoolVector v) p≠0)
    (hvanish : ∀ x : Assignment n,x≠v →
      MvPolynomial.eval (realBoolVector x) p=0) :
    n≤p.totalDegree := by
  classical
  by_contra h
  have hd : p.totalDegree<n := Nat.lt_of_not_ge h
  have hcancel:=real_boolean_polynomial_alternating_zero p hd
  have heq : realBooleanAlternating p=
      realBooleanDegreeSign v*MvPolynomial.eval (realBoolVector v) p := by
    unfold realBooleanAlternating
    rw [Finset.sum_eq_single v]
    · intro x _ hx
      rw [hvanish x hx,mul_zero]
    · simp
  exact (mul_ne_zero (real_boolean_degree_sign_nonzero v) hzero) (heq.symm.trans hcancel)

theorem real_vertex_arbitrary_real_auxiliary_lower_bound {n m : Nat}
    (c : ℝ) (Q : Fin (n+m) → Fin (n+m) → ℝ) (v : Assignment n)
    (hencoding : ∀ x : Assignment n,
      (∃ a : Assignment m,c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x a)=0) ↔
      x≠v) :
    n≤2^(m+1) := by
  classical
  have hzero : MvPolynomial.eval (realBoolVector v) (realAuxiliaryProduct c Q)≠0 := by
    rw [real_auxiliary_product_eval]
    apply Finset.prod_ne_zero_iff.mpr
    intro a _ ha
    exact ((hencoding v).mp ⟨a,ha⟩) rfl
  have hvanish : ∀ x : Assignment n,x≠v →
      MvPolynomial.eval (realBoolVector x) (realAuxiliaryProduct c Q)=0 := by
    intro x hx
    rw [real_auxiliary_product_eval]
    obtain ⟨a,ha⟩:=(hencoding x).mpr hx
    exact Finset.prod_eq_zero (Finset.mem_univ a) ha
  exact (real_boolean_vertex_polynomial_degree_lower_bound _ v hzero hvanish).trans
    (real_auxiliary_product_degree c Q)

theorem real_signed_clause_satisfaction_iff_nonvertex (n : Nat)
    (flags x : Assignment n) :
    disjunction n (clauseLiteralAssignment flags x)=true ↔ x≠flags := by
  rw [←real_boolean_degree_or_disjunction,real_boolean_degree_or_iff_nonzero]
  constructor
  · intro h hx
    subst x
    apply h
    funext i
    cases hi : flags i <;> simp [clauseLiteralAssignment,hi]
  · intro h hv
    apply h
    funext i
    have he:=congrFun hv i
    cases hf : flags i <;> cases hx : x i <;>
      simp [clauseLiteralAssignment,hf,hx] at he ⊢

theorem real_signed_clause_arbitrary_real_auxiliary_minimum {n m : Nat}
    (flags : Assignment n) (c : ℝ) (Q : Fin (n+m) → Fin (n+m) → ℝ)
    (he : RealEncodes
      (fun (x : Assignment n) (a : Assignment m) =>
        c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x a))
      (fun x => disjunction n (clauseLiteralAssignment flags x)=true)) :
    (n-1).log2≤m := by
  apply real_auxiliary_log_lower_of_degree_capacity
  apply real_vertex_arbitrary_real_auxiliary_lower_bound c Q flags
  intro x
  exact (he.zero_iff x).trans (real_signed_clause_satisfaction_iff_nonvertex n flags x)

theorem real_optimal_signed_clause_encodes (n : Nat) (flags : Assignment n) :
    RealEncodes (realJoinedIntegerMatrixEnergy (optimalSignedClauseQubo n flags))
      (fun x => disjunction n (clauseLiteralAssignment flags x)=true) := by
  exact real_joined_matrix_encodes_of_int _ _ (optimal_signed_clause_encodes n flags)

theorem real_optimal_signed_clause_unit_cost (n : Nat) (flags : Assignment n) :
    RealRealizesCost (realJoinedIntegerMatrixEnergy (optimalSignedClauseQubo n flags))
      (fun x => if disjunction n (clauseLiteralAssignment flags x) then (0 : ℝ) else 1) := by
  have h:=real_joined_matrix_realizes_cost_of_int _ _
    (optimal_signed_clause_unit_cost n flags)
  simpa only [apply_ite,Int.cast_zero,Int.cast_one] using h

theorem real_signed_clause_global_optimal (n : Nat) (flags : Assignment n) :
    RealRealizesCost (realJoinedIntegerMatrixEnergy (optimalSignedClauseQubo n flags))
      (fun x => if disjunction n (clauseLiteralAssignment flags x) then (0 : ℝ) else 1) ∧
    ∀ (m : Nat) (c : ℝ) (Q : Fin (n+m) → Fin (n+m) → ℝ),
      RealEncodes
        (fun (x : Assignment n) (a : Assignment m) =>
          c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x a))
        (fun x => disjunction n (clauseLiteralAssignment flags x)=true) →
      (n-1).log2≤m := by
  exact ⟨real_optimal_signed_clause_unit_cost n flags,
    fun _ c Q he => real_signed_clause_arbitrary_real_auxiliary_minimum flags c Q he⟩

def realSmallParityIntegerQubo (n : Nat) (phase : Bool) :
    Quadratic (n+(n-1).log2) where
  constant := if phase then 1 else 0
  linear := fun _ => if phase then -1 else 1
  pair := fun _ _ => 0

theorem real_small_parity_integer_eval (n : Nat) (hn : n≤1) (phase : Bool)
    (x : Assignment n) (a : Assignment (n-1).log2) :
    (realSmallParityIntegerQubo n phase).eval (joinAssignment x a)=
      if parity n x=phase then (0 : Int) else 1 := by
  have hcases : n=0 ∨ n=1 := by omega
  rcases hcases with h|h <;> subst n
  · cases phase <;> simp [realSmallParityIntegerQubo,Quadratic.eval,parity]
  · cases phase <;> cases hx : x 0 <;>
      simp [realSmallParityIntegerQubo,Quadratic.eval,parity,joinAssignment,
        List.ofFn_succ,bit,hx]

theorem real_parity_integer_minimum_unit_cost_all (n : Nat) (phase : Bool) :
    ∃ q : Quadratic (n+(n-1).log2),
      RealizesCost
        (fun (x : Assignment n) (a : Assignment (n-1).log2) =>
          q.eval (joinAssignment x a))
        (fun x => if parity n x=phase then (0 : Int) else 1) := by
  by_cases hn : 2≤n
  · exact parity_minimum_unit_cost n phase hn
  · refine ⟨realSmallParityIntegerQubo n phase,?_⟩
    constructor
    · intro x a
      rw [real_small_parity_integer_eval n (by omega)]
    · intro x
      exact ⟨(fun _ => false),real_small_parity_integer_eval n (by omega) phase x _⟩

theorem real_parity_minimum_unit_cost_all (n : Nat) (phase : Bool) :
    ∃ q : Quadratic (n+(n-1).log2),
      RealRealizesCost (realJoinedIntegerMatrixEnergy q)
        (fun x => if parity n x=phase then (0 : ℝ) else 1) := by
  obtain ⟨q,hq⟩:=real_parity_integer_minimum_unit_cost_all n phase
  refine ⟨q,?_⟩
  have h:=real_joined_matrix_realizes_cost_of_int q _ hq
  simpa only [apply_ite,Int.cast_zero,Int.cast_one] using h

theorem real_parity_global_optimal_all (n : Nat) (phase : Bool) :
    (∃ q : Quadratic (n+(n-1).log2),
      RealRealizesCost (realJoinedIntegerMatrixEnergy q)
        (fun x => if parity n x=phase then (0 : ℝ) else 1)) ∧
    ∀ (m : Nat) (c : ℝ) (Q : Fin (n+m) → Fin (n+m) → ℝ),
      RealEncodes
        (fun (x : Assignment n) (a : Assignment m) =>
          c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x a))
        (fun x => parity n x=phase) →
      (n-1).log2≤m := by
  refine ⟨real_parity_minimum_unit_cost_all n phase,?_⟩
  intro m c Q he
  exact real_XOR_phase_arbitrary_real_auxiliary_log_lower_bound c Q phase
    he.nonnegative he.zero_iff

theorem real_XOR_output_encodes (k : Nat) :
    RealEncodes (realJoinedIntegerMatrixEnergy (xorOutputQubo k))
      (fun x => x 0=parity k (fun i => x i.succ)) := by
  exact real_joined_matrix_encodes_of_int _ _ (xor_output_encodes_assignments k)

theorem real_XOR_output_unit_cost (k : Nat) :
    RealRealizesCost (realJoinedIntegerMatrixEnergy (xorOutputQubo k))
      (fun x => if x 0=parity k (fun i => x i.succ) then (0 : ℝ) else 1) := by
  have h:=xor_output_realizes_unit_cost k
  have hassign : RealizesCost
      (fun (x : Assignment (k+1)) (a : Assignment (xorOutputAuxiliaryCount k)) =>
        (xorOutputQubo k).eval (joinAssignment x a))
      (fun x => if x 0=parity k (fun i => x i.succ) then (0 : Int) else 1) := by
    constructor
    · intro x a
      have hp:=h.lower_bound (x 0,fun i => x i.succ) a
      change (if x 0=parity k (fun i => x i.succ) then (0 : Int) else 1)≤
        (xorOutputQubo k).eval
          (joinAssignment (Fin.cases (x 0) (fun i => x i.succ)) a) at hp
      rw [head_tail_assignment] at hp
      exact hp
    · intro x
      obtain ⟨a,ha⟩:=h.attained (x 0,fun i => x i.succ)
      refine ⟨a,?_⟩
      change (xorOutputQubo k).eval
        (joinAssignment (Fin.cases (x 0) (fun i => x i.succ)) a)=
        (if x 0=parity k (fun i => x i.succ) then (0 : Int) else 1) at ha
      rw [head_tail_assignment] at ha
      exact ha
  have hc:=real_joined_matrix_realizes_cost_of_int _ _ hassign
  simpa only [apply_ite,Int.cast_zero,Int.cast_one] using hc

theorem real_XOR_output_auxiliary_count_all (k : Nat) :
    xorOutputAuxiliaryCount k=k.log2 := by
  by_cases hk : 1≤k
  · exact xor_output_auxiliary_count k hk
  · have h0 : k=0 := by omega
    subst k
    rfl

theorem real_XOR_output_global_optimal_all (k : Nat) :
    RealRealizesCost (realJoinedIntegerMatrixEnergy (xorOutputQubo k))
      (fun x => if x 0=parity k (fun i => x i.succ) then (0 : ℝ) else 1) ∧
    xorOutputAuxiliaryCount k=k.log2 ∧
    ∀ (m : Nat) (c : ℝ) (Q : Fin (k+1+m) → Fin (k+1+m) → ℝ),
      RealEncodes
        (fun (x : Assignment (k+1)) (a : Assignment m) =>
          c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x a))
        (fun x => x 0=parity k (fun i => x i.succ)) →
      xorOutputAuxiliaryCount k≤m := by
  refine ⟨real_XOR_output_unit_cost k,real_XOR_output_auxiliary_count_all k,?_⟩
  intro m c Q he
  rw [real_XOR_output_auxiliary_count_all]
  exact real_XOR_strong_equivalence_real_auxiliary_log_lower_bound c Q
    he.nonnegative he.zero_iff

end CryptoQUBO
