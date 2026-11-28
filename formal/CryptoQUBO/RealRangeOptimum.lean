module
public import CryptoQUBO.RealConstructionOptimum
public import CryptoQUBO.RangeMinimum
@[expose] public section
namespace CryptoQUBO
open scoped BigOperators

noncomputable def realRangeWireCoordinate {total r m : Nat}
    (wires : Fin total → QWire (r+m)) (a : Assignment m) (i : Fin total) :
    MvPolynomial (Fin r) ℝ :=
  match wires i with
  | .constant b => MvPolynomial.C (realBit b)
  | .variable j => realAuxiliaryCoordinate (n:=r) a j

theorem real_range_wire_coordinate_eval {total r m : Nat}
    (wires : Fin total → QWire (r+m)) (a : Assignment m) (i : Fin total)
    (x : Assignment r) :
    MvPolynomial.eval (realBoolVector x) (realRangeWireCoordinate wires a i)=
      realBit (wireEval (joinAssignment x a) (wires i)) := by
  unfold realRangeWireCoordinate
  cases hw : wires i with
  | constant b => simp [MvPolynomial.eval_C,wireEval]
  | «variable» j =>
    rw [real_auxiliary_coordinate_eval,real_degree_join_assignment]
    rfl

theorem real_range_wire_coordinate_degree {total r m : Nat}
    (wires : Fin total → QWire (r+m)) (a : Assignment m) (i : Fin total) :
    (realRangeWireCoordinate wires a i).totalDegree≤1 := by
  unfold realRangeWireCoordinate
  cases hw : wires i with
  | constant b => simp [MvPolynomial.totalDegree_C]
  | «variable» j => exact real_auxiliary_coordinate_degree (n:=r) a j

noncomputable def realRangeWireQuadratic {total r m : Nat}
    (c : ℝ) (Q : Fin total → Fin total → ℝ)
    (wires : Fin total → QWire (r+m)) (a : Assignment m) : MvPolynomial (Fin r) ℝ :=
  MvPolynomial.C c+∑ i : Fin total, ∑ j : Fin total,
    realRangeWireCoordinate wires a i * MvPolynomial.C (Q i j) *
      realRangeWireCoordinate wires a j

theorem real_range_wire_quadratic_eval {total r m : Nat}
    (c : ℝ) (Q : Fin total → Fin total → ℝ)
    (wires : Fin total → QWire (r+m)) (a : Assignment m) (x : Assignment r) :
    MvPolynomial.eval (realBoolVector x) (realRangeWireQuadratic c Q wires a)=
      c+realBoolMatrixEnergy Q (fun i => wireEval (joinAssignment x a) (wires i)) := by
  unfold realRangeWireQuadratic
  simp only [MvPolynomial.eval_add,MvPolynomial.eval_C,MvPolynomial.eval_sum,
    MvPolynomial.eval_mul,real_range_wire_coordinate_eval]
  rfl

theorem real_range_wire_quadratic_degree {total r m : Nat}
    (c : ℝ) (Q : Fin total → Fin total → ℝ)
    (wires : Fin total → QWire (r+m)) (a : Assignment m) :
    (realRangeWireQuadratic c Q wires a).totalDegree≤2 := by
  classical
  unfold realRangeWireQuadratic
  apply le_trans (MvPolynomial.totalDegree_add _ _)
  apply max_le
  · simp [MvPolynomial.totalDegree_C]
  · apply MvPolynomial.totalDegree_finsetSum_le
    intro i _
    apply MvPolynomial.totalDegree_finsetSum_le
    intro j _
    have h₁:=real_range_wire_coordinate_degree wires a i
    have h₂:=real_range_wire_coordinate_degree wires a j
    have h₃:=MvPolynomial.totalDegree_mul
      (realRangeWireCoordinate wires a i) (MvPolynomial.C (Q i j))
    have h₄:=MvPolynomial.totalDegree_mul
      (realRangeWireCoordinate wires a i * MvPolynomial.C (Q i j))
      (realRangeWireCoordinate wires a j)
    simp only [MvPolynomial.totalDegree_C] at h₃
    omega

noncomputable def realRangeWireProduct {total r m : Nat}
    (c : ℝ) (Q : Fin total → Fin total → ℝ)
    (wires : Fin total → QWire (r+m)) : MvPolynomial (Fin r) ℝ :=
  ∏ a : Assignment m, realRangeWireQuadratic c Q wires a

theorem real_range_wire_product_eval {total r m : Nat}
    (c : ℝ) (Q : Fin total → Fin total → ℝ)
    (wires : Fin total → QWire (r+m)) (x : Assignment r) :
    MvPolynomial.eval (realBoolVector x) (realRangeWireProduct c Q wires)=
      ∏ a : Assignment m,
        (c+realBoolMatrixEnergy Q (fun i => wireEval (joinAssignment x a) (wires i))) := by
  classical
  unfold realRangeWireProduct
  rw [MvPolynomial.eval_prod]
  apply Finset.prod_congr rfl
  intro a _
  exact real_range_wire_quadratic_eval c Q wires a x

theorem real_range_wire_product_degree {total r m : Nat}
    (c : ℝ) (Q : Fin total → Fin total → ℝ)
    (wires : Fin total → QWire (r+m)) :
    (realRangeWireProduct c Q wires).totalDegree≤2^(m+1) := by
  classical
  unfold realRangeWireProduct
  apply le_trans (MvPolynomial.totalDegree_finsetProd _ _)
  have h : (∑ a : Assignment m, (realRangeWireQuadratic c Q wires a).totalDegree)≤
      ∑ _a : Assignment m, 2 :=
    Finset.sum_le_sum (fun a _ => real_range_wire_quadratic_degree c Q wires a)
  simpa [Fintype.card_fun,Fintype.card_bool,Nat.pow_succ,Nat.mul_comm] using h

theorem real_range_fixed_primary_product_eval (r k m : Nat) (fixed : Assignment k)
    (c : ℝ) (Q : Fin ((r+k)+m) → Fin ((r+k)+m) → ℝ) (x : Assignment r) :
    MvPolynomial.eval (realBoolVector x)
      (realRangeWireProduct c Q (restrictPrimaryWires r k m fixed))=
      ∏ a : Assignment m, (c+realBoolMatrixEnergy Q (joinAssignment (joinAssignment x fixed) a)) := by
  rw [real_range_wire_product_eval]
  apply Finset.prod_congr rfl
  intro a _
  rw [restrict_primary_wires_eval]

theorem real_range_fixed_primary_vertex_capacity (r k m : Nat) (fixed : Assignment k)
    (v : Assignment r) (c : ℝ) (Q : Fin ((r+k)+m) → Fin ((r+k)+m) → ℝ)
    (hencoding : ∀ x : Assignment r,
      (∃ a : Assignment m, c+realBoolMatrixEnergy Q (joinAssignment (joinAssignment x fixed) a)=0)
      ↔ x≠v) :
    r≤2^(m+1) := by
  classical
  let p:=realRangeWireProduct c Q (restrictPrimaryWires r k m fixed)
  have hnonzero : MvPolynomial.eval (realBoolVector v) p≠0 := by
    rw [real_range_fixed_primary_product_eval]
    apply Finset.prod_ne_zero_iff.mpr
    intro a _ ha
    exact (hencoding v).mp ⟨a,ha⟩ rfl
  have hvanish : ∀ x : Assignment r, x≠v → MvPolynomial.eval (realBoolVector x) p=0 := by
    intro x hx
    rw [real_range_fixed_primary_product_eval]
    obtain ⟨a,ha⟩:=(hencoding x).mpr hx
    exact Finset.prod_eq_zero (Finset.mem_univ a) ha
  exact (real_boolean_vertex_polynomial_degree_lower_bound p v hnonzero hvanish).trans
    (real_range_wire_product_degree c Q _)

theorem real_range_fixed_primary_vertex_log_lower (r k m : Nat) (fixed : Assignment k)
    (v : Assignment r) (c : ℝ) (Q : Fin ((r+k)+m) → Fin ((r+k)+m) → ℝ)
    (hencoding : ∀ x : Assignment r,
      (∃ a : Assignment m, c+realBoolMatrixEnergy Q (joinAssignment (joinAssignment x fixed) a)=0)
      ↔ x≠v) :
    (r-1).log2≤m :=
  real_auxiliary_log_lower_of_degree_capacity _ _
    (real_range_fixed_primary_vertex_capacity r k m fixed v c Q hencoding)

theorem real_range_positive_interval_log_lower (arity lower upper m : Nat)
    (hl : 1≤lower) (hlu : lower<upper) (hu : upper≤arity)
    (c : ℝ) (Q : Fin (arity+m) → Fin (arity+m) → ℝ)
    (hencoding : ∀ x : Assignment arity,
      (∃ a : Assignment m, c+realBoolMatrixEnergy Q (joinAssignment x a)=0) ↔
      lower≤population arity x ∧ population arity x≤upper) :
    (upper-lower).log2≤m := by
  let r:=upper-lower+1
  let k:=arity-r
  have hk : lower-1≤k := by omega
  have harity : arity=r+k := by omega
  revert hencoding Q
  rw [harity]
  intro Q hencoding
  let fixed:=prefixTruthAssignment k (lower-1)
  have hfix : population k fixed=lower-1 := population_prefix_truth k (lower-1) hk
  have hrestricted : ∀ x : Assignment r,
      (∃ a : Assignment m,
        c+realBoolMatrixEnergy Q (joinAssignment (joinAssignment x fixed) a)=0) ↔
      x≠(fun _ => false) := by
    intro x
    rw [hencoding,population_join_assignment,hfix]
    have hb:=population_bound r x
    have hz : lower≤population r x+(lower-1) ∧ population r x+(lower-1)≤upper ↔
        0<population r x := by omega
    rw [hz,population_positive_iff]
    exact (real_boolean_degree_or_disjunction r x).symm.trans
      (real_boolean_degree_or_iff_nonzero x)
  have hmin:=real_range_fixed_primary_vertex_log_lower r k m fixed (fun _ => false) c Q hrestricted
  have heq : r-1=upper-lower := by simp [r]
  rwa [heq] at hmin

theorem real_range_population_lt_iff_nonfull (n : Nat) (x : Assignment n) :
    population n x<n ↔ x≠(fun _ => true) := by
  have hc : 0<population n (fun i => !(x i)) ↔
      (fun i => !(x i))≠(fun _ => false) :=
    (population_positive_iff _ _).trans
      ((real_boolean_degree_or_disjunction _ _).symm.trans
        (real_boolean_degree_or_iff_nonzero _))
  rw [population_complement_assignment] at hc
  have hb:=population_bound n x
  have hbool : (fun i => !(x i))≠(fun _ => false) ↔ x≠(fun _ => true) := by
    constructor
    · intro hneg heq
      apply hneg
      funext i
      simp [heq]
    · intro hneg heq
      apply hneg
      funext i
      have hi:=congrFun heq i
      cases hxi : x i <;> simp [hxi] at hi ⊢
  rw [hbool] at hc
  exact (show population n x<n ↔ 0<n-population n x by omega).trans hc

theorem real_range_zero_lower_interval_log_lower (arity upper m : Nat)
    (hu : upper<arity)
    (c : ℝ) (Q : Fin (arity+m) → Fin (arity+m) → ℝ)
    (hencoding : ∀ x : Assignment arity,
      (∃ a : Assignment m, c+realBoolMatrixEnergy Q (joinAssignment x a)=0) ↔
      0≤population arity x ∧ population arity x≤upper) :
    upper.log2≤m := by
  let r:=upper+1
  let k:=arity-r
  have harity : arity=r+k := by omega
  revert hencoding Q
  rw [harity]
  intro Q hencoding
  let fixed : Assignment k:=fun _ => false
  have hrestricted : ∀ x : Assignment r,
      (∃ a : Assignment m,
        c+realBoolMatrixEnergy Q (joinAssignment (joinAssignment x fixed) a)=0) ↔
      x≠(fun _ => true) := by
    intro x
    rw [hencoding,population_join_assignment,population_all_false]
    simp only [Nat.add_zero,Nat.zero_le,true_and]
    rw [←real_range_population_lt_iff_nonfull]
    simp only [r]
    omega
  have hmin:=real_range_fixed_primary_vertex_log_lower r k m fixed (fun _ => true) c Q hrestricted
  simpa [r] using hmin

theorem real_range_arbitrary_real_auxiliary_log_lower (arity lower upper m : Nat)
    (hlu : lower<upper) (hu : upper≤arity) (hproper : 0<lower ∨ upper<arity)
    (c : ℝ) (Q : Fin (arity+m) → Fin (arity+m) → ℝ)
    (hencoding : ∀ x : Assignment arity,
      (∃ a : Assignment m, c+realBoolMatrixEnergy Q (joinAssignment x a)=0) ↔
      lower≤population arity x ∧ population arity x≤upper) :
    (upper-lower).log2≤m := by
  by_cases hl : lower=0
  · subst lower
    have hup : upper<arity := by omega
    simpa using real_range_zero_lower_interval_log_lower arity upper m hup c Q hencoding
  · exact real_range_positive_interval_log_lower arity lower upper m (by omega) hlu hu c Q hencoding

theorem real_range_nat_matrix_encodes (arity lower upper : Nat) (hlu : lower≤upper) :
    RealEncodes (realJoinedIntegerMatrixEnergy (rangeBitsQubo arity (lower : Int) (upper-lower)))
      (fun x => lower≤population arity x ∧ population arity x≤upper) :=
  real_joined_matrix_encodes_of_int _ _ (range_nat_qubo_encodes arity lower upper hlu)

theorem real_range_population_interval_auxiliary_optimal (arity lower upper : Nat)
    (hlu : lower≤upper) (hu : upper≤arity) :
    (∃ q : Quadratic (arity+intervalMinimumAuxiliary arity lower upper),
      RealEncodes (realJoinedIntegerMatrixEnergy q)
        (fun x => lower≤population arity x ∧ population arity x≤upper)) ∧
    (∀ (m : Nat) (c : ℝ) (Q : Fin (arity+m) → Fin (arity+m) → ℝ),
      RealEncodes (fun (x : Assignment arity) (a : Assignment m) =>
        c+realBoolMatrixEnergy Q (joinAssignment x a))
        (fun x => lower≤population arity x ∧ population arity x≤upper) →
      intervalMinimumAuxiliary arity lower upper≤m) := by
  obtain ⟨⟨q,hq⟩,_⟩:=population_interval_auxiliary_optimal arity lower upper hlu hu
  refine ⟨⟨q,real_joined_matrix_encodes_of_int _ _ hq⟩,?_⟩
  intro m c Q he
  unfold intervalMinimumAuxiliary
  by_cases htaut : lower=0 ∧ upper=arity
  · simp [htaut]
  · rw [ite_eq_right htaut]
    by_cases heq : lower=upper
    · subst upper
      simp [Nat.log2_def]
    · have hp : 0<lower ∨ upper<arity := by
        by_cases hl : lower=0
        · subst lower
          exact Or.inr (by omega)
        · exact Or.inl (by omega)
      exact real_range_arbitrary_real_auxiliary_log_lower arity lower upper m
        (by omega) hu hp c Q he.zero_iff

end CryptoQUBO
