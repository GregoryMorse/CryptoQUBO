module
public import CryptoQUBO.SignedGeneralClause
@[expose] public section
namespace CryptoQUBO

theorem population_all_false (n : Nat) : population n (fun _ => false) = 0 := by
  induction n with
  | zero => rfl
  | succ n ih => simp [population,natBit,ih]

theorem population_all_true (n : Nat) : population n (fun _ => true) = n := by
  induction n with
  | zero => rfl
  | succ n ih => simp [population,natBit,ih,Nat.add_comm]

theorem population_join_assignment (n m : Nat) (x : Assignment n) (s : Assignment m) :
    population (n+m) (joinAssignment x s) = population n x + population m s := by
  have hin (i : Fin n) :
      joinAssignment x s (i.castLE (Nat.le_add_right n m)) = x i :=
    joinAssignment_input x s i
  have haux (i : Fin m) : joinAssignment x s (i.natAdd n) = s i :=
    joinAssignment_aux x s i
  simp only [population_sum,List.ofFn_add,List.sum_append,hin,haux]

def prefixTruthAssignment (n count : Nat) : Assignment n :=
  fun i => decide (i.val < count)

theorem population_prefix_truth (n count : Nat) (hc : count ≤ n) :
    population n (prefixTruthAssignment n count) = count := by
  induction n generalizing count with
  | zero =>
    have he : count = 0 := by omega
    subst count
    rfl
  | succ n ih =>
    by_cases hz : count = 0
    · subst count
      have hf : prefixTruthAssignment (n+1) 0 = (fun _ => false) := by
        funext i
        simp [prefixTruthAssignment]
      rw [hf,population_all_false]
    · have hp : 0 < count := by omega
      have hh : prefixTruthAssignment (n+1) count 0 = true := by
        simp [prefixTruthAssignment,hp]
      have ht : (fun i : Fin n => prefixTruthAssignment (n+1) count i.succ) =
          prefixTruthAssignment n (count-1) := by
        funext i
        by_cases hi : i.val < count-1
        · have hi' : i.val+1 < count := by omega
          simp [prefixTruthAssignment,hi,hi']
        · have hi' : ¬ i.val+1 < count := by omega
          simp [prefixTruthAssignment,hi,hi']
      rw [population,hh,ht,ih (count-1) (by omega)]
      simp [natBit]
      omega

def restrictPrimaryWires (r k m : Nat) (fixed : Assignment k) :
    Fin ((r+k)+m) → QWire (r+m) :=
  fun i => if h1 : i.val < r then .variable ⟨i.val,by omega⟩
    else if h2 : i.val < r+k then .constant (fixed ⟨i.val-r,by omega⟩)
    else .variable ⟨i.val-k,by have ht := i.isLt; omega⟩

theorem restrict_primary_wires_eval (r k m : Nat) (fixed : Assignment k)
    (x : Assignment r) (s : Assignment m) :
    (fun i => wireEval (joinAssignment x s) (restrictPrimaryWires r k m fixed i)) =
      joinAssignment (joinAssignment x fixed) s := by
  funext i
  by_cases h1 : i.val < r
  · have h2 : i.val < r+k := by omega
    simp [restrictPrimaryWires,wireEval,joinAssignment,h1,h2]
  · by_cases h2 : i.val < r+k
    · simp [restrictPrimaryWires,wireEval,joinAssignment,h1,h2]
    · have h3 : ¬ i.val-k < r := by omega
      simp [restrictPrimaryWires,wireEval,joinAssignment,h1,h2,h3]
      congr 1
      apply Fin.ext
      change i.val-k-r = i.val-(r+k)
      omega

def restrictPrimaryQubo (r k m : Nat) (fixed : Assignment k)
    (q : Quadratic ((r+k)+m)) : Quadratic (r+m) :=
  termsCompile (specializeTerms (restrictPrimaryWires r k m fixed) (quadraticTermList q))

theorem restrict_primary_qubo_eval (r k m : Nat) (fixed : Assignment k)
    (q : Quadratic ((r+k)+m)) (x : Assignment r) (s : Assignment m) :
    (restrictPrimaryQubo r k m fixed q).eval (joinAssignment x s) =
      q.eval (joinAssignment (joinAssignment x fixed) s) := by
  rw [restrictPrimaryQubo,termsCompile_correct,specialize_terms_eval,
    restrict_primary_wires_eval,quadratic_term_list_eval]

theorem restrict_primary_encodes (r k m : Nat) (fixed : Assignment k)
    (q : Quadratic ((r+k)+m)) (relation : Assignment (r+k) → Prop)
    (he : Encodes (fun (x : Assignment (r+k)) (s : Assignment m) =>
      q.eval (joinAssignment x s)) relation) :
    Encodes (fun (x : Assignment r) (s : Assignment m) =>
      (restrictPrimaryQubo r k m fixed q).eval (joinAssignment x s))
      (fun x => relation (joinAssignment x fixed)) := by
  refine ⟨?_,?_⟩
  · intro x s
    change 0 ≤ (restrictPrimaryQubo r k m fixed q).eval (joinAssignment x s)
    rw [restrict_primary_qubo_eval]
    exact he.nonnegative (joinAssignment x fixed) s
  · intro x
    simp only [restrict_primary_qubo_eval]
    exact he.zero_iff (joinAssignment x fixed)

theorem positive_interval_auxiliary_log_lower_bound (arity lower upper m : Nat)
    (hl : 1 ≤ lower) (hlu : lower < upper) (hu : upper ≤ arity)
    (q : Quadratic (arity+m))
    (he : Encodes (fun (x : Assignment arity) (s : Assignment m) =>
      q.eval (joinAssignment x s))
      (fun x => lower ≤ population arity x ∧ population arity x ≤ upper)) :
    (upper-lower).log2 ≤ m := by
  let r := upper-lower+1
  let k := arity-r
  have hr : 2 ≤ r := by omega
  have hk : lower-1 ≤ k := by omega
  have harity : arity = r+k := by omega
  revert he q
  rw [harity]
  intro q he
  let fixed := prefixTruthAssignment k (lower-1)
  have hfix : population k fixed = lower-1 := population_prefix_truth k (lower-1) hk
  have hbase := restrict_primary_encodes r k m fixed q _ he
  have hrelation : (fun x : Assignment r =>
      lower ≤ population (r+k) (joinAssignment x fixed) ∧
        population (r+k) (joinAssignment x fixed) ≤ upper) =
      (fun x => disjunction r x = true) := by
    funext x
    apply propext
    simp only [population_join_assignment,hfix]
    rw [← population_positive_iff]
    have hb := population_bound r x
    omega
  rw [hrelation] at hbase
  have hmin := disjunction_auxiliary_log_lower_bound r m hr
    (restrictPrimaryQubo r k m fixed q) hbase
  have heq : r-1 = upper-lower := by simp [r]
  rwa [heq] at hmin

theorem positive_interval_auxiliary_optimal (arity lower upper : Nat)
    (hl : 1 ≤ lower) (hlu : lower < upper) (hu : upper ≤ arity) :
    (∃ q : Quadratic (arity+(upper-lower).log2),
      Encodes (fun (x : Assignment arity) (s : Assignment (upper-lower).log2) =>
        q.eval (joinAssignment x s))
        (fun x => lower ≤ population arity x ∧ population arity x ≤ upper)) ∧
    (∀ (m : Nat) (q : Quadratic (arity+m)),
      Encodes (fun (x : Assignment arity) (s : Assignment m) =>
        q.eval (joinAssignment x s))
        (fun x => lower ≤ population arity x ∧ population arity x ≤ upper) →
      (upper-lower).log2 ≤ m) := by
  refine ⟨?_,?_⟩
  · refine ⟨rangeBitsQubo arity (lower : Int) (upper-lower),?_⟩
    have he := rangeBitsQubo_correct arity (lower : Int) (upper-lower)
    refine ⟨he.nonnegative,?_⟩
    intro x
    rw [he.zero_iff]
    omega
  · intro m q he
    exact positive_interval_auxiliary_log_lower_bound arity lower upper m hl hlu hu q he


theorem population_complement_assignment (n : Nat) (x : Assignment n) :
    population n (fun i => !(x i)) = n-population n x := by
  induction n with
  | zero => rfl
  | succ n ih =>
    have ht := ih (fun i => x i.succ)
    have hb := population_bound n (fun i => x i.succ)
    cases hx : x 0 <;> simp [population,natBit,hx] at ht ⊢ <;> omega

theorem disjunction_complement_population (n : Nat) (x : Assignment n) :
    disjunction n (clauseLiteralAssignment (fun _ => true) x) = true ↔
      population n x < n := by
  have ha : clauseLiteralAssignment (fun _ => true) x = (fun i => !(x i)) := by
    funext i
    simp [clauseLiteralAssignment]
  rw [← population_positive_iff,ha,population_complement_assignment]
  have hb := population_bound n x
  omega

theorem zero_lower_interval_auxiliary_log_lower_bound (arity upper m : Nat)
    (hupper : 1 ≤ upper) (hu : upper < arity) (q : Quadratic (arity+m))
    (he : Encodes (fun (x : Assignment arity) (s : Assignment m) =>
      q.eval (joinAssignment x s))
      (fun x => 0 ≤ population arity x ∧ population arity x ≤ upper)) :
    upper.log2 ≤ m := by
  let r := upper+1
  let k := arity-r
  have hr : 2 ≤ r := by omega
  have harity : arity = r+k := by omega
  revert he q
  rw [harity]
  intro q he
  let fixed : Assignment k := fun _ => false
  have hbase := restrict_primary_encodes r k m fixed q _ he
  have hrelation : (fun x : Assignment r =>
      0 ≤ population (r+k) (joinAssignment x fixed) ∧
        population (r+k) (joinAssignment x fixed) ≤ upper) =
      (fun x => disjunction r (clauseLiteralAssignment (fun _ => true) x) = true) := by
    funext x
    apply propext
    simp only [population_join_assignment,fixed,population_all_false,Nat.add_zero,Nat.zero_le,true_and]
    rw [disjunction_complement_population]
    simp only [r]
    omega
  rw [hrelation] at hbase
  have hmin := signed_disjunction_auxiliary_log_lower_bound r m (fun _ => true) hr
    (restrictPrimaryQubo r k m fixed q) hbase
  simpa [r] using hmin

theorem range_auxiliary_log_lower_bound (arity lower upper m : Nat)
    (hlu : lower < upper) (hu : upper ≤ arity)
    (hproper : 0 < lower ∨ upper < arity) (q : Quadratic (arity+m))
    (he : Encodes (fun (x : Assignment arity) (s : Assignment m) =>
      q.eval (joinAssignment x s))
      (fun x => lower ≤ population arity x ∧ population arity x ≤ upper)) :
    (upper-lower).log2 ≤ m := by
  by_cases hl : lower = 0
  · subst lower
    have hup : upper < arity := by omega
    simpa using zero_lower_interval_auxiliary_log_lower_bound arity upper m (by omega) hup q he
  · exact positive_interval_auxiliary_log_lower_bound arity lower upper m (by omega) hlu hu q he

theorem range_nat_qubo_encodes (arity lower upper : Nat) (hlu : lower ≤ upper) :
    Encodes
      (fun (x : Assignment arity) (s : Assignment (upper-lower).log2) =>
        (rangeBitsQubo arity (lower : Int) (upper-lower)).eval (joinAssignment x s))
      (fun x => lower ≤ population arity x ∧ population arity x ≤ upper) := by
  have he := rangeBitsQubo_correct arity (lower : Int) (upper-lower)
  refine ⟨he.nonnegative,?_⟩
  intro x
  rw [he.zero_iff]
  omega

theorem range_auxiliary_optimal (arity lower upper : Nat)
    (hlu : lower < upper) (hu : upper ≤ arity)
    (hproper : 0 < lower ∨ upper < arity) :
    (∃ q : Quadratic (arity+(upper-lower).log2),
      Encodes (fun (x : Assignment arity) (s : Assignment (upper-lower).log2) =>
        q.eval (joinAssignment x s))
        (fun x => lower ≤ population arity x ∧ population arity x ≤ upper)) ∧
    (∀ (m : Nat) (q : Quadratic (arity+m)),
      Encodes (fun (x : Assignment arity) (s : Assignment m) =>
        q.eval (joinAssignment x s))
        (fun x => lower ≤ population arity x ∧ population arity x ≤ upper) →
      (upper-lower).log2 ≤ m) := by
  refine ⟨⟨rangeBitsQubo arity (lower : Int) (upper-lower),
    range_nat_qubo_encodes arity lower upper (by omega)⟩,?_⟩
  intro m q he
  exact range_auxiliary_log_lower_bound arity lower upper m hlu hu hproper q he

theorem full_interval_zero_auxiliary (arity : Nat) :
    ∃ q : Quadratic (arity+0),
      Encodes (fun (x : Assignment arity) (s : Assignment 0) =>
        q.eval (joinAssignment x s))
        (fun x => 0 ≤ population arity x ∧ population arity x ≤ arity) := by
  refine ⟨termsCompile ([] : List (QTerm (arity+0))),⟨?_,?_⟩⟩
  · intro x s
    change 0 ≤ (termsCompile ([] : List (QTerm (arity+0)))).eval (joinAssignment x s)
    simp [termsCompile_correct,termsEval]
  · intro x
    constructor
    · intro _
      exact ⟨Nat.zero_le _,population_bound arity x⟩
    · intro _
      exact ⟨Fin.elim0,by simp [termsCompile_correct,termsEval]⟩

def intervalMinimumAuxiliary (arity lower upper : Nat) : Nat :=
  if lower = 0 ∧ upper = arity then 0 else (upper-lower).log2

theorem population_interval_auxiliary_optimal (arity lower upper : Nat)
    (hlu : lower ≤ upper) (hu : upper ≤ arity) :
    (∃ q : Quadratic (arity+intervalMinimumAuxiliary arity lower upper),
      Encodes
        (fun (x : Assignment arity) (s : Assignment (intervalMinimumAuxiliary arity lower upper)) =>
          q.eval (joinAssignment x s))
        (fun x => lower ≤ population arity x ∧ population arity x ≤ upper)) ∧
    (∀ (m : Nat) (q : Quadratic (arity+m)),
      Encodes (fun (x : Assignment arity) (s : Assignment m) =>
        q.eval (joinAssignment x s))
        (fun x => lower ≤ population arity x ∧ population arity x ≤ upper) →
      intervalMinimumAuxiliary arity lower upper ≤ m) := by
  unfold intervalMinimumAuxiliary
  by_cases htaut : lower = 0 ∧ upper = arity
  · rw [ite_eq_left htaut]
    obtain ⟨hl,hupper⟩ := htaut
    subst lower
    subst upper
    exact ⟨full_interval_zero_auxiliary arity,fun m _ _ => Nat.zero_le m⟩
  · rw [ite_eq_right htaut]
    by_cases heq : lower = upper
    · subst upper
      have hw : (lower-lower).log2 = 0 := by simp [Nat.log2_def]
      refine ⟨⟨rangeBitsQubo arity (lower : Int) (lower-lower),
        range_nat_qubo_encodes arity lower lower (Nat.le_refl _)⟩,?_⟩
      intro m _ _
      rw [hw]
      exact Nat.zero_le m
    · have hp : 0 < lower ∨ upper < arity := by
        by_cases hl : lower = 0
        · subst lower
          apply Or.inr
          omega
        · exact Or.inl (by omega)
      exact range_auxiliary_optimal arity lower upper (by omega) hu hp

end CryptoQUBO
