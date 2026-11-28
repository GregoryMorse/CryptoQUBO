module
public import CryptoQUBO.CurrentRootSqueezingSource
public import CryptoQUBO.CurrentPairedParagraph
public import CryptoQUBO.RealRangeOptimum
@[expose] public section
namespace CryptoQUBO

theorem current_summary_range_paired_literal (n : Nat) (lower : Int) (span width : Nat)
    (hs : 0<span) (x : Assignment n) (s : Assignment width) :
    (rangeQuboWithWidth n lower span width).eval (joinAssignment x s)=
      (manuscriptEq19AffineQubo n width (rangeTargetAffine lower span width id)
        (rangeTargetAffine lower span width id++[.constant 1])).eval (joinAssignment x s) := by
  rw [rangeQuboWithWidth_correct,manuscript_eq19_affine_qubo_join]
  simp only [joinAssignment_input,joinAssignment_aux,manuscriptEq19Energy,
    affineEval_append,affineEval_cons,affineEval_nil,linearTermEval,Int.add_zero,
    rangeTargetAffine_correct]
  have hne : span≠0 := by omega
  cases width <;> simp [rangeRegisterEnergy,rangeTargetValue,adjacentPenalty,hne] <;> ring <;> simp

theorem current_summary_proper_minimal_paired (n lower upper : Nat)
    (hl : lower<upper) (hu : upper≤n) (hp : 0<lower ∨ upper<n) :
    (∃ f g : Affine (upper-lower).log2,
      Encodes (fun (x : Assignment n) (s : Assignment (upper-lower).log2) =>
        (manuscriptEq19AffineQubo n (upper-lower).log2 f g).eval (joinAssignment x s))
        (fun x => lower≤population n x ∧ population n x≤upper)) ∧
    (∀ (m : Nat) (c : ℝ) (Q : Fin (n+m) → Fin (n+m) → ℝ),
      RealEncodes (fun (x : Assignment n) (s : Assignment m) =>
        c+realBoolMatrixEnergy Q (joinAssignment x s))
        (fun x => lower≤population n x ∧ population n x≤upper) →
      (upper-lower).log2≤m) := by
  constructor
  · let f:=rangeTargetAffine (lower : Int) (upper-lower) (upper-lower).log2 id
    refine ⟨f,f++[.constant 1],?_⟩
    have he:=range_nat_qubo_encodes n lower upper (by omega)
    apply encodes_energy_congr he
    intro x s
    exact (current_summary_range_paired_literal n lower (upper-lower) (upper-lower).log2 (by omega) x s).symm
  · intro m c Q he
    exact real_range_arbitrary_real_auxiliary_log_lower n lower upper m hl hu hp c Q he.zero_iff

theorem current_summary_singleton_paired_literal (n : Nat) (lower : Int)
    (x : Assignment n) (s : Assignment 0) :
    (manuscriptEq19AffineQubo n 0 [.constant lower] [.constant lower]).eval (joinAssignment x s)=
      squarePenalty (population n x : Int) lower := by
  rw [manuscript_eq19_affine_qubo_join]
  simp [manuscriptEq19Energy,affineEval_cons,affineEval_nil,linearTermEval,squarePenalty,pow_two]

theorem current_summary_singleton_paired_encodes (n : Nat) (lower : Int) :
    Encodes (fun (x : Assignment n) (s : Assignment 0) =>
      (manuscriptEq19AffineQubo n 0 [.constant lower] [.constant lower]).eval (joinAssignment x s))
      (fun x => (population n x : Int)=lower) := by
  refine ⟨?_,?_⟩
  · intro x s
    change 0≤(manuscriptEq19AffineQubo n 0 [.constant lower] [.constant lower]).eval (joinAssignment x s)
    rw [current_summary_singleton_paired_literal]
    exact squarePenalty_nonnegative _ _
  · intro x
    constructor
    · rintro ⟨s,hs⟩;rw [current_summary_singleton_paired_literal] at hs
      exact (squarePenalty_zero_iff _ _).mp hs
    · intro h;exact ⟨Fin.elim0,by rw [current_summary_singleton_paired_literal,squarePenalty_zero_iff];exact h⟩

theorem current_summary_constant_full (n : Nat) :
    Encodes (fun (x : Assignment n) (s : Assignment 0) =>
      (termsCompile ([] : List (QTerm (n+0)))).eval (joinAssignment x s))
      (fun x => 0≤population n x ∧ population n x≤n) := by
  refine ⟨?_,?_⟩
  · intro x s;simp [termsCompile_correct,termsEval]
  · intro x
    constructor
    · intro _;exact ⟨Nat.zero_le _,population_bound n x⟩
    · intro _;exact ⟨Fin.elim0,by simp [termsCompile_correct,termsEval]⟩

theorem current_summary_constant_empty (n : Nat) (relation : Assignment n → Prop)
    (empty : ∀ x, ¬relation x) :
    Encodes (fun (x : Assignment n) (s : Assignment 0) =>
      (termsCompile ([.constant 1] : List (QTerm (n+0)))).eval (joinAssignment x s)) relation := by
  refine ⟨?_,?_⟩
  · intro x s;simp [termsCompile_correct,termsEval,termEval]
  · intro x;simp [termsCompile_correct,termsEval,termEval,empty x]

theorem current_summary_full_literal_impossible (n : Nat) (hn : 2≤n) (u v : Int) :
    ¬ ∀ x : Assignment n, ((population n x : Int)-u)*((population n x : Int)-v)=0 := by
  intro h
  have h0:=h (prefixTruthAssignment n 0)
  have h1:=h (prefixTruthAssignment n 1)
  have h2:=h (prefixTruthAssignment n 2)
  rw [population_prefix_truth n 0 (by omega)] at h0
  rw [population_prefix_truth n 1 (by omega)] at h1
  rw [population_prefix_truth n 2 hn] at h2
  have a:=(manuscript_eq19_integer_roots_zero _ _ _).mp h0
  have b:=(manuscript_eq19_integer_roots_zero _ _ _).mp h1
  have c:=(manuscript_eq19_integer_roots_zero _ _ _).mp h2
  rcases a with a|a <;> rcases b with b|b <;> rcases c with c|c <;> omega

theorem current_summary_full_zero_aux_Eq19_impossible (n : Nat) (hn : 2≤n)
    (f g : Affine 0) :
    ¬ Encodes (fun (x : Assignment n) (s : Assignment 0) =>
      (manuscriptEq19AffineQubo n 0 f g).eval (joinAssignment x s))
      (fun x => 0≤population n x ∧ population n x≤n) := by
  intro he
  apply current_summary_full_literal_impossible n hn (affineEval f Fin.elim0) (affineEval g Fin.elim0)
  intro x
  obtain ⟨s,hs⟩:=(he.zero_iff x).mpr ⟨Nat.zero_le _,population_bound n x⟩
  have se : s=Fin.elim0 := by funext i;exact Fin.elim0 i
  subst s
  simpa only [manuscript_eq19_affine_qubo_join,manuscriptEq19Energy] using hs

theorem current_summary_arbitrary_real_interval_minimum (n lower upper : Nat)
    (hl : lower≤upper) (hu : upper≤n) :
    (∃ q : Quadratic (n+intervalMinimumAuxiliary n lower upper),
      RealEncodes (realJoinedIntegerMatrixEnergy q)
        (fun x => lower≤population n x ∧ population n x≤upper)) ∧
    (∀ (m : Nat) (c : ℝ) (Q : Fin (n+m) → Fin (n+m) → ℝ),
      RealEncodes (fun (x : Assignment n) (s : Assignment m) =>
        c+realBoolMatrixEnergy Q (joinAssignment x s))
        (fun x => lower≤population n x ∧ population n x≤upper) →
      intervalMinimumAuxiliary n lower upper≤m) :=
  real_range_population_interval_auxiliary_optimal n lower upper hl hu

theorem current_summary_minimum_cases (n lower upper : Nat) :
    (lower=0 ∧ upper=n → intervalMinimumAuxiliary n lower upper=0) ∧
    (¬(lower=0 ∧ upper=n) → intervalMinimumAuxiliary n lower upper=(upper-lower).log2) ∧
    intervalMinimumAuxiliary n lower lower=0 := by
  constructor
  · intro h;simp only [intervalMinimumAuxiliary,ite_eq_left h]
  · constructor
    · intro h;simp only [intervalMinimumAuxiliary,ite_eq_right h]
    · have hz : (lower-lower).log2=0 := by simp only [Nat.sub_self];decide
      unfold intervalMinimumAuxiliary
      split_ifs <;> simp only [hz]

theorem current_summary_signed_interval_clip (n : Nat) (lower upper : Int)
    (x : Assignment n) :
    (lower≤(population n x : Int) ∧ (population n x : Int)≤upper) ↔
      0≤upper ∧ lower.toNat≤population n x ∧ population n x≤min n upper.toNat := by
  have hb:=population_bound n x
  omega

def currentSummaryIntervalMinimum (n : Nat) (lower upper : Int) : Nat :=
  if 0≤upper ∧ lower.toNat≤min n upper.toNat then
    intervalMinimumAuxiliary n lower.toNat (min n upper.toNat) else 0

/-- All signed bounds, including negative, clipped, reversed and unreachable
    intervals. The lower bound ranges over every real matrix and constant. -/
theorem current_summary_all_signed_interval_optimal (n : Nat) (lower upper : Int) :
    (∃ q : Quadratic (n+currentSummaryIntervalMinimum n lower upper),
      Encodes (fun (x : Assignment n) (s : Assignment (currentSummaryIntervalMinimum n lower upper)) =>
        q.eval (joinAssignment x s))
        (fun x => lower≤(population n x : Int) ∧ (population n x : Int)≤upper)) ∧
    (∀ (m : Nat) (c : ℝ) (Q : Fin (n+m) → Fin (n+m) → ℝ),
      RealEncodes (fun (x : Assignment n) (s : Assignment m) =>
        c+realBoolMatrixEnergy Q (joinAssignment x s))
        (fun x => lower≤(population n x : Int) ∧ (population n x : Int)≤upper) →
      currentSummaryIntervalMinimum n lower upper≤m) := by
  unfold currentSummaryIntervalMinimum
  by_cases hb : 0≤upper ∧ lower.toNat≤min n upper.toNat
  · rw [ite_eq_left hb]
    have hr (x : Assignment n) :
        (lower≤(population n x : Int) ∧ (population n x : Int)≤upper) ↔
          lower.toNat≤population n x ∧ population n x≤min n upper.toNat := by
      rw [current_summary_signed_interval_clip]
      simp only [hb.1,true_and]
    obtain ⟨⟨q,hq⟩,_⟩:=population_interval_auxiliary_optimal n lower.toNat
      (min n upper.toNat) hb.2 (Nat.min_le_left _ _)
    constructor
    · refine ⟨q,⟨hq.nonnegative,?_⟩⟩
      intro x
      rw [hq.zero_iff,hr]
    · intro m c Q he
      apply (real_range_population_interval_auxiliary_optimal n lower.toNat
        (min n upper.toNat) hb.2 (Nat.min_le_left _ _)).2 m c Q
      refine ⟨he.nonnegative,?_⟩
      intro x
      rw [he.zero_iff,hr]
  · rw [ite_eq_right hb]
    refine ⟨⟨termsCompile [.constant 1],?_⟩,fun m _ _ _ => Nat.zero_le m⟩
    apply current_summary_constant_empty
    intro x hx
    have hh:=(current_summary_signed_interval_clip n lower upper x).mp hx
    exact hb ⟨hh.1,hh.2.1.trans hh.2.2⟩

theorem current_summary_factor_population (n m : Nat) (f g : Affine m)
    (gap : manuscriptRootPairGap (affineEval f) (affineEval g))
    (x : Assignment n) (s : Assignment m) :
    0≤((population n x : Int)-affineEval f s)*((population n x : Int)-affineEval g s) ∧
      (((population n x : Int)-affineEval f s)*((population n x : Int)-affineEval g s)=0 ↔
        (population n x : Int)=affineEval f s ∨ (population n x : Int)=affineEval g s) := by
  have hg:=gap s
  have hd : (affineEval f s-affineEval g s).natAbs≤1 :=
    (current_root_absolute_gap_iff _ _).mpr ⟨by omega,by omega⟩
  simpa only [Int.one_mul,sub_eq_add_neg] using
    current_root_squeezing_population n x (affineEval f s) (affineEval g s)
      1 1 (-affineEval f s) (-affineEval g s) (by ring) (by ring)
      (Or.inl ⟨by decide,by decide⟩) hd

theorem current_summary_OR10_all_aux_gap (s : Assignment 3) :
    (affineEval currentPairedF1 s-affineEval currentPairedF2 s).natAbs≤1 := by
  have hg:=current_paired_example_root_gap s
  exact (current_root_absolute_gap_iff _ _).mpr ⟨by omega,by omega⟩

theorem current_summary_range_all_aux_gap (lower : Int) (span width : Nat)
    (s : Assignment width) :
    (affineEval (rangeTargetAffine lower span width id) s-
      affineEval (rangeTargetAffine lower span width id++[.constant 1]) s).natAbs=1 := by
  rw [affineEval_append,affineEval_cons,affineEval_nil]
  simp [linearTermEval]

end CryptoQUBO
