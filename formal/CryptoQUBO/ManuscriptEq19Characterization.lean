module
public import CryptoQUBO.ManuscriptEq19
public import CryptoQUBO.RangeMinimum
@[expose] public section
namespace CryptoQUBO

def manuscriptEq19AvoidsZero {A : Type} (f₁ f₂ : A → Int) : Prop :=
  ∀ a, f₁ a≠0 ∧ f₂ a≠0

def manuscriptEq19FiniteNonnegative {A : Type} (n : Nat) (f₁ f₂ : A → Int) : Prop :=
  ∀ p : Nat, p≤n → ∀ a, 0≤((p : Int)-f₁ a)*((p : Int)-f₂ a)

theorem manuscript_eq19_finite_nonnegative_iff {A : Type} (n : Nat) (f₁ f₂ : A → Int) :
    Nonnegative (manuscriptEq19Energy n f₁ f₂) ↔
      manuscriptEq19FiniteNonnegative n f₁ f₂ := by
  constructor
  · intro he p hp a
    have hx:=he (prefixTruthAssignment n p) a
    simpa only [manuscriptEq19Energy,population_prefix_truth n p hp] using hx
  · intro he x a
    exact he _ (population_bound n x) a

theorem manuscript_eq19_avoids_zero_necessary {A : Type} (n : Nat) (f₁ f₂ : A → Int)
    (he : Encodes (manuscriptEq19Energy n f₁ f₂) (fun x => disjunction n x=true)) :
    manuscriptEq19AvoidsZero f₁ f₂ := by
  have hfalse : ¬ disjunction n (fun _ => false)=true := by
    rw [←population_positive_iff,population_all_false]
    omega
  intro a
  constructor
  · intro hzero
    apply hfalse
    apply (he.zero_iff _).mp
    refine ⟨a,(manuscript_eq19_zero_iff n f₁ f₂ _ a).mpr (Or.inl ?_)⟩
    simp [population_all_false,hzero]
  · intro hzero
    apply hfalse
    apply (he.zero_iff _).mp
    refine ⟨a,(manuscript_eq19_zero_iff n f₁ f₂ _ a).mpr (Or.inr ?_)⟩
    simp [population_all_false,hzero]

theorem manuscript_eq19_root_coverage_necessary {A : Type} (n : Nat) (f₁ f₂ : A → Int)
    (he : Encodes (manuscriptEq19Energy n f₁ f₂) (fun x => disjunction n x=true)) :
    manuscriptOrRootCoverage n f₁ f₂ := by
  intro p hp hpn
  let x:=prefixTruthAssignment n p
  have hpop : population n x=p := population_prefix_truth n p hpn
  have htrue : disjunction n x=true := by
    rw [←population_positive_iff,hpop]
    exact hp
  obtain ⟨a,ha⟩:=(he.zero_iff x).mpr htrue
  rw [manuscript_eq19_zero_iff,hpop] at ha
  exact ⟨a,ha.elim (fun h => Or.inl h.symm) (fun h => Or.inr h.symm)⟩

theorem manuscript_eq19_or_encodes_finite_conditions {A : Type} (n : Nat) (f₁ f₂ : A → Int)
    (hnonnegative : manuscriptEq19FiniteNonnegative n f₁ f₂)
    (havoids : manuscriptEq19AvoidsZero f₁ f₂)
    (hcover : manuscriptOrRootCoverage n f₁ f₂) :
    Encodes (manuscriptEq19Energy n f₁ f₂) (fun x => disjunction n x=true) := by
  refine ⟨(manuscript_eq19_finite_nonnegative_iff n f₁ f₂).mpr hnonnegative,?_⟩
  intro x
  rw [manuscript_eq19_zero_witness_iff,←population_positive_iff]
  constructor
  · rintro ⟨a,ha⟩
    obtain ⟨h₁,h₂⟩:=havoids a
    cases ha with
    | inl ha => omega
    | inr ha => omega
  · intro hp
    obtain ⟨a,ha⟩:=hcover (population n x) hp (population_bound n x)
    exact ⟨a,ha.elim (fun h => Or.inl h.symm) (fun h => Or.inr h.symm)⟩

theorem manuscript_eq19_full_finite_characterization {A : Type} (n : Nat) (f₁ f₂ : A → Int) :
    Encodes (manuscriptEq19Energy n f₁ f₂) (fun x => disjunction n x=true) ↔
      manuscriptEq19FiniteNonnegative n f₁ f₂ ∧
      manuscriptEq19AvoidsZero f₁ f₂ ∧ manuscriptOrRootCoverage n f₁ f₂ := by
  constructor
  · intro he
    exact ⟨(manuscript_eq19_finite_nonnegative_iff n f₁ f₂).mp he.nonnegative,
      manuscript_eq19_avoids_zero_necessary n f₁ f₂ he,
      manuscript_eq19_root_coverage_necessary n f₁ f₂ he⟩
  · rintro ⟨hn,ha,hc⟩
    exact manuscript_eq19_or_encodes_finite_conditions n f₁ f₂ hn ha hc

theorem manuscript_eq19_gap_exact_characterization {A : Type} (n : Nat) (f₁ f₂ : A → Int)
    (hgap : manuscriptRootPairGap f₁ f₂) :
    Encodes (manuscriptEq19Energy n f₁ f₂) (fun x => disjunction n x=true) ↔
      manuscriptEq19AvoidsZero f₁ f₂ ∧ manuscriptOrRootCoverage n f₁ f₂ := by
  constructor
  · intro he
    exact ⟨manuscript_eq19_avoids_zero_necessary n f₁ f₂ he,
      manuscript_eq19_root_coverage_necessary n f₁ f₂ he⟩
  · rintro ⟨ha,hc⟩
    exact manuscript_eq19_or_encodes_finite_conditions n f₁ f₂
      ((manuscript_eq19_finite_nonnegative_iff n f₁ f₂).mp
        (manuscript_eq19_nonnegative n f₁ f₂ hgap)) ha hc

theorem manuscript_eq19_affine_exact_encodes (n m : Nat) (f₁ f₂ : Affine m)
    (hn : manuscriptEq19FiniteNonnegative n (affineEval f₁) (affineEval f₂))
    (ha : manuscriptEq19AvoidsZero (affineEval f₁) (affineEval f₂))
    (hc : manuscriptOrRootCoverage n (affineEval f₁) (affineEval f₂)) :
    Encodes (fun (x : Assignment n) (s : Assignment m) =>
      (manuscriptEq19AffineQubo n m f₁ f₂).eval (joinAssignment x s))
      (fun x => disjunction n x=true) := by
  simpa only [manuscript_eq19_affine_qubo_join] using
    manuscript_eq19_or_encodes_finite_conditions n (affineEval f₁) (affineEval f₂) hn ha hc

theorem manuscript_eq19_affine_real_matrix_characterization (n m : Nat) (f₁ f₂ : Affine m) :
    RealEncodes (realJoinedIntegerMatrixEnergy (manuscriptEq19AffineQubo n m f₁ f₂))
      (fun x => disjunction n x=true) ↔
      manuscriptEq19FiniteNonnegative n (affineEval f₁) (affineEval f₂) ∧
      manuscriptEq19AvoidsZero (affineEval f₁) (affineEval f₂) ∧
      manuscriptOrRootCoverage n (affineEval f₁) (affineEval f₂) := by
  have heq : realJoinedIntegerMatrixEnergy (manuscriptEq19AffineQubo n m f₁ f₂)=
      realEnergyOfInt (manuscriptEq19Energy n (affineEval f₁) (affineEval f₂)) := by
    funext x a
    rw [real_joined_integer_matrix_eval,manuscript_eq19_affine_qubo_join]
    rfl
  rw [heq,real_encodes_int_iff]
  exact manuscript_eq19_full_finite_characterization n (affineEval f₁) (affineEval f₂)

theorem manuscript_eq19_affine_exact_auxiliary_lower_bound (n m : Nat) (f₁ f₂ : Affine m)
    (hn : manuscriptEq19FiniteNonnegative n (affineEval f₁) (affineEval f₂))
    (ha : manuscriptEq19AvoidsZero (affineEval f₁) (affineEval f₂))
    (hc : manuscriptOrRootCoverage n (affineEval f₁) (affineEval f₂)) :
    (n-1).log2≤m := by
  have he:=(manuscript_eq19_affine_real_matrix_characterization n m f₁ f₂).mpr ⟨hn,ha,hc⟩
  exact real_OR_arbitrary_real_auxiliary_log_lower_bound _ _ he.zero_iff

end CryptoQUBO
