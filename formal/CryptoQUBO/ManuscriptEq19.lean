module
public import CryptoQUBO.RealConstructionOptimum
@[expose] public section
namespace CryptoQUBO
open scoped BigOperators

def manuscriptRootPairGap {A : Type} (f₁ f₂ : A → Int) : Prop :=
  ∀ a, f₁ a-1≤f₂ a ∧ f₂ a≤f₁ a+1

def manuscriptPositiveRootPair {A : Type} (f₁ f₂ : A → Int) : Prop :=
  ∀ a, 0<f₁ a ∧ 0<f₂ a

def manuscriptOrRootCoverage {A : Type} (n : Nat) (f₁ f₂ : A → Int) : Prop :=
  ∀ p : Nat, 0<p → p≤n → ∃ a, f₁ a=(p : Int) ∨ f₂ a=(p : Int)

def manuscriptEq19Energy {A : Type} (n : Nat) (f₁ f₂ : A → Int)
    (x : Assignment n) (a : A) : Int :=
  ((population n x : Int)-f₁ a)*((population n x : Int)-f₂ a)

theorem manuscript_eq19_integer_roots_nonnegative (p u v : Int)
    (h : u-1≤v ∧ v≤u+1) : 0≤(p-u)*(p-v) := by
  by_cases hu : p≤u
  · by_cases hv : p≤v
    · exact Int.mul_nonneg_of_nonpos_of_nonpos (by omega) (by omega)
    · have he : p=u := by omega
      simp [he]
  · by_cases hv : p≤v
    · have he : p=v := by omega
      simp [he]
    · exact Int.mul_nonneg (by omega) (by omega)

theorem manuscript_eq19_integer_roots_zero (p u v : Int) :
    (p-u)*(p-v)=0 ↔ p=u ∨ p=v := by
  simp only [Int.mul_eq_zero]
  omega

theorem manuscript_eq19_integer_roots_nonnegative_iff (u v : Int) :
    (∀ p : Int, 0≤(p-u)*(p-v)) ↔ u-1≤v ∧ v≤u+1 := by
  constructor
  · intro h
    constructor
    · by_contra hn
      have hv : v+2≤u := by omega
      have hp:=h (v+1)
      have ha : v+1-u<0 := by omega
      have hb : v+1-v=1 := by omega
      rw [hb,Int.mul_one] at hp
      omega
    · by_contra hn
      have hu : u+2≤v := by omega
      have hp:=h (u+1)
      have ha : u+1-u=1 := by omega
      have hb : u+1-v<0 := by omega
      rw [ha,Int.one_mul] at hp
      omega
  · intro h p
    exact manuscript_eq19_integer_roots_nonnegative p u v h

theorem manuscript_eq19_nonnegative {A : Type} (n : Nat) (f₁ f₂ : A → Int)
    (hgap : manuscriptRootPairGap f₁ f₂) :
    Nonnegative (manuscriptEq19Energy n f₁ f₂) := by
  intro x a
  exact manuscript_eq19_integer_roots_nonnegative _ _ _ (hgap a)

theorem manuscript_eq19_zero_iff {A : Type} (n : Nat) (f₁ f₂ : A → Int)
    (x : Assignment n) (a : A) :
    manuscriptEq19Energy n f₁ f₂ x a=0 ↔
      (population n x : Int)=f₁ a ∨ (population n x : Int)=f₂ a :=
  manuscript_eq19_integer_roots_zero _ _ _

theorem manuscript_eq19_zero_witness_iff {A : Type} (n : Nat) (f₁ f₂ : A → Int)
    (x : Assignment n) :
    (∃ a, manuscriptEq19Energy n f₁ f₂ x a=0) ↔
      ∃ a, (population n x : Int)=f₁ a ∨ (population n x : Int)=f₂ a := by
  simp only [manuscript_eq19_zero_iff]

theorem manuscript_eq19_or_encodes {A : Type} (n : Nat) (f₁ f₂ : A → Int)
    (hgap : manuscriptRootPairGap f₁ f₂)
    (hpositive : manuscriptPositiveRootPair f₁ f₂)
    (hcover : manuscriptOrRootCoverage n f₁ f₂) :
    Encodes (manuscriptEq19Energy n f₁ f₂) (fun x => disjunction n x=true) := by
  refine ⟨manuscript_eq19_nonnegative n f₁ f₂ hgap,?_⟩
  intro x
  rw [manuscript_eq19_zero_witness_iff,←population_positive_iff]
  constructor
  · rintro ⟨a,ha⟩
    obtain ⟨h₁,h₂⟩:=hpositive a
    cases ha with
    | inl ha => omega
    | inr ha => omega
  · intro hp
    obtain ⟨a,ha⟩:=hcover (population n x) hp (population_bound n x)
    exact ⟨a,ha.elim (fun h => Or.inl h.symm) (fun h => Or.inr h.symm)⟩

theorem manuscript_eq19_real_literal {A : Type} (n : Nat) (f₁ f₂ : A → Int)
    (x : Assignment n) (a : A) :
    realEnergyOfInt (manuscriptEq19Energy n f₁ f₂) x a=
      ((population n x : ℝ)-(f₁ a : ℝ))*((population n x : ℝ)-(f₂ a : ℝ)) := by
  simp only [realEnergyOfInt,manuscriptEq19Energy,Int.cast_mul,Int.cast_sub,Int.cast_natCast]

theorem manuscript_eq19_real_or_encodes {A : Type} (n : Nat) (f₁ f₂ : A → Int)
    (hgap : manuscriptRootPairGap f₁ f₂)
    (hpositive : manuscriptPositiveRootPair f₁ f₂)
    (hcover : manuscriptOrRootCoverage n f₁ f₂) :
    RealEncodes (realEnergyOfInt (manuscriptEq19Energy n f₁ f₂))
      (fun x => disjunction n x=true) :=
  (real_encodes_int_iff _ _).mpr (manuscript_eq19_or_encodes n f₁ f₂ hgap hpositive hcover)

def manuscriptRootTermLift {m total : Nat} (index : Fin m → Fin total) :
    LTerm m → LTerm total
  | .constant v => .constant v
  | .linear v i => .linear v (index i)

def manuscriptRootAffineLift {m total : Nat} (index : Fin m → Fin total)
    (f : Affine m) : Affine total := f.map (manuscriptRootTermLift index)

theorem manuscript_eq19_root_term_lift_eval {m total : Nat}
    (index : Fin m → Fin total) (t : LTerm m) (z : Assignment total) :
    linearTermEval z (manuscriptRootTermLift index t)=
      linearTermEval (fun i => z (index i)) t := by
  cases t <;> rfl

theorem manuscript_eq19_root_affine_lift_eval {m total : Nat}
    (index : Fin m → Fin total) (f : Affine m) (z : Assignment total) :
    affineEval (manuscriptRootAffineLift index f) z=
      affineEval f (fun i => z (index i)) := by
  induction f with
  | nil => rfl
  | cons t ts ih =>
    change linearTermEval z (manuscriptRootTermLift index t)+
      affineEval (manuscriptRootAffineLift index ts) z=
      linearTermEval (fun i => z (index i)) t+affineEval ts (fun i => z (index i))
    rw [manuscript_eq19_root_term_lift_eval,ih]

def manuscriptEq19AffineQubo (n m : Nat) (f₁ f₂ : Affine m) : Quadratic (n+m) :=
  let p:=populationAffine n (inputIndex n m)
  let u:=manuscriptRootAffineLift (auxIndex n m) f₁
  let v:=manuscriptRootAffineLift (auxIndex n m) f₂
  affineProductQubo (affineDifference p u) (affineDifference p v)

theorem manuscript_eq19_affine_qubo_eval (n m : Nat) (f₁ f₂ : Affine m)
    (z : Assignment (n+m)) :
    (manuscriptEq19AffineQubo n m f₁ f₂).eval z=
      ((population n (fun i => z (inputIndex n m i)) : Int)-
        affineEval f₁ (fun i => z (auxIndex n m i)))*
      ((population n (fun i => z (inputIndex n m i)) : Int)-
        affineEval f₂ (fun i => z (auxIndex n m i))) := by
  simp only [manuscriptEq19AffineQubo,affineProductQubo_correct,affineDifference_eval,
    populationAffine_correct,manuscript_eq19_root_affine_lift_eval]

theorem manuscript_eq19_affine_qubo_join (n m : Nat) (f₁ f₂ : Affine m)
    (x : Assignment n) (s : Assignment m) :
    (manuscriptEq19AffineQubo n m f₁ f₂).eval (joinAssignment x s)=
      manuscriptEq19Energy n (affineEval f₁) (affineEval f₂) x s := by
  simp only [manuscript_eq19_affine_qubo_eval,joinAssignment_input,joinAssignment_aux,
    manuscriptEq19Energy]

theorem manuscript_eq19_affine_or_encodes (n m : Nat) (f₁ f₂ : Affine m)
    (hgap : manuscriptRootPairGap (affineEval f₁) (affineEval f₂))
    (hpositive : manuscriptPositiveRootPair (affineEval f₁) (affineEval f₂))
    (hcover : manuscriptOrRootCoverage n (affineEval f₁) (affineEval f₂)) :
    Encodes (fun (x : Assignment n) (s : Assignment m) =>
      (manuscriptEq19AffineQubo n m f₁ f₂).eval (joinAssignment x s))
      (fun x => disjunction n x=true) := by
  simpa only [manuscript_eq19_affine_qubo_join] using
    manuscript_eq19_or_encodes n (affineEval f₁) (affineEval f₂) hgap hpositive hcover

theorem manuscript_eq19_affine_real_matrix_literal (n m : Nat) (f₁ f₂ : Affine m)
    (x : Assignment n) (s : Assignment m) :
    realJoinedIntegerMatrixEnergy (manuscriptEq19AffineQubo n m f₁ f₂) x s=
      ((population n x : ℝ)-(affineEval f₁ s : ℝ))*
      ((population n x : ℝ)-(affineEval f₂ s : ℝ)) := by
  rw [real_joined_integer_matrix_eval,manuscript_eq19_affine_qubo_join]
  exact manuscript_eq19_real_literal n _ _ x s

theorem manuscript_eq19_affine_real_matrix_encodes (n m : Nat) (f₁ f₂ : Affine m)
    (hgap : manuscriptRootPairGap (affineEval f₁) (affineEval f₂))
    (hpositive : manuscriptPositiveRootPair (affineEval f₁) (affineEval f₂))
    (hcover : manuscriptOrRootCoverage n (affineEval f₁) (affineEval f₂)) :
    RealEncodes (realJoinedIntegerMatrixEnergy (manuscriptEq19AffineQubo n m f₁ f₂))
      (fun x => disjunction n x=true) :=
  real_joined_matrix_encodes_of_int _ _
    (manuscript_eq19_affine_or_encodes n m f₁ f₂ hgap hpositive hcover)

theorem manuscript_eq19_affine_auxiliary_lower_bound (n m : Nat) (f₁ f₂ : Affine m)
    (hgap : manuscriptRootPairGap (affineEval f₁) (affineEval f₂))
    (hpositive : manuscriptPositiveRootPair (affineEval f₁) (affineEval f₂))
    (hcover : manuscriptOrRootCoverage n (affineEval f₁) (affineEval f₂)) :
    (n-1).log2≤m := by
  have h:=manuscript_eq19_affine_real_matrix_encodes n m f₁ f₂ hgap hpositive hcover
  exact real_OR_arbitrary_real_auxiliary_log_lower_bound _ _ h.zero_iff

def manuscriptRangeRootContainment {A : Type} (l h : Int) (f₁ f₂ : A → Int) : Prop :=
  ∀ a, l≤f₁ a ∧ f₁ a≤h ∧ l≤f₂ a ∧ f₂ a≤h

def manuscriptRangeRootCoverage {A : Type} (l h : Int) (f₁ f₂ : A → Int) : Prop :=
  ∀ p : Int, l≤p → p≤h → ∃ a, p=f₁ a ∨ p=f₂ a

theorem manuscript_eq19_range_encodes {A : Type} (n : Nat) (l h : Int) (f₁ f₂ : A → Int)
    (hgap : manuscriptRootPairGap f₁ f₂)
    (hinside : manuscriptRangeRootContainment l h f₁ f₂)
    (hcover : manuscriptRangeRootCoverage l h f₁ f₂) :
    Encodes (manuscriptEq19Energy n f₁ f₂)
      (fun x => l≤(population n x : Int) ∧ (population n x : Int)≤h) := by
  refine ⟨manuscript_eq19_nonnegative n f₁ f₂ hgap,?_⟩
  intro x
  rw [manuscript_eq19_zero_witness_iff]
  constructor
  · rintro ⟨a,ha⟩
    obtain ⟨hl₁,hh₁,hl₂,hh₂⟩:=hinside a
    cases ha with
    | inl ha => exact ⟨by omega,by omega⟩
    | inr ha => exact ⟨by omega,by omega⟩
  · rintro ⟨hl,hh⟩
    exact hcover _ hl hh

theorem manuscript_eq19_affine_range_encodes (n m : Nat) (l h : Int) (f₁ f₂ : Affine m)
    (hgap : manuscriptRootPairGap (affineEval f₁) (affineEval f₂))
    (hinside : manuscriptRangeRootContainment l h (affineEval f₁) (affineEval f₂))
    (hcover : manuscriptRangeRootCoverage l h (affineEval f₁) (affineEval f₂)) :
    Encodes (fun (x : Assignment n) (s : Assignment m) =>
      (manuscriptEq19AffineQubo n m f₁ f₂).eval (joinAssignment x s))
      (fun x => l≤(population n x : Int) ∧ (population n x : Int)≤h) := by
  simpa only [manuscript_eq19_affine_qubo_join] using
    manuscript_eq19_range_encodes n l h (affineEval f₁) (affineEval f₂) hgap hinside hcover

theorem manuscript_eq19_affine_real_range_matrix_encodes (n m : Nat) (l h : Int)
    (f₁ f₂ : Affine m)
    (hgap : manuscriptRootPairGap (affineEval f₁) (affineEval f₂))
    (hinside : manuscriptRangeRootContainment l h (affineEval f₁) (affineEval f₂))
    (hcover : manuscriptRangeRootCoverage l h (affineEval f₁) (affineEval f₂)) :
    RealEncodes (realJoinedIntegerMatrixEnergy (manuscriptEq19AffineQubo n m f₁ f₂))
      (fun x => l≤(population n x : Int) ∧ (population n x : Int)≤h) :=
  real_joined_matrix_encodes_of_int _ _
    (manuscript_eq19_affine_range_encodes n m l h f₁ f₂ hgap hinside hcover)

theorem manuscript_eq19_population_real_sum (n : Nat) (x : Assignment n) :
    (population n x : ℝ)=∑ i : Fin n, realBit (x i) := by
  induction n with
  | zero => simp [population]
  | succ n ih =>
    simp only [population,Nat.cast_add,Fin.sum_univ_succ]
    rw [ih]
    congr 1
    cases x 0 <;> simp [natBit,realBit]

theorem manuscript_eq19_real_sum_literal {A : Type} (n : Nat) (f₁ f₂ : A → Int)
    (x : Assignment n) (a : A) :
    realEnergyOfInt (manuscriptEq19Energy n f₁ f₂) x a=
      ((∑ i : Fin n, realBit (x i))-(f₁ a : ℝ))*
      ((∑ i : Fin n, realBit (x i))-(f₂ a : ℝ)) := by
  rw [manuscript_eq19_real_literal,manuscript_eq19_population_real_sum]

theorem manuscript_eq19_affine_real_matrix_sum_literal (n m : Nat) (f₁ f₂ : Affine m)
    (x : Assignment n) (s : Assignment m) :
    realJoinedIntegerMatrixEnergy (manuscriptEq19AffineQubo n m f₁ f₂) x s=
      ((∑ i : Fin n, realBit (x i))-(affineEval f₁ s : ℝ))*
      ((∑ i : Fin n, realBit (x i))-(affineEval f₂ s : ℝ)) := by
  rw [manuscript_eq19_affine_real_matrix_literal,manuscript_eq19_population_real_sum]

end CryptoQUBO
