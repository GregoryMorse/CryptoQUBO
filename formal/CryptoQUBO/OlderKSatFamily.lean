module
public import CryptoQUBO.IndexedFamily
public import CryptoQUBO.RealConstructionOptimum
@[expose] public section
namespace CryptoQUBO

theorem older_family_floor_log_monotone (a b : Nat) (hab : a≤b) :
    a.log2≤b.log2 := by
  by_cases ha : a=0
  · subst a
    exact Nat.zero_le _
  · have hap : 0<a := by omega
    have hbp : 0<b := by omega
    have hl := (log2_power_bracket a hap).1
    have hu := (log2_power_bracket b hbp).2
    by_contra h
    have hd : b.log2+1≤a.log2 := by omega
    have hm := power_two_monotone (b.log2+1) a.log2 hd
    omega

theorem older_uniform_family_auxiliary_count {n : Nat}
    (cs : List (WeightedIndexedClause n)) (k : Nat)
    (hk : ∀ c∈cs,c.literals.length=k) :
    indexedFamilyAuxiliaryCount cs=cs.length*(k-1).log2 := by
  induction cs with
  | nil => simp [indexedFamilyAuxiliaryCount]
  | cons c cs ih =>
    have hc := hk c (by simp)
    have ht := ih (by intro d hd;exact hk d (by simp [hd]))
    simp only [indexedFamilyAuxiliaryCount,indexedClauseAuxiliaryCount,hc,ht,List.length_cons,Nat.succ_mul]
    omega

theorem older_bounded_family_auxiliary_count {n : Nat}
    (cs : List (WeightedIndexedClause n)) (k : Nat)
    (hk : ∀ c∈cs,c.literals.length≤k) :
    indexedFamilyAuxiliaryCount cs≤cs.length*(k-1).log2 := by
  induction cs with
  | nil => simp [indexedFamilyAuxiliaryCount]
  | cons c cs ih =>
    have hc := hk c (by simp)
    have ht := ih (by intro d hd;exact hk d (by simp [hd]))
    have hm := older_family_floor_log_monotone (c.literals.length-1) (k-1)
      (Nat.sub_le_sub_right hc 1)
    simp only [indexedFamilyAuxiliaryCount,indexedClauseAuxiliaryCount,
      List.length_cons,Nat.succ_mul]
    omega

theorem older_uniform_family_variable_count {n : Nat}
    (cs : List (WeightedIndexedClause n)) (k : Nat)
    (hk : ∀ c∈cs,c.literals.length=k) :
    n+indexedFamilyAuxiliaryCount cs=n+cs.length*(k-1).log2 := by
  rw [older_uniform_family_auxiliary_count cs k hk]

theorem older_bounded_family_variable_count {n : Nat}
    (cs : List (WeightedIndexedClause n)) (k : Nat)
    (hk : ∀ c∈cs,c.literals.length≤k) :
    n+indexedFamilyAuxiliaryCount cs≤n+cs.length*(k-1).log2 :=
  Nat.add_le_add_left (older_bounded_family_auxiliary_count cs k hk) n

theorem older_small_clause_family_no_auxiliary {n : Nat}
    (cs : List (WeightedIndexedClause n))
    (hk : ∀ c∈cs,c.literals.length≤2) :
    indexedFamilyAuxiliaryCount cs=0 := by
  have hb := older_bounded_family_auxiliary_count cs 2 hk
  have hz : (2-1 : Nat).log2=0 := rfl
  rw [hz,Nat.mul_zero] at hb
  omega

noncomputable def olderRealFamilyEnergy {n : Nat}
    (cs : List (WeightedIndexedClause n)) :
    Assignment n → Assignment (indexedFamilyAuxiliaryCount cs) → ℝ :=
  realJoinedIntegerMatrixEnergy (indexedFamilyQubo cs)

theorem older_real_family_matrix_eval {n : Nat}
    (cs : List (WeightedIndexedClause n)) (x : Assignment n)
    (s : Assignment (indexedFamilyAuxiliaryCount cs)) :
    olderRealFamilyEnergy cs x s=
      ((indexedFamilyQubo cs).eval (joinAssignment x s) : ℝ) :=
  real_joined_integer_matrix_eval _ x s

theorem older_real_family_weighted_cost {n : Nat}
    (cs : List (WeightedIndexedClause n)) (hw : ∀ c∈cs,0≤c.weight) :
    RealRealizesCost (olderRealFamilyEnergy cs)
      (fun x => (indexedFamilyCost cs x : ℝ)) :=
  real_joined_matrix_realizes_cost_of_int _ _ (indexed_family_weighted_cost cs hw)

theorem older_real_family_sat {n : Nat}
    (cs : List (WeightedIndexedClause n)) (hw : ∀ c∈cs,0<c.weight) :
    RealEncodes (olderRealFamilyEnergy cs)
      (fun x => ∀ c∈cs,indexedClauseHolds c.literals x=true) :=
  real_joined_matrix_encodes_of_int _ _ (indexed_family_sat cs hw)

theorem older_real_cost_global_minimum_iff {X A : Type}
    (energy : X → A → ℝ) (cost : X → ℝ)
    (h : RealRealizesCost energy cost) (x : X) (a : A) :
    (∀ y b,energy x a≤energy y b) ↔
      energy x a=cost x ∧ ∀ y,cost x≤cost y := by
  constructor
  · intro hg
    obtain ⟨b,hb⟩ := h.attained x
    have hu := hg x b
    rw [hb] at hu
    have he : energy x a=cost x := le_antisymm hu (h.lower_bound x a)
    refine ⟨he,?_⟩
    intro y
    obtain ⟨c,hc⟩ := h.attained y
    have hi := hg y c
    rwa [he,hc] at hi
  · rintro ⟨he,hg⟩ y b
    rw [he]
    exact (hg y).trans (h.lower_bound y b)

theorem older_real_family_global_minimum_iff {n : Nat}
    (cs : List (WeightedIndexedClause n)) (hw : ∀ c∈cs,0≤c.weight)
    (x : Assignment n) (s : Assignment (indexedFamilyAuxiliaryCount cs)) :
    (∀ y t,olderRealFamilyEnergy cs x s≤olderRealFamilyEnergy cs y t) ↔
      olderRealFamilyEnergy cs x s=(indexedFamilyCost cs x : ℝ) ∧
      ∀ y,indexedFamilyCost cs x≤indexedFamilyCost cs y := by
  rw [older_real_cost_global_minimum_iff _ _
    (older_real_family_weighted_cost cs hw) x s]
  simp only [real_cast_int_le_iff]

def olderFamilyAuxiliaryBudget {n : Nat} (cs : List (WeightedIndexedClause n))
    (k : Nat) : Nat := cs.length*(k-1).log2

def olderFamilyPaddingWire {n : Nat} (cs : List (WeightedIndexedClause n)) (k : Nat)
    (hb : indexedFamilyAuxiliaryCount cs≤olderFamilyAuxiliaryBudget cs k) :
    Fin (n+indexedFamilyAuxiliaryCount cs) → Fin (n+olderFamilyAuxiliaryBudget cs k) :=
  fun i => ⟨i.val,Nat.lt_of_lt_of_le i.isLt (Nat.add_le_add_left hb n)⟩

def olderFamilyAuxiliaryPrefix {n : Nat} (cs : List (WeightedIndexedClause n))
    (k : Nat) (hb : indexedFamilyAuxiliaryCount cs≤olderFamilyAuxiliaryBudget cs k)
    (s : Assignment (olderFamilyAuxiliaryBudget cs k)) :
    Assignment (indexedFamilyAuxiliaryCount cs) :=
  fun i => s ⟨i.val,Nat.lt_of_lt_of_le i.isLt hb⟩

def olderFamilyAuxiliaryExtend {n : Nat} (cs : List (WeightedIndexedClause n))
    (k : Nat)
    (s : Assignment (indexedFamilyAuxiliaryCount cs)) :
    Assignment (olderFamilyAuxiliaryBudget cs k) :=
  fun i => if h : i.val<indexedFamilyAuxiliaryCount cs then s ⟨i.val,h⟩ else false

theorem older_family_prefix_extend {n : Nat} (cs : List (WeightedIndexedClause n))
    (k : Nat) (hb : indexedFamilyAuxiliaryCount cs≤olderFamilyAuxiliaryBudget cs k)
    (s : Assignment (indexedFamilyAuxiliaryCount cs)) :
    olderFamilyAuxiliaryPrefix cs k hb (olderFamilyAuxiliaryExtend cs k s)=s := by
  funext i
  simp [olderFamilyAuxiliaryPrefix,olderFamilyAuxiliaryExtend,i.isLt]

theorem older_family_padding_wire_assignment {n : Nat}
    (cs : List (WeightedIndexedClause n)) (k : Nat)
    (hb : indexedFamilyAuxiliaryCount cs≤olderFamilyAuxiliaryBudget cs k)
    (x : Assignment n) (s : Assignment (olderFamilyAuxiliaryBudget cs k)) :
    (fun i => joinAssignment x s (olderFamilyPaddingWire cs k hb i))=
      joinAssignment x (olderFamilyAuxiliaryPrefix cs k hb s) := by
  funext i
  by_cases h : i.val<n
  · simp [olderFamilyPaddingWire,joinAssignment,h]
  · simp [olderFamilyPaddingWire,joinAssignment,olderFamilyAuxiliaryPrefix,h]

def olderPaddedFamilyQubo {n : Nat} (cs : List (WeightedIndexedClause n)) (k : Nat)
    (hb : indexedFamilyAuxiliaryCount cs≤olderFamilyAuxiliaryBudget cs k) :
    Quadratic (n+olderFamilyAuxiliaryBudget cs k) :=
  termsCompile (reindexTerms (olderFamilyPaddingWire cs k hb)
    (quadraticTermList (indexedFamilyQubo cs)))

theorem older_padded_family_eval {n : Nat} (cs : List (WeightedIndexedClause n))
    (k : Nat) (hb : indexedFamilyAuxiliaryCount cs≤olderFamilyAuxiliaryBudget cs k)
    (x : Assignment n) (s : Assignment (olderFamilyAuxiliaryBudget cs k)) :
    (olderPaddedFamilyQubo cs k hb).eval (joinAssignment x s)=
      (indexedFamilyQubo cs).eval
        (joinAssignment x (olderFamilyAuxiliaryPrefix cs k hb s)) := by
  rw [olderPaddedFamilyQubo,termsCompile_correct,reindex_terms_eval,
    older_family_padding_wire_assignment,quadratic_term_list_eval]

theorem older_padded_family_weighted_cost {n : Nat}
    (cs : List (WeightedIndexedClause n)) (k : Nat)
    (hb : indexedFamilyAuxiliaryCount cs≤olderFamilyAuxiliaryBudget cs k)
    (hw : ∀ c∈cs,0≤c.weight) :
    RealizesCost
      (fun (x : Assignment n) (s : Assignment (olderFamilyAuxiliaryBudget cs k)) =>
        (olderPaddedFamilyQubo cs k hb).eval (joinAssignment x s))
      (indexedFamilyCost cs) := by
  have he := indexed_family_weighted_cost cs hw
  constructor
  · intro x s
    rw [older_padded_family_eval]
    exact he.lower_bound x _
  · intro x
    obtain ⟨s,hs⟩ := he.attained x
    refine ⟨olderFamilyAuxiliaryExtend cs k s,?_⟩
    rw [older_padded_family_eval,older_family_prefix_extend]
    exact hs

theorem older_bounded_family_real_matrix_cost {n : Nat}
    (cs : List (WeightedIndexedClause n)) (k : Nat)
    (hk : ∀ c∈cs,c.literals.length≤k) (hw : ∀ c∈cs,0≤c.weight) :
    ∃ (c : ℝ) (Q : Fin (n+cs.length*(k-1).log2) →
          Fin (n+cs.length*(k-1).log2) → ℝ),
      RealRealizesCost
        (fun (x : Assignment n) (s : Assignment (cs.length*(k-1).log2)) =>
          c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x s))
        (fun x => (indexedFamilyCost cs x : ℝ)) := by
  have hb := older_bounded_family_auxiliary_count cs k hk
  let q := olderPaddedFamilyQubo cs k hb
  refine ⟨(q.constant : ℝ),realIntegerQuadraticMatrix q,?_⟩
  exact real_joined_matrix_realizes_cost_of_int q _
    (older_padded_family_weighted_cost cs k hb hw)

theorem older_uniform_family_real_matrix_cost {n : Nat}
    (cs : List (WeightedIndexedClause n)) (k : Nat)
    (hk : ∀ c∈cs,c.literals.length=k) (hw : ∀ c∈cs,0≤c.weight) :
    ∃ (c : ℝ) (Q : Fin (n+cs.length*(k-1).log2) →
          Fin (n+cs.length*(k-1).log2) → ℝ),
      RealRealizesCost
        (fun (x : Assignment n) (s : Assignment (cs.length*(k-1).log2)) =>
          c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x s))
        (fun x => (indexedFamilyCost cs x : ℝ)) :=
  older_bounded_family_real_matrix_cost cs k
    (fun c hc => Nat.le_of_eq (hk c hc)) hw

theorem older_per_clause_real_auxiliary_optimum (k : Nat) (flags : Assignment k) :
    (∃ (c : ℝ) (Q : Fin (k+(k-1).log2) → Fin (k+(k-1).log2) → ℝ),
      RealRealizesCost
        (fun (x : Assignment k) (s : Assignment (k-1).log2) =>
          c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x s))
        (fun x => if disjunction k (clauseLiteralAssignment flags x) then 0 else 1)) ∧
    ∀ (m : Nat) (c : ℝ) (Q : Fin (k+m) → Fin (k+m) → ℝ),
      RealEncodes
        (fun (x : Assignment k) (s : Assignment m) =>
          c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x s))
        (fun x => disjunction k (clauseLiteralAssignment flags x)=true) →
      (k-1).log2≤m := by
  have he := real_signed_clause_global_optimal k flags
  refine ⟨?_,he.2⟩
  let q := optimalSignedClauseQubo k flags
  exact ⟨(q.constant : ℝ),realIntegerQuadraticMatrix q,he.1⟩


theorem older_separate_auxiliary_list_lower_bound (budget : Nat) (widths : List Nat)
    (h : ∀ w∈widths,budget≤w) :
    widths.length*budget≤widths.sum := by
  induction widths with
  | nil => simp
  | cons w widths ih =>
    have hw := h w (by simp)
    have ht := ih (by intro v hv;exact h v (by simp [hv]))
    simp only [List.length_cons,List.sum_cons,Nat.succ_mul]
    omega

theorem older_separate_clause_real_auxiliary_total_minimum (m k : Nat)
    (widths : Fin m → Nat) (flags : Fin m → Assignment k) (offsets : Fin m → ℝ)
    (matrices : (i : Fin m) → Fin (k+widths i) → Fin (k+widths i) → ℝ)
    (he : ∀ i,RealEncodes
      (fun (x : Assignment k) (s : Assignment (widths i)) =>
        offsets i+realBoolMatrixEnergy (matrices i) (realBooleanDegreeJoin x s))
      (fun x => disjunction k (clauseLiteralAssignment (flags i) x)=true)) :
    m*(k-1).log2≤(List.ofFn widths).sum := by
  have hi : ∀ i,(k-1).log2≤widths i :=
    fun i => real_signed_clause_arbitrary_real_auxiliary_minimum
      (flags i) (offsets i) (matrices i) (he i)
  have hs := older_separate_auxiliary_list_lower_bound (k-1).log2
    (List.ofFn widths) (by
      intro w hw
      obtain ⟨i,hi'⟩ := List.mem_ofFn.mp hw
      subst w
      exact hi i)
  simpa only [List.length_ofFn] using hs

theorem older_k_sat_manuscript_separate_clause_optimum {n : Nat}
    (cs : List (WeightedIndexedClause n)) (k : Nat)
    (hk : ∀ c∈cs,c.literals.length=k) (hw : ∀ c∈cs,0≤c.weight) :
    (∃ (c : ℝ) (Q : Fin (n+cs.length*(k-1).log2) →
          Fin (n+cs.length*(k-1).log2) → ℝ),
      RealRealizesCost
        (fun (x : Assignment n) (s : Assignment (cs.length*(k-1).log2)) =>
          c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x s))
        (fun x => (indexedFamilyCost cs x : ℝ))) ∧
    ∀ (widths : Fin cs.length → Nat) (flags : Fin cs.length → Assignment k)
      (offsets : Fin cs.length → ℝ)
      (matrices : (i : Fin cs.length) → Fin (k+widths i) → Fin (k+widths i) → ℝ),
      (∀ i,RealEncodes
        (fun (x : Assignment k) (s : Assignment (widths i)) =>
          offsets i+realBoolMatrixEnergy (matrices i) (realBooleanDegreeJoin x s))
        (fun x => disjunction k (clauseLiteralAssignment (flags i) x)=true)) →
      cs.length*(k-1).log2≤(List.ofFn widths).sum := by
  refine ⟨older_uniform_family_real_matrix_cost cs k hk hw,?_⟩
  intro widths flags offsets matrices he
  exact older_separate_clause_real_auxiliary_total_minimum cs.length k
    widths flags offsets matrices he


theorem older_k_sat_four_to_ten_auxiliary_counts :
    ([4,5,6,7,8,9,10] : List Nat).map (fun k => (k-1).log2)=
      [1,2,2,2,2,3,3] := by
  decide

end CryptoQUBO
