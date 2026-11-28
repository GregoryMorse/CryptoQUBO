module
public import CryptoQUBO.OlderKSat
public import CryptoQUBO.BooleanDegree
@[expose] public section
namespace CryptoQUBO

def weightedSum (m : Nat) (w : Fin m → Int) (s : Assignment m) : Int :=
  sumFn m (fun i => w i * bit (s i))

def weightedSquares (m : Nat) (w : Fin m → Int) (s : Assignment m) : Int :=
  sumFn m (fun i => w i * w i * bit (s i))

def weightedPairs (m : Nat) (w : Fin m → Int) (s : Assignment m) : Int :=
  sumFn m (fun i => sumFn m (fun j =>
    if i.val < j.val then w i * w j * bit (s i) * bit (s j) else 0))

theorem weighted_sum_succ (m : Nat) (w : Fin (m+1) → Int) (s : Assignment (m+1)) :
    weightedSum (m+1) w s = w 0 * bit (s 0) +
      weightedSum m (fun i => w i.succ) (fun i => s i.succ) := by
  simp [weightedSum,sumFn,List.ofFn_succ]

theorem weighted_squares_succ (m : Nat) (w : Fin (m+1) → Int) (s : Assignment (m+1)) :
    weightedSquares (m+1) w s = w 0 * w 0 * bit (s 0) +
      weightedSquares m (fun i => w i.succ) (fun i => s i.succ) := by
  simp [weightedSquares,sumFn,List.ofFn_succ]

theorem weighted_pairs_succ (m : Nat) (w : Fin (m+1) → Int) (s : Assignment (m+1)) :
    weightedPairs (m+1) w s =
      w 0 * bit (s 0) * weightedSum m (fun i => w i.succ) (fun i => s i.succ) +
      weightedPairs m (fun i => w i.succ) (fun i => s i.succ) := by
  simp only [weightedPairs,sumFn,List.ofFn_succ,List.sum_cons]
  simp only [Fin.val_zero,Fin.val_succ,Nat.lt_irrefl,Nat.not_lt_zero,
    Nat.zero_lt_succ,Nat.add_lt_add_iff_right,ite_true,ite_false,
    Int.zero_add]
  have hmul := sumFn_left_mul m (w 0 * bit (s 0))
    (fun i => w i.succ * bit (s i.succ))
  unfold sumFn at hmul
  simp only [Int.mul_assoc,Int.mul_left_comm,Int.mul_comm] at hmul ⊢
  rw [hmul]
  rfl

theorem weighted_pairs_twice (m : Nat) (w : Fin m → Int) (s : Assignment m) :
    2 * weightedPairs m w s =
      weightedSum m w s * weightedSum m w s - weightedSquares m w s := by
  induction m with
  | zero => simp [weightedPairs,weightedSum,weightedSquares,sumFn]
  | succ m ih =>
    have ht := ih (fun i => w i.succ) (fun i => s i.succ)
    rw [weighted_pairs_succ,weighted_sum_succ,weighted_squares_succ]
    cases s 0 <;>
      simp [bit,Int.add_mul,Int.mul_add]
    · exact ht
    · simp only [Int.mul_comm] at ht ⊢
      omega

theorem integer_adjacent_coefficient_even (w n : Int) :
    2 * (w * (w-(2*n-1)) / 2) = w * (w-(2*n-1)) := by
  have hodd : (2*n-1)%2 = 1 := by omega
  have hrem : w % 2 = 0 ∨ w % 2 = 1 := by omega
  have heven : (w*(w-(2*n-1)))%2 = 0 := by
    rw [Int.mul_emod,Int.sub_emod,hodd]
    rcases hrem with hr | hr <;> rw [hr] <;> decide
  have h := Int.ediv_mul_add_emod (w*(w-(2*n-1))) 2
  omega

def weightedPairTerms {total : Nat} :
    (m : Nat) → (Fin m → Int) → (Fin m → Fin total) → List (QTerm total)
  | 0,_,_ => []
  | m+1,w,embed =>
    affineProduct [.linear (w 0) (embed 0)]
      (weightedAffine m (fun i => w i.succ) (fun i => embed i.succ)) ++
    weightedPairTerms m (fun i => w i.succ) (fun i => embed i.succ)

theorem weighted_pair_terms_eval {total : Nat} (m : Nat) (w : Fin m → Int)
    (embed : Fin m → Fin total) (z : Assignment total) :
    termsEval (weightedPairTerms m w embed) z =
      weightedPairs m w (fun i => z (embed i)) := by
  induction m with
  | zero => rfl
  | succ m ih =>
    rw [weightedPairTerms,termsEval_append,affineProduct_eval,
      weighted_affine_eval,ih,weighted_pairs_succ]
    simp [affineEval,linearTermEval,weightedSum]

def olderAuxiliaryLinear {total : Nat} (n : Int) :
    (m : Nat) → (Fin m → Int) → (Fin m → Fin total) → List (QTerm total)
  | 0,_,_ => []
  | m+1,w,embed => .linear (w 0*(w 0-(2*n-1))/2) (embed 0) ::
    olderAuxiliaryLinear n m (fun i => w i.succ) (fun i => embed i.succ)

theorem older_auxiliary_linear_eval {total : Nat} (n : Int) (m : Nat)
    (w : Fin m → Int) (embed : Fin m → Fin total) (z : Assignment total) :
    termsEval (olderAuxiliaryLinear n m w embed) z =
      sumFn m (fun i => (w i*(w i-(2*n-1))/2)*bit (z (embed i))) := by
  induction m with
  | zero => rfl
  | succ m ih =>
    simp only [olderAuxiliaryLinear,termsEval,List.map_cons,List.sum_cons,
      termEval,sumFn,List.ofFn_succ]
    have ht := ih (fun i => w i.succ) (fun i => embed i.succ)
    unfold termsEval sumFn at ht
    rw [ht]

theorem older_auxiliary_linear_twice (n : Int) (m : Nat)
    (w : Fin m → Int) (s : Assignment m) :
    2*sumFn m (fun i => (w i*(w i-(2*n-1))/2)*bit (s i)) =
      weightedSquares m w s - (2*n-1)*weightedSum m w s := by
  induction m with
  | zero => simp [sumFn,weightedSquares,weightedSum]
  | succ m ih =>
    have ht := ih (fun i => w i.succ) (fun i => s i.succ)
    simp only [sumFn,List.ofFn_succ,List.sum_cons,
      weighted_squares_succ,weighted_sum_succ,Int.mul_add]
    unfold sumFn at ht
    have he := integer_adjacent_coefficient_even (w 0) n
    have he' := congrArg (fun t : Int => t*bit (s 0)) he
    simp only [Int.mul_sub,Int.sub_mul,Int.mul_assoc,Int.mul_left_comm,
      Int.mul_comm] at he' ht ⊢
    omega

def olderAuxiliaryTerms (n : Nat) (m : Nat) (w : Fin m → Int) : List (QTerm m) :=
  olderAuxiliaryLinear (n : Int) m w id ++ weightedPairTerms m w id

theorem older_auxiliary_terms_twice (n m : Nat) (w : Fin m → Int)
    (s : Assignment m) :
    2*termsEval (olderAuxiliaryTerms n m w) s =
      weightedSum m w s * weightedSum m w s - (2*(n : Int)-1)*weightedSum m w s := by
  simp only [olderAuxiliaryTerms,termsEval_append,older_auxiliary_linear_eval,
    weighted_pair_terms_eval,Int.mul_add,id_eq]
  change 2*sumFn m (fun i => (w i*(w i-(2*(n : Int)-1))/2)*bit (s i)) +
    2*weightedPairs m w s =
    weightedSum m w s * weightedSum m w s - (2*(n : Int)-1)*weightedSum m w s
  have hl := older_auxiliary_linear_twice (n : Int) m w s
  have hp := weighted_pairs_twice m w s
  omega

theorem integer_choose_two_twice (p : Int) : 2*(p*(p-1)/2) = p*(p-1) := by
  have he := integer_adjacent_coefficient_even p 1
  simpa using he

theorem older_population_energy_twice (n m : Nat) (w : Fin m → Int)
    (p : Int) (s : Assignment m) :
    2*olderKSatPopulationEnergy n m w (olderAuxiliaryTerms n m w)
      ((n : Int)*((n : Int)-1)/2) p s =
      adjacentPenalty p ((n : Int)-1-weightedSum m w s) := by
  have hl := older_auxiliary_terms_twice n m w s
  have hp := integer_choose_two_twice p
  have hn := integer_choose_two_twice (n : Int)
  unfold olderKSatPopulationEnergy adjacentPenalty
  change 2*((1-(n : Int)+weightedSum m w s)*p + p*(p-1)/2 +
    termsEval (olderAuxiliaryTerms n m w) s + (n : Int)*((n : Int)-1)/2) =
    (p-((n : Int)-1-weightedSum m w s))*
      (p-((n : Int)-1-weightedSum m w s)-1)
  simp only [Int.two_mul,Int.add_mul,Int.mul_add,Int.sub_mul,Int.mul_sub,
    Int.mul_one,Int.one_mul] at hl hp hn ⊢
  simp only [Int.mul_comm] at hl hp hn ⊢
  omega

theorem older_general_qubo_twice (n m : Nat) (w : Fin m → Int)
    (x : Assignment n) (s : Assignment m) :
    2*(olderKSatQubo n m w (olderAuxiliaryTerms n m w)
      ((n : Int)*((n : Int)-1)/2)).eval (joinAssignment x s) =
      adjacentPenalty (population n x : Int) ((n : Int)-1-weightedSum m w s) := by
  rw [older_k_sat_qubo_population,older_population_energy_twice]

theorem older_general_qubo_nonnegative (n m : Nat) (w : Fin m → Int)
    (x : Assignment n) (s : Assignment m) :
    0 ≤ (olderKSatQubo n m w (olderAuxiliaryTerms n m w)
      ((n : Int)*((n : Int)-1)/2)).eval (joinAssignment x s) := by
  have he := older_general_qubo_twice n m w x s
  have hn := adjacentPenalty_nonnegative (population n x : Int)
    ((n : Int)-1-weightedSum m w s)
  omega


theorem older_general_realizes_cost (n m : Nat) (w : Fin m → Int)
    (hbound : ∀ s : Assignment m, weightedSum m w s ≤ (n : Int)-2)
    (hmax : ∃ s : Assignment m, weightedSum m w s = (n : Int)-2)
    (hcover : ∀ p : Fin (n+1), 0 < p.val →
      ∃ s : Assignment m,
        (p.val : Int) = (n : Int)-1-weightedSum m w s ∨
        (p.val : Int) = (n : Int)-weightedSum m w s) :
    RealizesCost
      (fun (x : Assignment n) (s : Assignment m) =>
        (olderKSatQubo n m w (olderAuxiliaryTerms n m w)
          ((n : Int)*((n : Int)-1)/2)).eval (joinAssignment x s))
      (fun x => if disjunction n x then 0 else 1) := by
  have hz : ∀ (x : Assignment n) (s : Assignment m),
      (olderKSatQubo n m w (olderAuxiliaryTerms n m w)
        ((n : Int)*((n : Int)-1)/2)).eval (joinAssignment x s) = 0 →
        disjunction n x = true := by
    intro x s he
    have hh := older_general_qubo_twice n m w x s
    rw [he] at hh
    have hh' : adjacentPenalty (population n x : Int)
        ((n : Int)-1-weightedSum m w s) = 0 := by omega
    have hr := (adjacentPenalty_zero_iff _ _).mp hh'
    have hb := hbound s
    have hp : 0 < population n x := by omega
    exact (population_positive_iff n x).mp hp
  refine ⟨?_,?_⟩
  · intro x s
    have hn := older_general_qubo_nonnegative n m w x s
    cases hx : disjunction n x
    · have hne : (olderKSatQubo n m w (olderAuxiliaryTerms n m w)
          ((n : Int)*((n : Int)-1)/2)).eval (joinAssignment x s) ≠ 0 := by
        intro he
        have := hz x s he
        simp [hx] at this
      omega
    · simpa [hx] using hn
  · intro x
    cases hx : disjunction n x
    · obtain ⟨s,hs⟩ := hmax
      refine ⟨s,?_⟩
      have hp : population n x = 0 := by
        have hb := population_positive_iff n x
        simp [hx] at hb
        omega
      have he := older_general_qubo_twice n m w x s
      rw [hp,hs] at he
      have ht : (n : Int)-1-((n : Int)-2) = 1 := by omega
      rw [ht] at he
      simp [adjacentPenalty] at he
      simpa [hx] using (by omega : _ = (1 : Int))
    · have hp := (population_positive_iff n x).mpr hx
      obtain ⟨s,hs⟩ := hcover (populationFin n x) hp
      refine ⟨s,?_⟩
      have hr : adjacentPenalty (population n x : Int)
          ((n : Int)-1-weightedSum m w s) = 0 := by
        apply (adjacentPenalty_zero_iff _ _).mpr
        rcases hs with hs | hs
        · exact Or.inl hs
        · exact Or.inr (by simp only [populationFin] at hs; omega)
      have he := older_general_qubo_twice n m w x s
      rw [hr] at he
      simpa [hx] using (by omega : _ = (0 : Int))


def binaryWeights : (m : Nat) → Fin m → Int
  | 0 => Fin.elim0
  | m+1 => Fin.cases 1 (fun i => 2*binaryWeights m i)

theorem binary_weights_sum (m : Nat) (s : Assignment m) :
    weightedSum m (binaryWeights m) s = (binaryValue m s : Int) := by
  induction m with
  | zero => rfl
  | succ m ih =>
    rw [weighted_sum_succ]
    simp only [binaryWeights,Fin.cases_zero,Fin.cases_succ,Int.one_mul]
    have ht := ih (fun i => s i.succ)
    change bit (s 0) +
      sumFn m (fun i => 2*binaryWeights m i*bit (s i.succ)) =
      (binaryValue (m+1) s : Int)
    simp only [Int.mul_assoc]
    rw [sumFn_left_mul]
    change bit (s 0) + 2*weightedSum m (binaryWeights m) (fun i => s i.succ) = _
    rw [ht]
    simp [binaryValue,natBit_cast,Int.natCast_add,Int.natCast_mul]

def olderRangeWeights (span : Nat) : (m : Nat) → Fin m → Int
  | 0 => Fin.elim0
  | m+1 => Fin.cases ((span+1-2^(m+1) : Nat) : Int)
      (fun i => 2*binaryWeights m i)

theorem older_range_weights_sum (span m : Nat) (s : Assignment (m+1)) :
    weightedSum (m+1) (olderRangeWeights span (m+1)) s =
      (rangeBase m span (splitRegister m s) : Int) := by
  rw [weighted_sum_succ]
  simp only [olderRangeWeights,Fin.cases_zero,Fin.cases_succ]
  change ((span+1-2^(m+1) : Nat) : Int)*bit (s 0) +
    sumFn m (fun i => 2*binaryWeights m i*bit (s i.succ)) = _
  simp only [Int.mul_assoc]
  rw [sumFn_left_mul]
  change ((span+1-2^(m+1) : Nat) : Int)*bit (s 0) +
    2*weightedSum m (binaryWeights m) (fun i => s i.succ) = _
  rw [binary_weights_sum]
  simp [rangeBase,splitRegister,Int.natCast_add,Int.natCast_mul,natBit_cast]
  omega

theorem weighted_sum_complement (m : Nat) (w : Fin m → Int) (s : Assignment m) :
    weightedSum m w (fun i => !(s i)) =
      weightedSum m w (fun _ => true) - weightedSum m w s := by
  induction m with
  | zero => rfl
  | succ m ih =>
    have ht := ih (fun i => w i.succ) (fun i => s i.succ)
    simp only [weighted_sum_succ]
    cases s 0 <;> simp [bit] <;> omega

theorem binary_value_all_true (m : Nat) :
    binaryValue m (fun _ => true) + 1 = 2^m := by
  induction m with
  | zero => rfl
  | succ m ih =>
    change 1+2*binaryValue m (fun _ => true)+1 = 2^(m+1)
    rw [Nat.pow_succ]
    omega

theorem older_range_weights_total (span m : Nat)
    (hlo : 2^(m+1) ≤ span+1) :
    weightedSum (m+1) (olderRangeWeights span (m+1)) (fun _ => true) =
      (span : Int)-1 := by
  rw [older_range_weights_sum]
  have hb := binary_value_all_true m
  simp [rangeBase,splitRegister,natBit,Nat.pow_succ,Int.natCast_add] at ⊢
  simp only [Nat.pow_succ] at hlo
  omega

theorem older_range_general_realizes_cost (n m : Nat) (hn : 3 ≤ n)
    (hw : (n-1).log2 = m+1) :
    RealizesCost
      (fun (x : Assignment n) (s : Assignment (m+1)) =>
        (olderKSatQubo n (m+1) (olderRangeWeights (n-1) (m+1))
          (olderAuxiliaryTerms n (m+1) (olderRangeWeights (n-1) (m+1)))
          ((n : Int)*((n : Int)-1)/2)).eval (joinAssignment x s))
      (fun x => if disjunction n x then 0 else 1) := by
  obtain ⟨hl,hu⟩ := log2_power_bracket (n-1) (by omega)
  rw [hw] at hl hu
  have hlo : 2^(m+1) ≤ (n-1)+1 := by omega
  have hhi : (n-1)+1 ≤ 2^(m+2) := by
    simp only [Nat.pow_succ] at hu ⊢
    omega
  apply older_general_realizes_cost
  · intro s
    rw [older_range_weights_sum]
    have hb := rangeBase_bound m (n-1) hlo (splitRegister m s)
    omega
  · refine ⟨fun _ => true,?_⟩
    rw [older_range_weights_total (n-1) m hlo]
    omega
  · intro p hp
    obtain ⟨s,hs⟩ := rangeBase_covers m (n-1) (p.val-1) hlo hhi (by have h := p.isLt; omega)
    obtain ⟨s',hs'⟩ := splitRegister_surjective m s
    refine ⟨fun i => !(s' i),?_⟩
    rw [weighted_sum_complement,older_range_weights_total (n-1) m hlo,
      older_range_weights_sum,hs']
    rcases hs with hs | hs
    · apply Or.inl
      omega
    · apply Or.inr
      omega


def olderGeneralClauseQubo (n : Nat) : Quadratic (n+(n-1).log2) :=
  olderKSatQubo n (n-1).log2 (olderRangeWeights (n-1) (n-1).log2)
    (olderAuxiliaryTerms n (n-1).log2 (olderRangeWeights (n-1) (n-1).log2))
    ((n : Int)*((n : Int)-1)/2)

theorem older_general_clause_realizes_cost (n : Nat) (hn : 3 ≤ n) :
    RealizesCost
      (fun (x : Assignment n) (s : Assignment (n-1).log2) =>
        (olderGeneralClauseQubo n).eval (joinAssignment x s))
      (fun x => if disjunction n x then 0 else 1) := by
  have hm : 0 < (n-1).log2 := by
    rw [Nat.log2_def,ite_eq_left (by omega)]
    omega
  unfold olderGeneralClauseQubo
  cases hw : (n-1).log2 with
  | zero => omega
  | succ m =>
    exact older_range_general_realizes_cost n m hn hw

theorem older_general_clause_encodes (n : Nat) (hn : 3 ≤ n) :
    Encodes
      (fun (x : Assignment n) (s : Assignment (n-1).log2) =>
        (olderGeneralClauseQubo n).eval (joinAssignment x s))
      (fun x => disjunction n x = true) := by
  exact unit_cost_encodes _ _ (older_general_clause_realizes_cost n hn)

theorem older_general_clause_auxiliary_count (n : Nat) (hn : 3 ≤ n) :
    (n-1).log2 = ceilLog2 n - 1 := by
  have h := floor_ceil_range_count (n-1) (by omega)
  have he : n-1+1 = n := by omega
  rw [he] at h
  exact h.symm


def doublingWeights : Nat → Nat → List Nat
  | 0,_ => []
  | m+1,w => w :: doublingWeights m (2*w)

/-- Corrected ascending version of the printed weight loop:
    use S_v for the subtraction, and double the weight when carrying. -/
def correctedCoveringWeights : Nat → Nat → Nat → List Nat
  | 0,_,_ => []
  | m+1,w,c =>
    if c ≤ w then (w+c) :: doublingWeights m (2*w)
    else (2*w) :: correctedCoveringWeights m (2*w) (c-w)

theorem doubling_weights_length (m w : Nat) :
    (doublingWeights m w).length = m := by
  induction m generalizing w with
  | zero => rfl
  | succ m ih => simp [doublingWeights,ih]

theorem corrected_covering_weights_length (m w c : Nat) :
    (correctedCoveringWeights m w c).length = m := by
  induction m generalizing w c with
  | zero => rfl
  | succ m ih =>
    by_cases h : c ≤ w <;>
      simp [correctedCoveringWeights,h,doubling_weights_length,ih]

theorem corrected_covering_weights_permutation (m w c : Nat)
    (hm : 0 < m) (hc : c ≤ w*(2^m-1)) :
    List.Perm (correctedCoveringWeights m w c)
      ((w+c) :: doublingWeights (m-1) (2*w)) := by
  induction m generalizing w c with
  | zero => omega
  | succ m ih =>
    cases m with
    | zero =>
      have hcw : c ≤ w := by simpa using hc
      simp [correctedCoveringWeights,hcw,doublingWeights]
    | succ m =>
      by_cases hcw : c ≤ w
      · simp [correctedCoveringWeights,hcw]
      · have hc' : c-w ≤ (2*w)*(2^(m+1)-1) := by
          have hpos := power_two_positive (m+1)
          simp only [Nat.pow_succ] at hc hpos ⊢
          rw [Nat.mul_sub] at hc ⊢
          simp only [Nat.mul_one,Nat.mul_assoc,Nat.mul_left_comm,Nat.mul_comm] at hc ⊢
          omega
        have ht := ih (2*w) (c-w) (by omega) hc'
        have he : 2*w+(c-w) = w+c := by omega
        rw [he] at ht
        simp only [correctedCoveringWeights,hcw,ite_false,Nat.add_sub_cancel,doublingWeights]
        exact (List.Perm.cons (2*w) ht).trans (List.Perm.swap _ _ _)

theorem doubling_weights_sum (m w : Nat) :
    (doublingWeights m w).sum = w*(2^m-1) := by
  induction m generalizing w with
  | zero => simp [doublingWeights]
  | succ m ih =>
    simp only [doublingWeights,List.sum_cons,ih]
    have hp := power_two_positive m
    have hk : 1+2*(2^m-1) = 2^(m+1)-1 := by
      rw [Nat.pow_succ]
      omega
    calc
      w+(2*w)*(2^m-1) = w*(1+2*(2^m-1)) := by
        simp [Nat.mul_add,Nat.mul_assoc,Nat.mul_comm]
      _ = w*(2^(m+1)-1) := by rw [hk]

theorem corrected_covering_weights_sum (m w c : Nat)
    (hm : 0 < m) (hc : c ≤ w*(2^m-1)) :
    (correctedCoveringWeights m w c).sum = w*(2^m-1)+c := by
  have hp := corrected_covering_weights_permutation m w c hm hc
  have hs := hp.sum_nat
  rw [List.sum_cons,doubling_weights_sum] at hs
  have hm' : m-1+1 = m := by omega
  have hpow : 2^m = 2^(m-1)*2 := by
    calc
      2^m = 2^(m-1+1) := by rw [hm']
      _ = 2^(m-1)*2 := Nat.pow_succ ..
  have hpos := power_two_positive (m-1)
  have hk : 1+2*(2^(m-1)-1) = 2^m-1 := by omega
  calc
    (correctedCoveringWeights m w c).sum =
      w+c+(2*w)*(2^(m-1)-1) := hs
    _ = w*(1+2*(2^(m-1)-1))+c := by
      simp only [Nat.mul_add,Nat.mul_one,Nat.mul_assoc,Nat.mul_comm]
      omega
    _ = w*(2^m-1)+c := by rw [hk]

theorem corrected_covering_weight_loop (n : Nat) (hn : 3 ≤ n) :
    (correctedCoveringWeights (n-1).log2 1 (n-1-2^(n-1).log2)).length =
      (n-1).log2 ∧
    List.Perm (correctedCoveringWeights (n-1).log2 1 (n-1-2^(n-1).log2))
      ((n-2^(n-1).log2) :: doublingWeights ((n-1).log2-1) 2) ∧
    (correctedCoveringWeights (n-1).log2 1 (n-1-2^(n-1).log2)).sum = n-2 := by
  have hm : 0 < (n-1).log2 := by
    rw [Nat.log2_def,ite_eq_left (by omega)]
    omega
  obtain ⟨hl,hu⟩ := log2_power_bracket (n-1) (by omega)
  have hc : n-1-2^(n-1).log2 ≤ 1*(2^(n-1).log2-1) := by
    simp only [Nat.pow_succ] at hu
    omega
  have hp := corrected_covering_weights_permutation (n-1).log2 1
    (n-1-2^(n-1).log2) hm hc
  have hs := corrected_covering_weights_sum (n-1).log2 1
    (n-1-2^(n-1).log2) hm hc
  have he : 1+(n-1-2^(n-1).log2) = n-2^(n-1).log2 := by omega
  rw [he] at hp
  exact ⟨corrected_covering_weights_length _ _ _,hp,by omega⟩


def correctedCoveringRemainder : Nat → Nat → Nat → Nat
  | 0,_,c => c
  | m+1,w,c => if c ≤ w then 0 else correctedCoveringRemainder m (2*w) (c-w)

theorem corrected_covering_remainder_zero (m w c : Nat)
    (hc : c ≤ w*(2^m-1)) :
    correctedCoveringRemainder m w c = 0 := by
  induction m generalizing w c with
  | zero => simp [correctedCoveringRemainder] at ⊢; simpa using hc
  | succ m ih =>
    by_cases hcw : c ≤ w
    · simp [correctedCoveringRemainder,hcw]
    · have hc' : c-w ≤ (2*w)*(2^m-1) := by
        have hpos := power_two_positive m
        simp only [Nat.pow_succ] at hc
        rw [Nat.mul_sub] at hc ⊢
        simp only [Nat.mul_one,Nat.mul_assoc,Nat.mul_left_comm,Nat.mul_comm] at hc ⊢
        omega
      simpa [correctedCoveringRemainder,hcw] using ih (2*w) (c-w) hc'

theorem corrected_covering_weight_loop_terminates (n : Nat) (hn : 3 ≤ n) :
    correctedCoveringRemainder (n-1).log2 1 (n-1-2^(n-1).log2) = 0 := by
  obtain ⟨hl,hu⟩ := log2_power_bracket (n-1) (by omega)
  apply corrected_covering_remainder_zero
  simp only [Nat.pow_succ] at hu
  omega


/-- The coefficient-producing portion of the literal printed algorithm at n=3.
    Later undefined diagnostic identifiers are outside this extracted fragment. -/
def olderPrintedCoveringThreeQubo : Quadratic 4 :=
  olderKSatQubo 3 1 (fun _ => 1) [.linear (-5) 0] 6

theorem older_printed_covering_three_coefficients :
    (3-1).log2 = 1 ∧
    (3-1-2^((3-1).log2) : Nat) = 0 ∧
    -( (-2 : Int)*1 + 1*(1-1)/2 + 3*(3+1)/2 + 1*1 ) = -5 := by
  decide

theorem older_printed_covering_three_true_energy (s0 : Bool) :
    olderPrintedCoveringThreeQubo.eval
      (joinAssignment (fun _ => true : Assignment 3) (fun _ => s0 : Assignment 1)) =
      if s0 then 1 else 3 := by
  change (olderKSatQubo 3 1 (fun _ => 1) [.linear (-5) 0] 6).eval _ = _
  rw [older_k_sat_qubo_population]
  cases s0 <;> decide

theorem older_printed_covering_three_rejects_true :
    ∀ s : Assignment 1,
      olderPrintedCoveringThreeQubo.eval
        (joinAssignment (fun _ => true : Assignment 3) s) ≠ 0 := by
  intro s
  have hs : s = (fun _ => s 0) := by
    funext i
    have hi : i = 0 := Fin.ext (by omega)
    subst i
    rfl
  rw [hs,older_printed_covering_three_true_energy]
  cases s 0 <;> decide

theorem older_printed_covering_three_not_encodes :
    ¬ Encodes
      (fun (x : Assignment 3) (s : Assignment 1) =>
        olderPrintedCoveringThreeQubo.eval (joinAssignment x s))
      (fun x => disjunction 3 x = true) := by
  intro he
  have hx : disjunction 3 (fun _ => true) = true := by decide
  obtain ⟨s,hs⟩ := (he.zero_iff _).mpr hx
  exact older_printed_covering_three_rejects_true s hs

/-- The defined n=7 carry fragment, correcting only the S/S_v name mismatch,
    retaining the printed halving, produces descending weights [3,0]. -/
def olderPrintedSevenWeightFragment : List Nat :=
  let low := 1/2
  let remaining := 2-1
  [2+remaining,low]

theorem older_printed_seven_weight_fragment :
    olderPrintedSevenWeightFragment = [3,0] ∧
    olderPrintedSevenWeightFragment.sum ≠ 7-2 := by
  decide


theorem older_general_clause_optimal (n : Nat) (hn : 3 ≤ n) :
    RealizesCost
      (fun (x : Assignment n) (s : Assignment (n-1).log2) =>
        (olderGeneralClauseQubo n).eval (joinAssignment x s))
      (fun x => if disjunction n x then 0 else 1) ∧
    (∀ (m : Nat) (q : Quadratic (n+m)),
      Encodes (fun (x : Assignment n) (s : Assignment m) => q.eval (joinAssignment x s))
        (fun x => disjunction n x = true) →
      (n-1).log2 ≤ m) := by
  refine ⟨older_general_clause_realizes_cost n hn,?_⟩
  intro m q he
  exact disjunction_auxiliary_log_lower_bound n m (by omega) q he

end CryptoQUBO
