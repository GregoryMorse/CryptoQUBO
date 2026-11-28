module
public import CryptoQUBO.OlderCoveringCounts
public import CryptoQUBO.Composition
@[expose] public section
namespace CryptoQUBO

def CoveringSelection : List Nat → Nat → Prop
  | [],v => v = 0
  | w::ws,v => CoveringSelection ws v ∨
      ∃ t, CoveringSelection ws t ∧ v = w+t

theorem covering_selection_permutation (ws vs : List Nat) (h : List.Perm ws vs) :
    ∀ v, CoveringSelection ws v ↔ CoveringSelection vs v := by
  induction h with
  | nil => intro v; rfl
  | cons w h ih =>
    intro v
    simp only [CoveringSelection]
    constructor
    · rintro (hv | ⟨t,ht,he⟩)
      · exact Or.inl ((ih v).mp hv)
      · exact Or.inr ⟨t,(ih t).mp ht,he⟩
    · rintro (hv | ⟨t,ht,he⟩)
      · exact Or.inl ((ih v).mpr hv)
      · exact Or.inr ⟨t,(ih t).mpr ht,he⟩
  | swap a b ws =>
    intro v
    simp only [CoveringSelection]
    constructor
    · rintro ((hv | ⟨t,ht,he⟩) | ⟨t,(ht | ⟨u,hu,he'⟩),he⟩)
      · exact Or.inl (Or.inl hv)
      · exact Or.inr ⟨t,Or.inl ht,he⟩
      · exact Or.inl (Or.inr ⟨t,ht,he⟩)
      · exact Or.inr ⟨b+u,Or.inr ⟨u,hu,rfl⟩,by omega⟩
    · rintro ((hv | ⟨t,ht,he⟩) | ⟨t,(ht | ⟨u,hu,he'⟩),he⟩)
      · exact Or.inl (Or.inl hv)
      · exact Or.inr ⟨t,Or.inl ht,he⟩
      · exact Or.inl (Or.inr ⟨t,ht,he⟩)
      · exact Or.inr ⟨a+u,Or.inr ⟨u,hu,rfl⟩,by omega⟩
  | trans h1 h2 ih1 ih2 => intro v; exact (ih1 v).trans (ih2 v)

theorem covering_doubling_selection (m w t : Nat) (ht : t < 2^m) :
    CoveringSelection (doublingWeights m w) (w*t) := by
  induction m generalizing w t with
  | zero =>
    have hz : t = 0 := by simpa using ht
    subst t
    simp [doublingWeights,CoveringSelection]
  | succ m ih =>
    have hq : t/2 < 2^m := by
      simp only [Nat.pow_succ] at ht
      omega
    have htail := ih (2*w) (t/2) hq
    simp only [doublingWeights,CoveringSelection]
    by_cases hr : t%2 = 0
    · apply Or.inl
      have he : t = 2*(t/2) := by omega
      have he' : w*t = (2*w)*(t/2) := by
        calc
          w*t = w*(2*(t/2)) := congrArg (fun z => w*z) he
          _ = (2*w)*(t/2) := by simp only [Nat.mul_comm,Nat.mul_left_comm]
      rwa [← he'] at htail
    · apply Or.inr
      refine ⟨(2*w)*(t/2),htail,?_⟩
      have he : t = 1+2*(t/2) := by omega
      calc
        w*t = w*(1+2*(t/2)) := congrArg (fun z => w*z) he
        _ = w+(2*w)*(t/2) := by
          simp only [Nat.mul_add,Nat.mul_one,Nat.mul_comm,Nat.mul_left_comm]

theorem covering_canonical_adjacent_coverage (k a v : Nat)
    (ha : a ≤ 2*2^k)
    (hv : v ≤ a+2*(2^k-1)+1) :
    ∃ t, CoveringSelection (a::doublingWeights k 2) t ∧ (v=t ∨ v=t+1) := by
  have hp := power_two_positive k
  by_cases hs : v < 2*2^k
  · have hq : v/2 < 2^k := by omega
    refine ⟨2*(v/2),Or.inl (covering_doubling_selection k 2 (v/2) hq),?_⟩
    omega
  · have hq : (v-a)/2 < 2^k := by omega
    refine ⟨a+2*((v-a)/2),
      Or.inr ⟨2*((v-a)/2),covering_doubling_selection k 2 ((v-a)/2) hq,rfl⟩,?_⟩
    omega

theorem older_corrected_covering_selection (n v : Nat) (hn : 3 ≤ n)
    (hv : v ≤ n-1) :
    ∃ t, CoveringSelection
      (correctedCoveringWeights (n-1).log2 1 (n-1-2^(n-1).log2)) t ∧
      (v=t ∨ v=t+1) := by
  obtain ⟨hl,hu⟩ := log2_power_bracket (n-1) (by omega)
  have hm : 0 < (n-1).log2 := by
    rw [Nat.log2_def,ite_eq_left (by omega)]
    omega
  have he : (n-1).log2-1+1 = (n-1).log2 := by omega
  have hpow : 2^((n-1).log2) = 2*2^((n-1).log2-1) := by
    calc
      2^((n-1).log2) = 2^((n-1).log2-1+1) := congrArg (fun z => 2^z) he.symm
      _ = 2*2^((n-1).log2-1) := by simp only [Nat.pow_succ,Nat.mul_comm]
  have hp := power_two_positive ((n-1).log2-1)
  obtain ⟨t,ht,heq⟩ := covering_canonical_adjacent_coverage
    ((n-1).log2-1) (n-2^(n-1).log2) v (by
      simp only [Nat.pow_succ] at hu
      omega) (by omega)
  have hperm := (corrected_covering_weight_loop n hn).2.1
  exact ⟨t,(covering_selection_permutation _ _ hperm t).mpr ht,heq⟩

def selectedWeightValue : (ws : List Nat) → Assignment ws.length → Nat
  | [],_ => 0
  | w::ws,s => w*natBit (s 0) + selectedWeightValue ws (fun i => s i.succ)

theorem covering_selection_assignment (ws : List Nat) (v : Nat) :
    CoveringSelection ws v ↔ ∃ s : Assignment ws.length, selectedWeightValue ws s = v := by
  induction ws generalizing v with
  | nil =>
    simp only [CoveringSelection,selectedWeightValue]
    constructor
    · intro hv; exact ⟨Fin.elim0,hv.symm⟩
    · rintro ⟨s,h⟩; exact h.symm
  | cons w ws ih =>
    simp only [CoveringSelection]
    constructor
    · rintro (hv | ⟨t,ht,he⟩)
      · obtain ⟨s,hs⟩ := (ih v).mp hv
        exact ⟨Fin.cases false s,by simp [selectedWeightValue,natBit,hs]⟩
      · obtain ⟨s,hs⟩ := (ih t).mp ht
        exact ⟨Fin.cases true s,by simp [selectedWeightValue,natBit,hs,he]⟩
    · rintro ⟨s,hs⟩
      cases hb : s 0
      · apply Or.inl
        apply (ih v).mpr
        exact ⟨(fun i => s i.succ),by simpa [selectedWeightValue,natBit,hb] using hs⟩
      · apply Or.inr
        refine ⟨selectedWeightValue ws (fun i => s i.succ),
          (ih _).mpr ⟨(fun i => s i.succ),rfl⟩,?_⟩
        simpa [selectedWeightValue,natBit,hb] using hs.symm

theorem selected_weight_value_bound (ws : List Nat) (s : Assignment ws.length) :
    selectedWeightValue ws s ≤ ws.sum := by
  induction ws with
  | nil => exact Nat.le_refl 0
  | cons w ws ih =>
    have ht := ih (fun i => s i.succ)
    cases hb : s 0 <;> simp [selectedWeightValue,natBit,hb,List.sum_cons] <;> omega

theorem selected_weight_value_all_true (ws : List Nat) :
    selectedWeightValue ws (fun _ => true) = ws.sum := by
  induction ws with
  | nil => rfl
  | cons w ws ih => simp [selectedWeightValue,natBit,ih]

theorem list_weighted_sum_eq_selected (ws : List Nat) (s : Assignment ws.length) :
    weightedSum ws.length (fun i => (ws.get i : Int)) s =
      (selectedWeightValue ws s : Int) := by
  induction ws with
  | nil => simp [weightedSum,sumFn,selectedWeightValue]
  | cons w ws ih =>
    simp only [List.length_cons]
    rw [weighted_sum_succ]
    have ht := ih (fun i => s i.succ)
    change (w : Int)*bit (s 0) +
      weightedSum ws.length (fun i => (ws.get i : Int)) (fun i => s i.succ) =
      (selectedWeightValue (w::ws) s : Int)
    rw [ht]
    cases hb : s 0 <;> simp [selectedWeightValue,natBit,bit,hb,Int.natCast_add]

def coveringListQubo (n : Nat) (ws : List Nat) : Quadratic (n+ws.length) :=
  olderKSatQubo n ws.length (fun i => (ws.get i : Int))
    (olderAuxiliaryTerms n ws.length (fun i => (ws.get i : Int)))
    ((n : Int)*((n : Int)-1)/2)

theorem covering_list_realizes_cost (n : Nat) (hn : 2 ≤ n) (ws : List Nat)
    (hsum : ws.sum = n-2)
    (hcover : ∀ v, v ≤ n-1 →
      ∃ t, CoveringSelection ws t ∧ (v=t ∨ v=t+1)) :
    RealizesCost
      (fun (x : Assignment n) (s : Assignment ws.length) =>
        (coveringListQubo n ws).eval (joinAssignment x s))
      (fun x => if disjunction n x then 0 else 1) := by
  apply older_general_realizes_cost
  · intro s
    rw [list_weighted_sum_eq_selected]
    have hb := selected_weight_value_bound ws s
    rw [hsum] at hb
    omega
  · refine ⟨(fun _ => true),?_⟩
    rw [list_weighted_sum_eq_selected,selected_weight_value_all_true,hsum]
    omega
  · intro p hp
    obtain ⟨t,ht,he⟩ := hcover (n-p.val) (by omega)
    obtain ⟨s,hs⟩ := (covering_selection_assignment ws t).mp ht
    refine ⟨s,?_⟩
    rw [list_weighted_sum_eq_selected,hs]
    rcases he with he | he
    · exact Or.inr (by have hi := p.isLt; omega)
    · exact Or.inl (by have hi := p.isLt; omega)

def olderComputedCoveringWeights (n : Nat) : List Nat :=
  correctedCoveringWeights (n-1).log2 1 (n-1-2^(n-1).log2)

def olderComputedCoveringQubo (n : Nat) : Quadratic (n+(olderComputedCoveringWeights n).length) :=
  coveringListQubo n (olderComputedCoveringWeights n)

theorem older_computed_covering_realizes_cost (n : Nat) (hn : 3 ≤ n) :
    RealizesCost
      (fun (x : Assignment n) (s : Assignment (olderComputedCoveringWeights n).length) =>
        (olderComputedCoveringQubo n).eval (joinAssignment x s))
      (fun x => if disjunction n x then 0 else 1) := by
  apply covering_list_realizes_cost n (by omega)
  · exact (corrected_covering_weight_loop n hn).2.2
  · exact fun v hv => older_corrected_covering_selection n v hn hv

theorem older_computed_covering_encodes (n : Nat) (hn : 3 ≤ n) :
    Encodes
      (fun (x : Assignment n) (s : Assignment (olderComputedCoveringWeights n).length) =>
        (olderComputedCoveringQubo n).eval (joinAssignment x s))
      (fun x => disjunction n x = true) := by
  apply unit_cost_encodes
  simpa using older_computed_covering_realizes_cost n hn

theorem older_computed_covering_auxiliary_count (n : Nat) :
    (olderComputedCoveringWeights n).length = (n-1).log2 :=
  corrected_covering_weights_length _ _ _

theorem older_computed_covering_optimal (n : Nat) (hn : 3 ≤ n) :
    RealizesCost
      (fun (x : Assignment n) (s : Assignment (olderComputedCoveringWeights n).length) =>
        (olderComputedCoveringQubo n).eval (joinAssignment x s))
      (fun x => if disjunction n x then 0 else 1) ∧
    ∀ m (q : Quadratic (n+m)),
      Encodes (fun (x : Assignment n) (s : Assignment m) => q.eval (joinAssignment x s))
        (fun x => disjunction n x = true) → (olderComputedCoveringWeights n).length ≤ m := by
  refine ⟨older_computed_covering_realizes_cost n hn,?_⟩
  intro m q he
  rw [older_computed_covering_auxiliary_count]
  exact disjunction_auxiliary_log_lower_bound n m (by omega) q he


def coveringSourceBits (m j : Nat) : Assignment m := fun i => Nat.testBit j i.val

theorem covering_source_bits_binary_value (m : Nat) (s : Assignment m) :
    coveringSourceBits m (binaryValue m s) = s := by
  induction m with
  | zero => funext i; exact Fin.elim0 i
  | succ m ih =>
    funext i
    refine Fin.cases ?_ (fun k => ?_) i
    · change Nat.testBit (natBit (s 0)+2*binaryValue m (fun j => s j.succ)) 0 = s 0
      cases s 0 <;> simp [Nat.testBit_zero,natBit]
    · change Nat.testBit (natBit (s 0)+2*binaryValue m (fun j => s j.succ)) (k.val+1) =
        s k.succ
      rw [Nat.testBit_add_one]
      have hquot : (natBit (s 0)+2*binaryValue m (fun j => s j.succ))/2 =
          binaryValue m (fun j => s j.succ) := by
        cases s 0 <;> simp [natBit] <;> omega
      rw [hquot]
      exact congrFun (ih (fun j => s j.succ)) k

theorem covering_binary_value_source_bits (m j : Nat) (hj : j < 2^m) :
    binaryValue m (coveringSourceBits m j) = j := by
  obtain ⟨s,hs⟩ := binaryValue_covers m j hj
  rw [← hs,covering_source_bits_binary_value]

theorem covering_source_bits_injective (m j k : Nat)
    (hj : j < 2^m) (hk : k < 2^m)
    (he : coveringSourceBits m j = coveringSourceBits m k) : j = k := by
  have h := congrArg (binaryValue m) he
  rwa [covering_binary_value_source_bits m j hj,covering_binary_value_source_bits m k hk] at h

theorem covering_source_bitmask_iff (j i : Nat) :
    (j &&& 2^i) ≠ 0 ↔ Nat.testBit j i = true := by
  constructor
  · intro hn
    cases hb : Nat.testBit j i with
    | true => rfl
    | false =>
      exfalso
      apply hn
      apply Nat.eq_of_testBit_eq
      intro k
      rw [Nat.testBit_and,Nat.testBit_two_pow,Nat.zero_testBit]
      by_cases hk : i = k
      · subst k; simp [hb]
      · simp [hk]
  · intro hb he
    have ht := congrArg (fun v => Nat.testBit v i) he
    simp [Nat.testBit_and,Nat.zero_testBit,hb] at ht

theorem covering_source_endpoint_duplicate (m : Nat) :
    coveringSourceBits m (2^m) = coveringSourceBits m 0 := by
  funext i
  simp only [coveringSourceBits,Nat.testBit_two_pow,Nat.zero_testBit]
  have hn : m ≠ i.val := by have hi := i.isLt; omega
  simp [hn]

def correctedCoveringDiagnosticEnergy (n : Nat) (ws : List Nat) (p j : Nat) : Int :=
  -olderKSatPopulationEnergy n ws.length (fun i => (ws.get i : Int))
    (olderAuxiliaryTerms n ws.length (fun i => (ws.get i : Int)))
    ((n : Int)*((n : Int)-1)/2) (p : Int) (coveringSourceBits ws.length j)

def correctedCoveringDiagnosticRow (n : Nat) (ws : List Nat) (p : Nat) : List Int :=
  (List.range (2^ws.length)).map (correctedCoveringDiagnosticEnergy n ws p)

theorem corrected_covering_diagnostic_row_length (n p : Nat) (ws : List Nat) :
    (correctedCoveringDiagnosticRow n ws p).length = 2^ws.length := by
  simp [correctedCoveringDiagnosticRow]

theorem corrected_covering_population_nonnegative (n : Nat) (ws : List Nat)
    (p : Int) (s : Assignment ws.length) :
    0 ≤ olderKSatPopulationEnergy n ws.length (fun i => (ws.get i : Int))
      (olderAuxiliaryTerms n ws.length (fun i => (ws.get i : Int)))
      ((n : Int)*((n : Int)-1)/2) p s := by
  have he := older_population_energy_twice n ws.length (fun i => (ws.get i : Int)) p s
  have hp := adjacentPenalty_nonnegative p
    ((n : Int)-1-weightedSum ws.length (fun i => (ws.get i : Int)) s)
  omega

theorem older_corrected_diagnostic_row_contains_zero (n p : Nat)
    (hn : 3 ≤ n) (hp : 0 < p) (hpn : p ≤ n) :
    0 ∈ correctedCoveringDiagnosticRow n (olderComputedCoveringWeights n) p := by
  obtain ⟨t,ht,he⟩ := older_corrected_covering_selection n (n-p) hn (by omega)
  obtain ⟨s,hs⟩ := (covering_selection_assignment (olderComputedCoveringWeights n) t).mp ht
  have hw : weightedSum (olderComputedCoveringWeights n).length
      (fun i => ((olderComputedCoveringWeights n).get i : Int)) s = (t : Int) := by
    rw [list_weighted_sum_eq_selected,hs]
  have hz := older_population_energy_twice n (olderComputedCoveringWeights n).length
    (fun i => ((olderComputedCoveringWeights n).get i : Int)) (p : Int) s
  rw [hw] at hz
  have hr : adjacentPenalty (p : Int) ((n : Int)-1-(t : Int)) = 0 := by
    apply (adjacentPenalty_zero_iff _ _).mpr
    rcases he with he | he
    · exact Or.inr (by omega)
    · exact Or.inl (by omega)
  rw [hr] at hz
  apply List.mem_map.mpr
  refine ⟨binaryValue (olderComputedCoveringWeights n).length s,
    List.mem_range.mpr (binaryValue_bound _ s),?_⟩
  simp only [correctedCoveringDiagnosticEnergy,covering_source_bits_binary_value]
  omega

theorem integer_choose_successor_difference (p : Int) :
    p*(p+1)/2 = p*(p-1)/2+p := by
  have h0 := integer_choose_two_twice p
  have h1 := integer_choose_two_twice (p+1)
  simp only [Int.add_sub_cancel,Int.add_mul,Int.mul_add,Int.mul_sub,
    Int.mul_one,Int.one_mul,Int.two_mul] at h0 h1 ⊢
  omega

def printedPlusDiagnosticAfterOtherRepairs (n : Nat) (ws : List Nat) (p j : Nat) : Int :=
  correctedCoveringDiagnosticEnergy n ws p j - (p : Int)

theorem printed_plus_diagnostic_after_repairs_negative (n p j : Nat) (ws : List Nat)
    (hp : 0 < p) :
    printedPlusDiagnosticAfterOtherRepairs n ws p j < 0 := by
  have he := corrected_covering_population_nonnegative n ws (p : Int)
    (coveringSourceBits ws.length j)
  simp only [printedPlusDiagnosticAfterOtherRepairs,correctedCoveringDiagnosticEnergy]
  omega


def printedPlusDiagnosticLiteral (n : Nat) (ws : List Nat) (p j : Nat) : Int :=
  -((1-(n : Int))*(p : Int) + (p : Int)*((p : Int)+1)/2 +
    (n : Int)*((n : Int)-1)/2 +
    (p : Int)*weightedSum ws.length (fun i => (ws.get i : Int))
      (coveringSourceBits ws.length j) +
    termsEval (olderAuxiliaryTerms n ws.length (fun i => (ws.get i : Int)))
      (coveringSourceBits ws.length j))

theorem printed_plus_diagnostic_literal_identity (n p j : Nat) (ws : List Nat) :
    printedPlusDiagnosticLiteral n ws p j =
      printedPlusDiagnosticAfterOtherRepairs n ws p j := by
  simp only [printedPlusDiagnosticLiteral,printedPlusDiagnosticAfterOtherRepairs,
    correctedCoveringDiagnosticEnergy,olderKSatPopulationEnergy,
    integer_choose_successor_difference,weightedSum,Int.add_mul]
  simp only [Int.mul_comm]
  omega

theorem printed_plus_diagnostic_literal_negative (n p j : Nat) (ws : List Nat)
    (hp : 0 < p) : printedPlusDiagnosticLiteral n ws p j < 0 := by
  rw [printed_plus_diagnostic_literal_identity]
  exact printed_plus_diagnostic_after_repairs_negative n p j ws hp

theorem printed_plus_diagnostic_literal_no_zero (n p : Nat) (ws : List Nat)
    (hp : 0 < p) :
    0 ∉ (List.range (2^ws.length)).map (printedPlusDiagnosticLiteral n ws p) := by
  intro hz
  obtain ⟨j,_,hj⟩ := List.mem_map.mp hz
  have hn := printed_plus_diagnostic_literal_negative n p j ws hp
  omega


theorem older_corrected_diagnostic_row_zero_iff (n p : Nat) (hn : 3 ≤ n) :
    (0 ∈ correctedCoveringDiagnosticRow n (olderComputedCoveringWeights n) p) ↔
      0 < p ∧ p ≤ n := by
  constructor
  · intro hz
    obtain ⟨j,_,hj⟩ := List.mem_map.mp hz
    have he := older_population_energy_twice n (olderComputedCoveringWeights n).length
      (fun i => ((olderComputedCoveringWeights n).get i : Int)) (p : Int)
      (coveringSourceBits (olderComputedCoveringWeights n).length j)
    have hz' : olderKSatPopulationEnergy n (olderComputedCoveringWeights n).length
      (fun i => ((olderComputedCoveringWeights n).get i : Int))
      (olderAuxiliaryTerms n (olderComputedCoveringWeights n).length
        (fun i => ((olderComputedCoveringWeights n).get i : Int)))
      ((n : Int)*((n : Int)-1)/2) (p : Int)
      (coveringSourceBits (olderComputedCoveringWeights n).length j) = 0 := by
      simpa only [correctedCoveringDiagnosticEnergy,Int.neg_eq_zero] using hj
    rw [hz'] at he
    have hzpen : adjacentPenalty (p : Int)
        ((n : Int)-1-weightedSum (olderComputedCoveringWeights n).length
          (fun i => ((olderComputedCoveringWeights n).get i : Int))
          (coveringSourceBits (olderComputedCoveringWeights n).length j)) = 0 := by omega
    have hr := (adjacentPenalty_zero_iff _ _).mp hzpen
    have hsum := (corrected_covering_weight_loop n hn).2.2
    have hb := selected_weight_value_bound (olderComputedCoveringWeights n)
      (coveringSourceBits (olderComputedCoveringWeights n).length j)
    change _ ≤ (correctedCoveringWeights (n-1).log2 1 (n-1-2^(n-1).log2)).sum at hb
    rw [hsum] at hb
    rw [list_weighted_sum_eq_selected] at hr
    rcases hr with hr | hr <;> omega
  · rintro ⟨hp,hpn⟩
    exact older_corrected_diagnostic_row_contains_zero n p hn hp hpn

end CryptoQUBO
