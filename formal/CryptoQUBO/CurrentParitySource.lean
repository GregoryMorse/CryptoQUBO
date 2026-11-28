module
public import CryptoQUBO.QuboPopulation
public import CryptoQUBO.ManuscriptRegisterBoundary
public import CryptoQUBO.ManuscriptErrata
public import CryptoQUBO.PublishedIssues
public import Mathlib.Data.Fintype.BigOperators
@[expose] public section
namespace CryptoQUBO
open scoped BigOperators

theorem current_parity_assignment_card (width : Nat) :
    Fintype.card (Assignment width)=2^width := by
  simp [Assignment,Fintype.card_fun]

/-- Decoder competitors are arbitrary integer-valued functions; outliers are allowed. -/
theorem current_parity_register_lower_bound (cap width : Nat)
    (decode : Assignment width → Int)
    (covers : ∀ t : Fin cap, ∃ s, decode s=(t.val+1 : Nat)) :
    ceilLog2 cap≤width := by
  classical
  let pick (t : Fin cap) : Assignment width := Classical.choose (covers t)
  have hp (t : Fin cap) : decode (pick t)=(t.val+1 : Nat) := Classical.choose_spec (covers t)
  have hi : Function.Injective pick := by
    intro a b h
    have hd:=congrArg decode h
    rw [hp,hp] at hd
    apply Fin.ext
    omega
  have hc:=Fintype.card_le_of_injective pick hi
  rw [Fintype.card_fin,current_parity_assignment_card] at hc
  exact ceilLog2_least cap width hc

theorem current_parity_odd_register_lower_bound (cap width : Nat)
    (decode : Assignment width → Int)
    (covers : ∀ t : Fin cap, ∃ s, decode s=2*((t.val+1 : Nat) : Int)-1) :
    ceilLog2 cap≤width := by
  apply current_parity_register_lower_bound cap width (fun s => (decode s+1)/2)
  intro t
  obtain ⟨s,hs⟩:=covers t
  exact ⟨s,by rw [hs]; omega⟩

theorem current_parity_register_capacity_attained (cap : Nat) (hcap : 0<cap) :
    ∃ decode : Assignment (ceilLog2 cap) → Int,
      (∀ s, 1≤decode s ∧ decode s≤(cap : Int)) ∧
      (∀ t : Fin cap, ∃ s, decode s=(t.val+1 : Nat)) := by
  unfold ceilLog2
  refine ⟨fun s => 1+(boundedValue (cap-1) s : Int),?_,?_⟩
  · intro s
    dsimp only
    have hb:=boundedValue_bound (cap-1) s
    omega
  · intro t
    obtain ⟨s,hs⟩:=boundedValue_covers (cap-1) t.val (by have ht:=t.isLt; omega)
    refine ⟨s,?_⟩
    dsimp only
    rw [hs]
    omega

theorem current_parity_relaxed_high_bound (width cap : Nat)
    (hlo : 2^width≤cap) (hhi : cap≤2^(width+1)) :
    cap-1-(∑ i : Fin width,2^i.val)≤2^width := by
  rw [manuscript_binary_weight_sum]
  have hp:=power_two_positive width
  simp only [Nat.pow_succ] at hhi
  omega

theorem current_parity_canonical_high_bound (cap : Nat) (hcap : 2≤cap) :
    1≤cap-1-(∑ i : Fin (ceilLog2 cap-1),2^i.val) ∧
    cap-1-(∑ i : Fin (ceilLog2 cap-1),2^i.val)≤2^(ceilLog2 cap-1) := by
  obtain ⟨hl,hu⟩:=manuscript_eq15_ceil_log_brackets cap hcap
  have hw:=manuscript_eq15_ceil_log_width cap hcap
  have ht : 2^(ceilLog2 cap-1)<cap := by
    by_cases he : cap≤2^(ceilLog2 cap-1)
    · have hm:=ceilLog2_least cap (ceilLog2 cap-1) he
      omega
    · omega
  constructor
  · rw [manuscript_binary_weight_sum]
    have hp:=power_two_positive (ceilLog2 cap-1)
    omega
  · exact current_parity_relaxed_high_bound _ _ hl hu

theorem current_parity_positive_odd_targets (T : Int) :
    (0<T ∧ T%2=1) ↔ ∃ t : Nat, 1≤t ∧ T=2*(t : Int)-1 := by
  constructor
  · rintro ⟨ht,ho⟩
    refine ⟨((T+1)/2).toNat,?_,?_⟩ <;> omega
  · rintro ⟨t,ht,hT⟩
    omega

theorem current_parity_finite_odd_targets (n p : Nat) (hp : p≤n) :
    p%2=1 ↔ ∃ t : Nat, 1≤t ∧ t≤(n+1)/2 ∧ p=2*t-1 := by
  constructor
  · intro ho
    exact ⟨(p+1)/2,by omega,by omega,by omega⟩
  · rintro ⟨t,ht,_,h⟩
    omega

theorem current_parity_half_cap_width (n : Nat) (hn : 1≤n) :
    1+(n-1)/2=(n+1)/2 ∧ registerWidth ((n-1)/2)=ceilLog2 ((n+1)/2) := by
  have he : (n+1)/2-1=(n-1)/2 := by omega
  exact ⟨by omega,by rw [ceilLog2,he]⟩

theorem current_parity_unbounded_square_minimum (p : Nat) :
    (∀ t : Nat, 1≤t → (if p%2=1 then (0 : Int) else 1)≤squarePenalty (p : Int) (2*(t : Int)-1)) ∧
    (∃ t : Nat, 1≤t ∧ squarePenalty (p : Int) (2*(t : Int)-1)=(if p%2=1 then 0 else 1)) := by
  constructor
  · intro t ht
    by_cases ho : p%2=1
    · simpa only [ho,if_pos] using squarePenalty_nonnegative (p : Int) (2*(t : Int)-1)
    · have hd : (p : Int)-(2*(t : Int)-1)≠0 := by omega
      have hz : squarePenalty (p : Int) (2*(t : Int)-1)≠0 := by
        intro hz
        have he:=(squarePenalty_zero_iff _ _).mp hz
        omega
      have hn:=squarePenalty_nonnegative (p : Int) (2*(t : Int)-1)
      have hs : 0<squarePenalty (p : Int) (2*(t : Int)-1) := by omega
      simp only [ho,if_neg]
      omega
  · refine ⟨p/2+1,by omega,?_⟩
    by_cases ho : p%2=1
    · have hd : (p : Int)-(2*((p/2+1 : Nat) : Int)-1)=0 := by omega
      simp only [squarePenalty,hd,ho,if_pos]
      decide
    · have hd : (p : Int)-(2*((p/2+1 : Nat) : Int)-1)=-1 := by omega
      simp only [squarePenalty,hd,ho,if_neg]
      decide

theorem current_parity_population_literal (n : Nat) (x : Assignment n) :
    (population n x : Int)=∑ i : Fin n,bit (x i) := by
  rw [manuscript_population_finset_sum]
  simp only [Nat.cast_sum,natBit_cast]

theorem current_parity_square_qubo_literal (n : Nat) (x : Assignment n)
    (s : Assignment (registerWidth ((n-1)/2))) :
    (parityBitsQubo n ((n-1)/2) 1).eval (joinAssignment x s)=
      ((∑ i : Fin n,bit (x i))-(2*(1+(boundedValue ((n-1)/2) s : Int))-1))^2 := by
  rw [oddBitsQubo_join]
  simp only [oddBitsEnergy,oddRegisterEnergy,populationFin,squarePenalty]
  rw [current_parity_population_literal]
  congr 1
  omega

theorem current_parity_empty_square (s : Assignment 0) :
    oddBitsEnergy 0 Fin.elim0 s=1 := by rfl

theorem current_parity_zero_cap_register_failure (s : Assignment 0) :
    manuscriptEq14 0 s=1 ∧ ¬ (1≤manuscriptEq14 0 s ∧ manuscriptEq14 0 s≤0) := by
  rw [manuscript_eq14_zero_width]
  decide

theorem current_parity_OR_boolean_literal (n : Nat) (x : Assignment n) :
    (∃ t : Nat, 1≤t ∧ t≤(n+1)/2 ∧
      ((∑ i : Fin n,bit (x i))-(2*(t : Int)-1))*
      ((∑ i : Fin n,bit (x i))-2*(t : Int))=0) ↔ disjunction n x=true := by
  have he:=correctedOrPairedEnergy_encodes n (population n x) (population_bound n x)
  simpa only [correctedOrPairedEnergy,current_parity_population_literal,population_positive_iff] using he

def currentParityOrQubo (n cap : Nat) : Quadratic (n+registerWidth cap) :=
  let d:=affineDifference (populationAffine n (inputIndex n (registerWidth cap)))
    ([LTerm.constant 1] ++ affineScale 2 (boundedAffine cap (auxIndex n (registerWidth cap))))
  affineProductQubo d (d ++ [LTerm.constant (-1)])

theorem current_parity_OR_qubo_literal (n cap : Nat) (x : Assignment n)
    (s : Assignment (registerWidth cap)) :
    (currentParityOrQubo n cap).eval (joinAssignment x s)=
      correctedOrPairedEnergy (population n x : Int) (1+(boundedValue cap s : Int)) := by
  simp only [currentParityOrQubo,affineProductQubo_correct,affineDifference_eval,
    populationAffine_correct,boundedAffine_correct,joinAssignment_input,joinAssignment_aux,
    affineEval_append,affineEval_cons,affineEval_nil,linearTermEval,affineScale_eval]
  unfold correctedOrPairedEnergy
  ring

theorem current_parity_OR_qubo_encodes (n : Nat) (hn : 1≤n) :
    Encodes (fun (x : Assignment n) (s : Assignment (registerWidth ((n-1)/2))) =>
      (currentParityOrQubo n ((n-1)/2)).eval (joinAssignment x s))
      (fun x => disjunction n x=true) := by
  refine ⟨?_,?_⟩
  · intro x s
    change 0≤(currentParityOrQubo n ((n-1)/2)).eval (joinAssignment x s)
    rw [current_parity_OR_qubo_literal]
    exact correctedOrPairedEnergy_nonnegative _ _
  · intro x
    rw [←population_positive_iff]
    constructor
    · rintro ⟨s,hs⟩
      change (currentParityOrQubo n ((n-1)/2)).eval (joinAssignment x s)=0 at hs
      rw [current_parity_OR_qubo_literal] at hs
      have ht:=boundedValue_bound ((n-1)/2) s
      have hz:=(correctedOrPairedEnergy_zero_iff _ _).mp hs
      omega
    · intro hp
      obtain ⟨t,ht,hu,hz⟩:=
        (correctedOrPairedEnergy_encodes n (population n x) (population_bound n x)).mpr hp
      obtain ⟨s,hs⟩:=boundedValue_covers ((n-1)/2) (t-1) (by omega)
      refine ⟨s,?_⟩
      change (currentParityOrQubo n ((n-1)/2)).eval (joinAssignment x s)=0
      rw [current_parity_OR_qubo_literal,hs]
      have he : (1 : Int)+(t-1 : Nat)=(t : Int) := by omega
      rw [he]
      exact hz

theorem current_parity_OR_odd_endpoint (n : Nat) (hn : n%2=1) :
    2*((n+1)/2)=n+1 ∧
    correctedOrPairedEnergy (n : Int) (((n+1)/2 : Nat) : Int)=0 := by
  constructor
  · omega
  · apply (correctedOrPairedEnergy_zero_iff _ _).mpr
    exact Or.inl (by omega)

theorem current_parity_power_two_ceil_log (width : Nat) :
    ceilLog2 (2^width)=width := by
  have hl:=ceilLog2_least (2^width) width (Nat.le_refl _)
  have hc:=ceilLog2_capacity (2^width)
  have hr : width≤ceilLog2 (2^width) := by
    by_cases he : width≤ceilLog2 (2^width)
    · exact he
    · have hp:=power_two_monotone (ceilLog2 (2^width)+1) width (by omega)
      have hpos:=power_two_positive (ceilLog2 (2^width))
      simp only [Nat.pow_succ] at hp
      omega
  omega

theorem current_parity_power_two_floor_log (width : Nat) :
    (2^width).log2=width := by
  have hb:=log2_power_bracket (2^width) (power_two_positive width)
  by_cases hl : (2^width).log2<width
  · have hp:=power_two_monotone ((2^width).log2+1) width (by omega)
    omega
  · by_cases he : width=(2^width).log2
    · exact he.symm
    · have hp:=power_two_monotone (width+1) (2^width).log2 (by omega)
      have hpos:=power_two_positive width
      simp only [Nat.pow_succ] at hp
      omega

theorem current_parity_half_cap_least (n cap : Nat) (hn : 1≤n)
    (hc : ∀ p : Nat, p≤n → p%2=1 → ∃ t : Nat, 1≤t ∧ t≤cap ∧ p=2*t-1) :
    (n+1)/2≤cap := by
  have hp : 2*((n+1)/2)-1≤n := by omega
  have ho : (2*((n+1)/2)-1)%2=1 := by omega
  obtain ⟨t,ht,hu,hp'⟩:=hc (2*((n+1)/2)-1) hp ho
  omega

theorem current_parity_bounded_square_minimum (n p : Nat) (hn : 1≤n) (hp : p≤n) :
    ∃ t : Nat, 1≤t ∧ t≤(n+1)/2 ∧
      squarePenalty (p : Int) (2*(t : Int)-1)=(if p%2=1 then 0 else 1) := by
  let t:=min (p/2+1) ((n+1)/2)
  have ht : 1≤t := by
    change 1≤min (p/2+1) ((n+1)/2)
    exact Nat.le_min.mpr ⟨by omega,by omega⟩
  have hu : t≤(n+1)/2 := Nat.min_le_right _ _
  refine ⟨t,ht,hu,?_⟩
  by_cases ho : p%2=1
  · have hm : p/2+1≤(n+1)/2 := by omega
    have hd : (p : Int)-(2*(t : Int)-1)=0 := by
      simp only [t,Nat.min_eq_left hm]
      omega
    simp only [squarePenalty,hd,ho,ite_eq_left]
    decide
  · have hd : (p : Int)-(2*(t : Int)-1)=1 ∨ (p : Int)-(2*(t : Int)-1)=-1 := by
      by_cases hm : p/2+1≤(n+1)/2
      · simp only [t,Nat.min_eq_left hm]
        omega
      · have hr : (n+1)/2≤p/2+1 := by omega
        simp only [t,Nat.min_eq_right hr]
        omega
    rcases hd with hd | hd <;> simp only [squarePenalty,hd,ho,ite_eq_right] <;> decide

def currentParityHighestFirst (width : Nat) (s : Assignment (width+1)) : Assignment (width+1) :=
  Fin.cases (s ⟨width,by omega⟩) (fun i => s ⟨i.val,by omega⟩)

/-- cap=lowCap+2 parameterizes every non-singleton positive cap. -/
theorem current_parity_eq15_bounded_literal (lowCap : Nat)
    (s : Assignment ((lowCap+1).log2+1)) :
    manuscriptEq15 ((lowCap+1).log2) (lowCap+2) s=
      1+boundedValue (lowCap+1) (currentParityHighestFirst (lowCap+1).log2 s) := by
  have hb:=log2_power_bracket (lowCap+1) (by omega)
  have hl : 2^(lowCap+1).log2≤lowCap+2 := by omega
  rw [manuscriptEq15,manuscript_eq15_matches_relaxed_register _ _ hl]
  simp [boundedValue,currentParityHighestFirst,manuscriptSplitHighest]
  rfl

theorem current_parity_cap_parameterization (cap : Nat) :
    2≤cap ↔ ∃ lowCap : Nat, cap=lowCap+2 := by
  constructor
  · intro h
    exact ⟨cap-2,by omega⟩
  · rintro ⟨lowCap,h⟩
    omega

end CryptoQUBO
