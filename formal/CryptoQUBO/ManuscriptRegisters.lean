module
public import CryptoQUBO.BooleanPopulation
public import Mathlib.Algebra.BigOperators.Fin
public import Mathlib.Tactic.Ring
@[expose] public section
namespace CryptoQUBO
open scoped BigOperators

theorem manuscript_binary_value_weighted_sum (width : Nat) (s : Assignment width) :
    binaryValue width s=∑ i : Fin width, 2^i.val*natBit (s i) := by
  induction width with
  | zero => simp [binaryValue]
  | succ width ih =>
    simp only [binaryValue,Fin.sum_univ_succ,Fin.val_zero,Fin.val_succ,
      Nat.pow_zero,one_mul]
    rw [ih]
    rw [Finset.mul_sum]
    congr 1
    apply Finset.sum_congr rfl
    intro i _
    simp only [Nat.pow_succ]
    ring

theorem manuscript_binary_weight_sum (width : Nat) :
    (∑ i : Fin width, 2^i.val)=2^width-1 := by
  induction width with
  | zero => simp
  | succ width ih =>
    simp only [Fin.sum_univ_succ,Fin.val_zero,Fin.val_succ,Nat.pow_zero,Nat.pow_succ]
    have ht : (∑ i : Fin width, 2^i.val*2)=(∑ i : Fin width, 2^i.val)*2 :=
      (Finset.sum_mul _ _ _).symm
    rw [ht,ih]
    have hp := power_two_positive width
    omega

def manuscriptEq14 (width : Nat) (s : Assignment width) : Nat :=
  1+∑ i : Fin width, 2^i.val*natBit (s i)

theorem manuscript_eq14_matches_register (width : Nat) (s : Assignment width) :
    manuscriptEq14 width s=1+binaryValue width s := by
  rw [manuscriptEq14,manuscript_binary_value_weighted_sum]

theorem manuscript_eq14_exact_range (width value : Nat) :
    (∃ s : Assignment width, manuscriptEq14 width s=value) ↔ 1≤value ∧ value≤2^width := by
  constructor
  · rintro ⟨s,hs⟩
    have hb := binaryValue_bound width s
    rw [manuscript_eq14_matches_register] at hs
    omega
  · rintro ⟨hl,hu⟩
    obtain ⟨s,hs⟩ := binaryValue_covers width (value-1) (by omega)
    refine ⟨s,?_⟩
    rw [manuscript_eq14_matches_register,hs]
    omega

theorem manuscript_eq14_zero_width (s : Assignment 0) : manuscriptEq14 0 s=1 := by
  simp [manuscriptEq14]

def manuscriptSplitHighest (width : Nat) (s : Assignment (width+1)) :
    Bool × Assignment width :=
  (s ⟨width,by omega⟩,fun i => s ⟨i.val,by omega⟩)

def manuscriptJoinHighest (width : Nat) (s : Bool × Assignment width) :
    Assignment (width+1) := fun i =>
  if h : i.val<width then s.2 ⟨i.val,h⟩ else s.1

theorem manuscript_split_join_highest (width : Nat) (s : Bool × Assignment width) :
    manuscriptSplitHighest width (manuscriptJoinHighest width s)=s := by
  apply Prod.ext
  · simp [manuscriptSplitHighest,manuscriptJoinHighest]
  · funext i
    simp [manuscriptSplitHighest,manuscriptJoinHighest]

theorem manuscript_join_split_highest (width : Nat) (s : Assignment (width+1)) :
    manuscriptJoinHighest width (manuscriptSplitHighest width s)=s := by
  funext i
  by_cases h : i.val<width
  · simp [manuscriptJoinHighest,manuscriptSplitHighest,h]
  · have hi : i.val=width := by omega
    rcases i with ⟨i,hil⟩
    change i=width at hi
    subst i
    simp [manuscriptJoinHighest,manuscriptSplitHighest]

def manuscriptEq15Separated (lowerWidth tMax : Nat)
    (s : Bool × Assignment lowerWidth) : Nat :=
  1+(tMax-1-(∑ i : Fin lowerWidth,2^i.val))*natBit s.1+
    ∑ i : Fin lowerWidth,2^i.val*natBit (s.2 i)

def manuscriptEq15 (lowerWidth tMax : Nat) (s : Assignment (lowerWidth+1)) : Nat :=
  manuscriptEq15Separated lowerWidth tMax (manuscriptSplitHighest lowerWidth s)

theorem manuscript_eq15_matches_relaxed_register (width tMax : Nat)
    (hlo : 2^width≤tMax) (s : Bool × Assignment width) :
    manuscriptEq15Separated width tMax s=1+relaxedValue width (tMax-1) s := by
  have hp := power_two_positive width
  have hc : tMax-1-(2^width-1)=(tMax-1)+1-2^width := by omega
  simp only [manuscriptEq15Separated,manuscript_binary_weight_sum,hc,relaxedValue,
    manuscript_binary_value_weighted_sum]
  omega

theorem manuscript_eq15_separated_exact_range (width tMax value : Nat)
    (hlo : 2^width≤tMax) (hhi : tMax≤2^(width+1)) :
    (∃ s : Bool × Assignment width, manuscriptEq15Separated width tMax s=value) ↔
      1≤value ∧ value≤tMax := by
  have hp := power_two_positive width
  have hl' : 2^width≤(tMax-1)+1 := by omega
  have hu' : (tMax-1)+1≤2^(width+1) := by omega
  constructor
  · rintro ⟨s,hs⟩
    rw [manuscript_eq15_matches_relaxed_register width tMax hlo] at hs
    have hb := relaxedValue_bound width (tMax-1) hl' s
    omega
  · rintro ⟨hl,hu⟩
    obtain ⟨s,hs⟩ := relaxedValue_covers width (tMax-1) (value-1) hl' hu' (by omega)
    refine ⟨s,?_⟩
    rw [manuscript_eq15_matches_relaxed_register width tMax hlo,hs]
    omega

theorem manuscript_eq15_exact_range (width tMax value : Nat)
    (hlo : 2^width≤tMax) (hhi : tMax≤2^(width+1)) :
    (∃ s : Assignment (width+1), manuscriptEq15 width tMax s=value) ↔
      1≤value ∧ value≤tMax := by
  constructor
  · rintro ⟨s,hs⟩
    apply (manuscript_eq15_separated_exact_range width tMax value hlo hhi).mp
    exact ⟨manuscriptSplitHighest width s,hs⟩
  · intro h
    obtain ⟨s,hs⟩ := (manuscript_eq15_separated_exact_range width tMax value hlo hhi).mpr h
    refine ⟨manuscriptJoinHighest width s,?_⟩
    simpa only [manuscriptEq15,manuscript_split_join_highest] using hs

theorem manuscript_eq15_ceil_log_brackets (tMax : Nat) (h : 2≤tMax) :
    2^(ceilLog2 tMax-1)≤tMax ∧ tMax≤2^((ceilLog2 tMax-1)+1) := by
  have hc : 0<tMax-1 := by omega
  have he := floor_ceil_range_count (tMax-1) hc
  have hp := log2_power_bracket (tMax-1) hc
  have hv : tMax-1+1=tMax := by omega
  rw [hv] at he
  rw [he]
  omega

theorem manuscript_eq15_ceil_log_width (tMax : Nat) (h : 2≤tMax) :
    (ceilLog2 tMax-1)+1=ceilLog2 tMax := by
  have hc : tMax-1≠0 := by omega
  simp [ceilLog2,registerWidth,hc]

theorem manuscript_eq15_ceil_log_exact_range (tMax value : Nat) (h : 2≤tMax) :
    (∃ s : Assignment ((ceilLog2 tMax-1)+1),
      manuscriptEq15 (ceilLog2 tMax-1) tMax s=value) ↔ 1≤value ∧ value≤tMax := by
  obtain ⟨hl,hu⟩ := manuscript_eq15_ceil_log_brackets tMax h
  exact manuscript_eq15_exact_range _ _ _ hl hu

theorem manuscript_positive_register_width_least (tMax width : Nat)
    (h : tMax≤2^width) : ceilLog2 tMax≤width := ceilLog2_least tMax width h

theorem manuscript_eq17_disjunction_iff_exists_true (arity : Nat) (x : Assignment arity) :
    disjunction arity x=true ↔ ∃ i : Fin arity, x i=true := by
  induction arity with
  | zero => simp [disjunction]
  | succ arity ih =>
    simp only [disjunction,Bool.or_eq_true,Fin.exists_fin_succ]
    rw [ih]

theorem manuscript_population_finset_sum (arity : Nat) (x : Assignment arity) :
    population arity x=∑ i : Fin arity,natBit (x i) := by
  rw [population_sum,List.sum_ofFn]

theorem manuscript_eq18_positive_integer_witness (arity : Nat) (x : Assignment arity) :
    disjunction arity x=true ↔
      ∃ T : Int, 1≤T ∧ T≤(arity : Int) ∧ (population arity x : Int)-T=0 := by
  rw [←population_positive_iff]
  have hb := population_bound arity x
  constructor
  · intro h
    exact ⟨(population arity x : Int),by omega,by omega,by omega⟩
  · rintro ⟨T,ht,_,hz⟩
    omega


theorem manuscript_eq14_signed_literal (width : Nat) (s : Assignment width) :
    (manuscriptEq14 width s : Int)=1+∑ i : Fin width,(2 : Int)^i.val*bit (s i) := by
  simp only [manuscriptEq14,Nat.cast_add,Nat.cast_one,Nat.cast_sum,
    Nat.cast_mul,Nat.cast_pow,Nat.cast_ofNat,natBit_cast]

theorem manuscript_eq15_signed_literal (width tMax : Nat)
    (hlo : 2^width≤tMax) (s : Bool × Assignment width) :
    (manuscriptEq15Separated width tMax s : Int)=
      1+((tMax : Int)-1-(∑ i : Fin width,(2 : Int)^i.val))*bit s.1+
        ∑ i : Fin width,(2 : Int)^i.val*bit (s.2 i) := by
  have hp := power_two_positive width
  have hm : 1≤tMax := by omega
  have hw : (∑ i : Fin width,2^i.val)≤tMax-1 := by
    rw [manuscript_binary_weight_sum]
    omega
  simp only [manuscriptEq15Separated,Nat.cast_add,Nat.cast_one,Nat.cast_sum,
    Nat.cast_mul,Nat.cast_sub hw,Nat.cast_sub hm,Nat.cast_pow,Nat.cast_ofNat,natBit_cast]

theorem manuscript_eq18_signed_finite_sum (arity : Nat) (x : Assignment arity) :
    disjunction arity x=true ↔
      ∃ T : Int, 1≤T ∧ T≤(arity : Int) ∧ (∑ i : Fin arity,bit (x i))-T=0 := by
  have hp : (population arity x : Int)=∑ i : Fin arity,bit (x i) := by
    rw [manuscript_population_finset_sum]
    simp only [Nat.cast_sum,natBit_cast]
  rw [←hp]
  exact manuscript_eq18_positive_integer_witness arity x

end CryptoQUBO
