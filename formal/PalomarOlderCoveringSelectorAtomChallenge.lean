module
public import Mathlib.Data.Finset.Image
public import Mathlib.Data.Finset.Range
public import Mathlib.Data.Finset.Card
public import Mathlib.Data.Fintype.Pi
public import Mathlib.Data.Fintype.Fin
public import Mathlib.Data.List.FinRange
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring

/-! Every positive population count has a zero diagnostic mask.
Each atom of the returned sets contains at most two population counts,
the two integer roots of the fixed-mask population polynomial. -/

@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
abbrev Assignment (n : Nat) := Fin n → Bool

-- Preserve the core instances of the separate source modules.
local notation "coreIntSum" => @List.sum Int Int.instAdd (@Zero.ofOfNat0 Int (@instOfNat (nat_lit 0)))
local notation "powTwo" =>
  @HPow.hPow Nat Nat Nat (@instHPow Nat Nat (@instPowNat Nat instNatPowNat)) 2
def bit (b : Bool) : Int := if b then 1 else 0
def sumFn (n : Nat) (f : Fin n → Int) : Int := coreIntSum (List.ofFn f)
inductive QTerm (n : Nat) where
  | constant (value : Int)
  | linear (value : Int) (i : Fin n)
  | product (value : Int) (i j : Fin n)
deriving Repr
def termEval {n : Nat} (x : Assignment n) : QTerm n → Int
  | .constant value => value
  | .linear value i => value * bit (x i)
  | .product value i j => value * bit (x i) * bit (x j)
def termsEval {n : Nat} (ts : List (QTerm n)) (x : Assignment n) : Int :=
  coreIntSum (ts.map (termEval x))
theorem sumFn_congr (n : Nat) (f g : Fin n → Int) (h : ∀ i, f i = g i) :
    sumFn n f = sumFn n g := congrArg (sumFn n) (funext h)
theorem termsEval_append {n : Nat} (a b : List (QTerm n)) (x : Assignment n) :
    termsEval (a ++ b) x = termsEval a x + termsEval b x := by
  simp [termsEval, List.sum_append]
theorem sumFn_left_mul (n : Nat) (v : Int) (f : Fin n → Int) :
    sumFn n (fun i => v * f i) = v * sumFn n f := by
  induction n with
  | zero => simp [sumFn]
  | succ n ih =>
    simp only [sumFn,List.ofFn_succ,List.sum_cons]
    have ht := ih (fun i => f i.succ)
    unfold sumFn at ht
    rw [ht,Int.mul_add]
def natBit (b : Bool) : Nat := if b then 1 else 0
def binaryValue : (width : Nat) → Assignment width → Nat
  | 0, _ => 0
  | width + 1, x => natBit (x 0) + 2 * binaryValue width (fun i => x i.succ)
theorem binaryValue_bound (width : Nat) (x : Assignment width) :
    binaryValue width x < 2 ^ width := by
  induction width with
  | zero => simp [binaryValue]
  | succ width ih =>
    have ht := ih (fun i => x i.succ)
    cases hb : x 0 <;> simp only [binaryValue, hb, natBit, Bool.false_eq_true,
      ↓reduceIte, Nat.pow_succ] <;> omega
theorem power_two_positive (width : Nat) : 0 < 2 ^ width := by
  induction width with
  | zero => decide
  | succ width ih => simp only [Nat.pow_succ]; omega
theorem log2_power_bracket (value : Nat) (hv : 0 < value) :
    2 ^ value.log2 ≤ value ∧ value < 2 ^ (value.log2 + 1) := by
  by_cases htwo : 2 ≤ value
  · have hq : 0 < value / 2 := by omega
    obtain ⟨hl, hu⟩ := log2_power_bracket (value / 2) hq
    have he : value.log2 = (value / 2).log2 + 1 := by
      rw [Nat.log2_def, ite_eq_left htwo]
    rw [he]
    simp only [Nat.pow_succ] at hu ⊢
    omega
  · have h1 : value = 1 := by omega
    subst value
    decide
decreasing_by exact Nat.log2_terminates _ htwo

def doublingWeights : Nat → Nat → List Nat
  | 0,_ => []
  | m+1,w => w :: doublingWeights m (2*w)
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
theorem corrected_covering_capacity_after_carry (m w c : Nat)
    (hc : c ≤ w*(2^(m+1)-1)) :
    c-w ≤ (2*w)*(2^m-1) := by
  have hpos := power_two_positive m
  simp only [Nat.pow_succ] at hc
  rw [Nat.mul_sub] at hc ⊢
  simp only [Nat.mul_one,Nat.mul_assoc,Nat.mul_left_comm,Nat.mul_comm] at hc ⊢
  omega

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
def olderComputedCoveringWeights (n : Nat) : List Nat :=
  correctedCoveringWeights (n-1).log2 1 (n-1-2^(n-1).log2)

def OlderCoveringSourceState := List Nat × Nat × Nat
def olderCoveringSourceStep (s : OlderCoveringSourceState) : OlderCoveringSourceState :=
  if s.2.2 = 0 then s else
    let w := s.1.getD s.2.1 0
    if w < s.2.2 then
      (s.1.set s.2.1 (2*w), s.2.1-1, s.2.2-w)
    else
      (s.1.set s.2.1 (w+s.2.2), s.2.1, 0)
def olderCoveringSourceRun : Nat → OlderCoveringSourceState → OlderCoveringSourceState
  | 0,s => s
  | fuel+1,s =>
    if s.2.2 = 0 then s else olderCoveringSourceRun fuel (olderCoveringSourceStep s)
def olderCoveringSourceInitial (n : Nat) : OlderCoveringSourceState :=
  (((List.range (n-1).log2).reverse.map (fun i => powTwo i)),
    (n-1).log2-1, n-1-powTwo (n-1).log2)
def olderCoveringSourceWeights (n : Nat) : List Nat :=
  (olderCoveringSourceRun (n-1).log2 (olderCoveringSourceInitial n)).1
theorem older_covering_doubling_power_range (m w : Nat) :
    doublingWeights m w = (List.range m).map (fun i => w*2^i) := by
  induction m generalizing w with
  | zero => rfl
  | succ m ih =>
    simp only [doublingWeights, ih, List.range_succ_eq_map, List.map_cons,
      List.map_map, Nat.pow_zero, Nat.mul_one]
    congr 1
    apply List.map_congr_left
    intro i _
    simp [Nat.pow_succ, Nat.mul_assoc, Nat.mul_comm]
theorem older_covering_source_run_stopped (fuel : Nat) (s : OlderCoveringSourceState)
    (hs : s.2.2 = 0) : olderCoveringSourceRun fuel s = s := by
  cases fuel <;> simp [olderCoveringSourceRun, hs]
theorem covering_source_run_weights (m w c : Nat) (tail : List Nat)
    (hw : 0 < w) (hc : c ≤ w*(2^m-1)) :
    (olderCoveringSourceRun m ((doublingWeights m w).reverse ++ tail, m-1, c)).1 =
      (correctedCoveringWeights m w c).reverse ++ tail := by
  induction m generalizing w c tail with
  | zero => rfl
  | succ m ih =>
    let xs := (doublingWeights m (2*w)).reverse
    let state : OlderCoveringSourceState := (xs ++ w::tail, m, c)
    have entry : ((doublingWeights (m+1) w).reverse ++ tail, m+1-1, c) = state := by
      simp [state,xs,doublingWeights,List.append_assoc]
    rw [entry]
    by_cases done : c = 0
    · subst c
      simp [olderCoveringSourceRun,state,xs,correctedCoveringWeights,List.append_assoc]
    · have len : xs.length = m := by simp [xs,doubling_weights_length]
      by_cases last : c ≤ w
      · let next : OlderCoveringSourceState := (xs ++ (w+c)::tail,m,0)
        have step : olderCoveringSourceStep state = next := by
          simp [olderCoveringSourceStep,state,next,done,show ¬ w < c by omega,← len]
          rfl
        have run : olderCoveringSourceRun (m+1) state = next := by
          change (if c = 0 then state else olderCoveringSourceRun m (olderCoveringSourceStep state)) = next
          rw [ite_eq_right done,step,older_covering_source_run_stopped m next rfl]
        simp [run,next,xs,correctedCoveringWeights,last,List.append_assoc]
      · let next : OlderCoveringSourceState := (xs ++ (2*w)::tail,m-1,c-w)
        have step : olderCoveringSourceStep state = next := by
          simp [olderCoveringSourceStep,state,next,done,show w < c by omega,← len]
          rfl
        have run : olderCoveringSourceRun (m+1) state = olderCoveringSourceRun m next := by
          change (if c = 0 then state else olderCoveringSourceRun m (olderCoveringSourceStep state)) = _
          rw [ite_eq_right done,step]
        simpa [run,next,xs,correctedCoveringWeights,last,List.append_assoc] using
          ih (2*w) (c-w) ((2*w)::tail) (by omega) (corrected_covering_capacity_after_carry _ _ _ hc)
theorem older_covering_source_initial_reverse (n : Nat) :
    olderCoveringSourceInitial n =
      ((doublingWeights (n-1).log2 1).reverse, (n-1).log2-1, n-1-2^(n-1).log2) := by
  simp [olderCoveringSourceInitial, older_covering_doubling_power_range, List.map_reverse]
  rfl
theorem covering_source_weights_reverse (n : Nat) (hn : 3 ≤ n) :
    olderCoveringSourceWeights n = (olderComputedCoveringWeights n).reverse := by
  obtain ⟨_,hu⟩ := log2_power_bracket (n-1) (by omega)
  have cap : n-1-2^(n-1).log2 ≤ 1*(2^(n-1).log2-1) := by
    simp only [Nat.pow_succ] at hu
    omega
  simpa [olderCoveringSourceWeights,older_covering_source_initial_reverse,
    olderComputedCoveringWeights] using
    covering_source_run_weights (n-1).log2 1 (n-1-2^(n-1).log2) [] (by omega) cap
theorem older_covering_source_coverage (n v : Nat) (hn : 3 ≤ n) (hv : v ≤ n-1) :
    ∃ t, CoveringSelection (olderCoveringSourceWeights n) t ∧ (v=t ∨ v=t+1) := by
  obtain ⟨t, ht, he⟩ := older_corrected_covering_selection n v hn hv
  refine ⟨t, ?_, he⟩
  rw [covering_source_weights_reverse n hn]
  exact (covering_selection_permutation _ _ (List.reverse_perm _) t).mpr ht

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
theorem integer_choose_two_twice (p : Int) : 2*(p*(p-1)/2) = p*(p-1) := by
  have he := integer_adjacent_coefficient_even p 1
  simpa using he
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
def adjacentPenalty (population target : Int) : Int :=
  (population - target) * (population - target - 1)
theorem adjacentPenalty_zero_iff (p t : Int) :
    adjacentPenalty p t = 0 ↔ p = t ∨ p = t + 1 := by
  simp only [adjacentPenalty, Int.mul_eq_zero]
  omega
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
    cases hb : s 0 <;> simp [selectedWeightValue,natBit,bit,hb]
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
        cases s 0 <;> simp [natBit]
        omega
      rw [hquot]
      exact congrFun (ih (fun j => s j.succ)) k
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
theorem older_covering_source_get_current (xs tail : List Nat) (w : Nat) :
    (xs ++ w::tail).getD xs.length 0 = w := by
  simp

def coveringNextCounts : Nat → Int → List Nat → List Int
  | _,_,[] => []
  | previous,p,next::rest =>
    let q := p - (max 1 (next-previous) : Nat)
    q :: coveringNextCounts next q rest
def coveringUpperCounts (n : Int) : List Nat → List Int
  | [] => []
  | w::ws => (n-(w : Int)) :: coveringNextCounts w (n-(w : Int)) ws
def coveringPrintedCounts (n : Int) : List Nat → List Int
  | [] => []
  | w::ws => (n-2) :: coveringNextCounts w (n-2) ws
def CoveringCountRoots (n : Int) : List Nat → List Int → Prop
  | [],[] => True
  | w::ws,p::ps => (p = n-(w : Int) ∨ p = n-(w : Int)-1) ∧ CoveringCountRoots n ws ps
  | _,_ => False
theorem covering_strict_step (n p : Int) (previous next : Nat)
    (hw : previous < next)
    (hp : p = n-(previous : Int) ∨ p = n-(previous : Int)-1) :
    p-(max 1 (next-previous) : Nat) = n-(next : Int) ∨
      p-(max 1 (next-previous) : Nat) = n-(next : Int)-1 := by
  have hg : 1 ≤ next-previous := by omega
  rw [Nat.max_eq_right hg]
  rcases hp with hp | hp <;> omega
theorem covering_next_upper_step (n : Int) (previous next : Nat)
    (ws : List Nat) (hw : previous < next) :
    coveringNextCounts previous (n-(previous : Int)) (next::ws) =
      coveringUpperCounts n (next::ws) := by
  have hg : 1 ≤ next-previous := by omega
  have he : n-(previous : Int)-(max 1 (next-previous) : Nat) = n-(next : Int) := by
    rw [Nat.max_eq_right hg]
    omega
  simp only [coveringNextCounts,coveringUpperCounts,he]
theorem doubling_covering_count_roots (n p : Int) (m previous w : Nat)
    (hw : 0 < w) (hprev : previous < w)
    (hp : p = n-(previous : Int) ∨ p = n-(previous : Int)-1) :
    CoveringCountRoots n (doublingWeights m w) (coveringNextCounts previous p (doublingWeights m w)) := by
  induction m generalizing previous w p with
  | zero => trivial
  | succ m ih =>
    have hstep := covering_strict_step n p previous w hprev hp
    simp only [doublingWeights,coveringNextCounts,CoveringCountRoots]
    refine ⟨hstep,?_⟩
    exact ih _ _ _ (by omega) (by omega) hstep
theorem corrected_covering_first_positive (m w c : Nat) (hw : 0 < w) (hc : 0 < c)
    (v : Nat) (ws : List Nat) (he : correctedCoveringWeights m w c = v::ws) :
    w < v := by
  cases m with
  | zero => simp [correctedCoveringWeights] at he
  | succ m =>
    by_cases hcw : c ≤ w <;> simp [correctedCoveringWeights,hcw] at he <;> omega
theorem covering_isolated_coefficient_at_roots (n : Nat) (w p : Int)
    (hp : p = (n : Int)-w ∨ p = (n : Int)-w-1) :
    -((1-(n : Int))*p + p*(p-1)/2 + (n : Int)*((n : Int)-1)/2 + p*w) =
      w*(w-(2*(n : Int)-1))/2 := by
  have hn := integer_choose_two_twice (n : Int)
  have hpop := integer_choose_two_twice p
  have hw := integer_adjacent_coefficient_even w (n : Int)
  rcases hp with hp | hp <;> subst p <;>
    simp only [Int.two_mul,Int.mul_add,Int.sub_mul,Int.mul_sub,
      Int.one_mul,Int.mul_one] at hn hpop hw ⊢ <;>
    simp only [Int.mul_comm] at hn hpop hw ⊢ <;> omega
theorem corrected_covering_upper_count_roots (n : Int) (m w c : Nat)
    (hw : 0 < w) (hc : c ≤ w*(2^m-1)) :
    CoveringCountRoots n (correctedCoveringWeights m w c)
      (coveringUpperCounts n (correctedCoveringWeights m w c)) := by
  induction m generalizing w c with
  | zero => trivial
  | succ m ih =>
    by_cases hcw : c ≤ w
    · simp only [correctedCoveringWeights,hcw,ite_true,coveringUpperCounts,
        CoveringCountRoots]
      refine ⟨by simp,?_⟩
      by_cases heq : c = w
      · subst c
        cases m with
        | zero => trivial
        | succ m =>
          simp only [doublingWeights,coveringNextCounts,CoveringCountRoots]
          have hdelta : 2*w-(w+w) = 0 := by omega
          rw [hdelta]
          refine ⟨Or.inr (by simp only [Int.natCast_add,Int.natCast_mul]; omega),?_⟩
          apply doubling_covering_count_roots
          · omega
          · omega
          · apply Or.inr
            simp only [Int.natCast_add,Int.natCast_mul]
            omega
      · apply doubling_covering_count_roots
        · omega
        · omega
        · exact Or.inl rfl
    · have hc' := corrected_covering_capacity_after_carry m w c hc
      have ht := ih (2*w) (c-w) (by omega) hc'
      simp only [correctedCoveringWeights,hcw,ite_false,coveringUpperCounts,
        CoveringCountRoots]
      refine ⟨by simp,?_⟩
      cases hws : correctedCoveringWeights m (2*w) (c-w) with
      | nil => trivial
      | cons v vs =>
        have hv := corrected_covering_first_positive m (2*w) (c-w)
          (by omega) (by omega) v vs hws
        rw [covering_next_upper_step n (2*w) v vs hv]
        simpa only [hws] using ht
theorem corrected_covering_zero_surplus_roots (n : Int) (m : Nat) :
    CoveringCountRoots n (correctedCoveringWeights m 1 0)
      (coveringPrintedCounts n (correctedCoveringWeights m 1 0)) := by
  cases m with
  | zero => trivial
  | succ m =>
    simp only [correctedCoveringWeights,Nat.zero_le,ite_true,Nat.add_zero,
      coveringPrintedCounts,CoveringCountRoots]
    refine ⟨Or.inr (by omega),?_⟩
    exact doubling_covering_count_roots n (n-2) m 1 2 (by decide) (by decide)
      (Or.inr (by omega))
theorem corrected_covering_positive_first_two (m c : Nat) (hc : 0 < c)
    (v : Nat) (ws : List Nat) (he : correctedCoveringWeights m 1 c = v::ws) :
    v = 2 := by
  cases m with
  | zero => simp [correctedCoveringWeights] at he
  | succ m =>
    by_cases hcw : c ≤ 1
    · have hce : c = 1 := by omega
      subst c
      simp [correctedCoveringWeights] at he
      omega
    · simp [correctedCoveringWeights,hcw] at he
      omega
theorem corrected_covering_printed_count_roots (n m c : Nat)
    (hc : c ≤ 2^m-1) :
    CoveringCountRoots (n : Int) (correctedCoveringWeights m 1 c)
      (coveringPrintedCounts (n : Int) (correctedCoveringWeights m 1 c)) := by
  by_cases hz : c = 0
  · subst c
    exact corrected_covering_zero_surplus_roots (n : Int) m
  · have ht := corrected_covering_upper_count_roots (n : Int) m 1 c (by decide) (by simpa using hc)
    cases hws : correctedCoveringWeights m 1 c with
    | nil => trivial
    | cons v vs =>
      have hv := corrected_covering_positive_first_two m c (by omega) v vs hws
      subst v
      simpa [hws, coveringUpperCounts, coveringPrintedCounts] using ht
theorem older_corrected_covering_count_roots (n : Nat) (hn : 3 ≤ n) :
    CoveringCountRoots (n : Int)
      (correctedCoveringWeights (n-1).log2 1 (n-1-2^(n-1).log2))
      (coveringPrintedCounts (n : Int)
        (correctedCoveringWeights (n-1).log2 1 (n-1-2^(n-1).log2))) := by
  obtain ⟨hl,hu⟩ := log2_power_bracket (n-1) (by omega)
  apply corrected_covering_printed_count_roots
  simp only [Nat.pow_succ] at hu
  omega
def coveringComputedLinears (n : Nat) (weights : List Nat) (counts : List Int) :
    List Int :=
  List.zipWith (fun (w : Nat) (p : Int) =>
    -((1-(n : Int))*p + p*(p-1)/2 + (n : Int)*((n : Int)-1)/2 + p*(w : Int)))
    weights counts
def coveringIdealLinears (n : Nat) (weights : List Nat) : List Int :=
  weights.map (fun (w : Nat) => (w : Int)*((w : Int)-(2*(n : Int)-1))/2)
theorem covering_computed_linears_eq_ideal (n : Nat) (ws : List Nat) (ps : List Int)
    (h : CoveringCountRoots (n : Int) ws ps) :
    coveringComputedLinears n ws ps = coveringIdealLinears n ws := by
  induction ws generalizing ps with
  | nil => cases ps <;> simp_all [CoveringCountRoots,coveringComputedLinears,coveringIdealLinears]
  | cons w ws ih =>
    cases ps with
    | nil => simp [CoveringCountRoots] at h
    | cons p ps =>
      change _ :: coveringComputedLinears n ws ps = _ :: coveringIdealLinears n ws
      exact congr (congrArg List.cons
        (covering_isolated_coefficient_at_roots n (w : Int) p h.1)) (ih ps h.2)

def olderCoveringSourceCountLoop (ws : List Nat) : Nat → List Int → List Int
  | 0, acc => acc
  | fuel+1, acc => olderCoveringSourceCountLoop ws fuel
      ((acc.headD 0 - (max 1 (ws.getD fuel 0 - ws.getD (fuel+1) 0) : Nat)) :: acc)
def olderCoveringSourceCounts (n : Nat) (ws : List Nat) : List Int :=
  if ws.length = 0 then [] else
    olderCoveringSourceCountLoop ws (ws.length-1) [(n : Int)-2]
def olderCoveringSourceB (n : Nat) : List Int :=
  [1-(n : Int), 1, (n : Int)*((n : Int)-1)/2]
def olderCoveringSourceSs (n : Nat) (ws : List Nat) : List Int :=
  List.zipWith (fun (w : Nat) (p : Int) =>
    -((olderCoveringSourceB n).getD 0 0*p +
      (olderCoveringSourceB n).getD 1 0*p*(p-1)/2 +
      (olderCoveringSourceB n).getD 2 0 + p*(w : Int)))
    ws (olderCoveringSourceCounts n ws)
def olderCoveringSourcePairs (m : Nat) : List (Fin m × Fin m) :=
  (List.finRange m).flatMap (fun j =>
    ((List.finRange m).filter (fun k => j.val < k.val)).map (fun k => (j,k)))
def olderCoveringSourceSm (ws : List Nat) : List Int :=
  (olderCoveringSourcePairs ws.length).map
    (fun ij => (ws.get ij.1 : Int)*(ws.get ij.2 : Int))
def olderCoveringSourcePairTerms (m : Nat) (coeffs : List Int) : List (QTerm m) :=
  List.zipWith (fun (ij : Fin m × Fin m) (c : Int) => QTerm.product c ij.1 ij.2)
    (olderCoveringSourcePairs m) coeffs
def olderCoveringSourceLinearTerms (m : Nat) (coeffs : List Int) : List (QTerm m) :=
  List.ofFn (fun i => QTerm.linear (coeffs.getD i.val 0) i)
def olderCoveringSourceAux (n : Nat) (ws : List Nat) : List (QTerm ws.length) :=
  olderCoveringSourceLinearTerms ws.length (olderCoveringSourceSs n ws) ++
    olderCoveringSourcePairTerms ws.length (olderCoveringSourceSm ws)
def olderCoveringSourceDiagnostic (n p j : Nat) : Int :=
  let ws := olderCoveringSourceWeights n
  let s := coveringSourceBits ws.length j;
  -((olderCoveringSourceB n).getD 0 0*(p : Int) +
    (olderCoveringSourceB n).getD 1 0*(p : Int)*((p : Int)-1)/2 +
    (olderCoveringSourceB n).getD 2 0 +
    (p : Int)*weightedSum ws.length (fun i => (ws.get i : Int)) s +
    termsEval (olderCoveringSourceAux n ws) s)
def olderCoveringSourceSet (n : Nat) (choose : Fin n → Nat)
    (k : Fin (olderCoveringSourceWeights n).length) : Finset Nat :=
  ((Finset.univ : Finset (Fin n)).filter
    (fun i => (choose i &&& powTwo k.val) ≠ 0)).image (fun i => i.val+1)
def OlderCoveringSourceSelector (n : Nat) (choose : Fin n → Nat) : Prop :=
  ∀ i, choose i < powTwo (olderCoveringSourceWeights n).length ∧
    olderCoveringSourceDiagnostic n (i.val+1) (choose i) = 0
def olderCoveringSourceAssignment (n : Nat) (choose : Fin n → Nat)
    (p : Nat) : Assignment (olderCoveringSourceWeights n).length :=
  fun k => decide (p ∈ olderCoveringSourceSet n choose k)
theorem older_covering_source_count_loop_model (pending : List Nat)
    (previous : Nat) (saved : List Nat) (p : Int) (tail : List Int) :
    olderCoveringSourceCountLoop (pending.reverse ++ previous::saved)
      pending.length (p::tail) =
      (coveringNextCounts previous p pending).reverse ++ p::tail := by
  induction pending generalizing previous saved p tail with
  | nil => rfl
  | cons w ws ih =>
    simp only [List.reverse_cons, List.append_assoc, List.singleton_append,
      List.length_cons, olderCoveringSourceCountLoop, List.headD_cons,
      coveringNextCounts, List.reverse_cons]
    have h0 := older_covering_source_get_current ws.reverse (previous::saved) w
    have h1 : (ws.reverse ++ w::previous::saved).getD (ws.length+1) 0 = previous := by
      simp
    simp only [List.length_reverse] at h0
    rw [h0, h1, ih]
theorem older_covering_source_counts_reverse (n : Nat) (ws : List Nat) :
    olderCoveringSourceCounts n ws.reverse = (coveringPrintedCounts (n : Int) ws).reverse := by
  cases ws with
  | nil => simp [olderCoveringSourceCounts, coveringPrintedCounts]
  | cons w ws =>
    simpa [olderCoveringSourceCounts, coveringPrintedCounts] using
      older_covering_source_count_loop_model ws w [] ((n : Int)-2) []
theorem covering_count_roots_append (n : Int) (ws vs : List Nat) (ps qs : List Int)
    (h : CoveringCountRoots n ws ps) (k : CoveringCountRoots n vs qs) :
    CoveringCountRoots n (ws++vs) (ps++qs) := by
  induction ws generalizing ps with
  | nil => cases ps <;> simp_all [CoveringCountRoots]
  | cons w ws ih =>
    cases ps with
    | nil => simp [CoveringCountRoots] at h
    | cons p ps => exact ⟨h.1, ih ps h.2⟩
theorem covering_count_roots_reverse (n : Int) (ws : List Nat) (ps : List Int)
    (h : CoveringCountRoots n ws ps) : CoveringCountRoots n ws.reverse ps.reverse := by
  induction ws generalizing ps with
  | nil => cases ps <;> simp_all [CoveringCountRoots]
  | cons w ws ih =>
    cases ps with
    | nil => simp [CoveringCountRoots] at h
    | cons p ps =>
      simp only [List.reverse_cons]
      exact covering_count_roots_append n _ _ _ _ (ih ps h.2) ⟨h.1, trivial⟩
theorem older_covering_source_count_roots (n : Nat) (hn : 3 ≤ n) :
    CoveringCountRoots (n : Int) (olderCoveringSourceWeights n)
      (olderCoveringSourceCounts n (olderCoveringSourceWeights n)) := by
  rw [covering_source_weights_reverse n hn,
    older_covering_source_counts_reverse]
  exact covering_count_roots_reverse _ _ _ (older_corrected_covering_count_roots n hn)
theorem older_covering_source_ss_contract (n : Nat) (hn : 3 ≤ n) :
    olderCoveringSourceSs n (olderCoveringSourceWeights n) =
      coveringIdealLinears n (olderCoveringSourceWeights n) := by
  simpa [olderCoveringSourceSs, olderCoveringSourceB, coveringComputedLinears] using
    covering_computed_linears_eq_ideal n _ _ (older_covering_source_count_roots n hn)
theorem older_covering_source_pairs_eval (m : Nat) (w : Fin m → Int) (s : Assignment m) :
    termsEval (olderCoveringSourcePairTerms m
      ((olderCoveringSourcePairs m).map (fun ij => w ij.1*w ij.2))) s =
      weightedPairs m w s := by
  simp only [olderCoveringSourcePairTerms, List.zipWith_map_right,
    List.zipWith_self, termsEval, List.map_map, Function.comp_def, termEval]
  have hfilter : ∀ (i : Fin m) (xs : List (Fin m)),
      ((xs.filter (fun j => i.val < j.val)).map
        (fun j => (w i*w j)*bit (s i)*bit (s j))).sum =
      (xs.map (fun j => if i.val < j.val then w i*w j*bit (s i)*bit (s j) else 0)).sum := by
    intro i xs
    induction xs with
    | nil => rfl
    | cons x xs ih => by_cases h : i.val < x.val <;> simp [h, ih, -Fin.val_fin_lt]
  have hflat : ∀ xs : List (Fin m),
      ((xs.flatMap (fun i => ((List.finRange m).filter
        (fun j => i.val < j.val)).map (fun j => (i,j)))).map
        (fun ij => w ij.1*w ij.2*bit (s ij.1)*bit (s ij.2))).sum =
      (xs.map (fun i => sumFn m (fun j =>
        if i.val < j.val then w i*w j*bit (s i)*bit (s j) else 0))).sum := by
    intro xs
    induction xs with
    | nil => rfl
    | cons i xs ih =>
      simp only [List.flatMap_cons, List.map_append, List.sum_append,
        List.map_cons, List.sum_cons, List.map_map, Function.comp_def]
      rw [hfilter, ih]
      simp only [List.finRange, List.map_ofFn, Function.comp_def, sumFn]
  simpa only [olderCoveringSourcePairs, weightedPairs, sumFn, List.finRange,
    List.map_ofFn, Function.comp_def] using hflat (List.finRange m)
theorem older_covering_source_linear_eval (m : Nat) (coeffs : List Int) (s : Assignment m) :
    termsEval (olderCoveringSourceLinearTerms m coeffs) s =
      sumFn m (fun i => coeffs.getD i.val 0*bit (s i)) := by
  simp [olderCoveringSourceLinearTerms, termsEval, sumFn, List.map_ofFn, Function.comp_def, termEval]

theorem covering_source_auxiliary_twice (n : Nat) (hn : 3 ≤ n)
    (s : Assignment (olderCoveringSourceWeights n).length) :
    let ws := olderCoveringSourceWeights n
    let w := fun i : Fin ws.length => (ws.get i : Int)
    2*termsEval (olderCoveringSourceAux n ws) s =
      weightedSum ws.length w s * weightedSum ws.length w s -
        (2*(n : Int)-1)*weightedSum ws.length w s := by
  let ws := olderCoveringSourceWeights n
  let w := fun i : Fin ws.length => (ws.get i : Int)
  change 2*termsEval (olderCoveringSourceAux n ws) s =
    weightedSum ws.length w s * weightedSum ws.length w s -
      (2*(n : Int)-1)*weightedSum ws.length w s
  have hlinear : olderCoveringSourceSs n ws = coveringIdealLinears n ws :=
    older_covering_source_ss_contract n hn
  rw [olderCoveringSourceAux, termsEval_append, older_covering_source_linear_eval, hlinear]
  unfold olderCoveringSourceSm
  rw [older_covering_source_pairs_eval _ w]
  have hcoeff :
      sumFn ws.length (fun i => (coveringIdealLinears n ws).getD i.val 0 * bit (s i)) =
      sumFn ws.length (fun i => (w i*(w i-(2*(n : Int)-1))/2)*bit (s i)) := by
    apply sumFn_congr
    intro i
    simp [coveringIdealLinears,w,i.isLt]
  rw [hcoeff, Int.mul_add, older_auxiliary_linear_twice, weighted_pairs_twice]
  omega

theorem covering_source_diagnostic_twice (n p j : Nat) (hn : 3 ≤ n) :
    let ws := olderCoveringSourceWeights n
    let t := weightedSum ws.length (fun i => (ws.get i : Int)) (coveringSourceBits ws.length j)
    (-2 : Int) * olderCoveringSourceDiagnostic n p j =
      adjacentPenalty (p : Int) ((n : Int)-1-t) := by
  have hl := covering_source_auxiliary_twice n hn
    (coveringSourceBits (olderCoveringSourceWeights n).length j)
  have hp := integer_choose_two_twice (p : Int)
  have hb := integer_choose_two_twice (n : Int)
  simp only [olderCoveringSourceDiagnostic, olderCoveringSourceB, List.getD_cons_zero,
    List.getD_cons_succ, Int.one_mul, adjacentPenalty]
  rw [Int.mul_neg, Int.neg_mul, Int.neg_neg]
  simp only [Int.two_mul,Int.add_mul,Int.mul_add,Int.sub_mul,Int.mul_sub,
    Int.mul_one,Int.one_mul] at hl hp hb ⊢
  simp only [Int.mul_comm] at hl hp hb ⊢
  omega

theorem covering_source_row_has_mask (n p : Nat) (hn : 3 ≤ n) (hp : 0 < p) (hpn : p ≤ n) :
    ∃ j, j < 2^(olderCoveringSourceWeights n).length ∧ olderCoveringSourceDiagnostic n p j = 0 := by
  let ws := olderCoveringSourceWeights n
  obtain ⟨t,ht,he⟩ := older_covering_source_coverage n (n-p) hn (by omega)
  obtain ⟨s,hs⟩ := (covering_selection_assignment ws t).mp ht
  have hw : weightedSum ws.length (fun i => (ws.get i : Int)) s = (t : Int) := by
    rw [list_weighted_sum_eq_selected, hs]
  let j := binaryValue ws.length s
  have hd := covering_source_diagnostic_twice n p j hn
  change -2 * olderCoveringSourceDiagnostic n p j =
    adjacentPenalty (p : Int) ((n : Int)-1 -
      weightedSum ws.length (fun i => (ws.get i : Int)) (coveringSourceBits ws.length j)) at hd
  have mask : coveringSourceBits ws.length j = s := covering_source_bits_binary_value _ _
  have zero : adjacentPenalty (p : Int) ((n : Int)-1-(t : Int)) = 0 := by
    apply (adjacentPenalty_zero_iff _ _).mpr
    rcases he with he | he
    · exact Or.inr (by omega)
    · exact Or.inl (by omega)
  rw [mask, hw, zero] at hd
  exact ⟨j, binaryValue_bound _ s, by omega⟩

theorem older_covering_source_selector_exists (n : Nat) (hn : 3 ≤ n) :
    ∃ choose : Fin n → Nat, OlderCoveringSourceSelector n choose := by
  have rows (i : Fin n) := covering_source_row_has_mask n (i.val+1) hn (by omega)
    (by have hi := i.isLt; omega)
  classical
  exact ⟨fun i => Classical.choose (rows i), fun i => Classical.choose_spec (rows i)⟩
theorem older_covering_source_assignment_at (n : Nat)
    (choose : Fin n → Nat) (i : Fin n) :
    olderCoveringSourceAssignment n choose (i.val+1) =
      coveringSourceBits (olderCoveringSourceWeights n).length (choose i) := by
  funext k
  change decide ((i.val+1) ∈ olderCoveringSourceSet n choose k) =
    Nat.testBit (choose i) k.val
  have h : (i.val+1) ∈ olderCoveringSourceSet n choose k ↔
      Nat.testBit (choose i) k.val = true := by
    simp only [olderCoveringSourceSet, Finset.mem_image, Finset.mem_filter,
      Finset.mem_univ, true_and]
    constructor
    · rintro ⟨a,ha,he⟩
      have hai : a = i := Fin.ext (by omega)
      subst a
      exact (covering_source_bitmask_iff _ _).mp ha
    · intro hbit
      exact ⟨i,(covering_source_bitmask_iff _ _).mpr hbit,rfl⟩
  cases hb : Nat.testBit (choose i) k.val <;> simp_all

def olderCoveringSourceCountDomain (n : Nat) : Finset Nat :=
  (Finset.range (n+1)).erase 0
def olderCoveringSourceAtom (n : Nat) (choose : Fin n → Nat)
    (s : Assignment (olderCoveringSourceWeights n).length) : Finset Nat :=
  (olderCoveringSourceCountDomain n).filter
    (fun p => olderCoveringSourceAssignment n choose p = s)
theorem older_covering_source_count_domain_mem (n p : Nat) :
    p ∈ olderCoveringSourceCountDomain n ↔ 1 ≤ p ∧ p ≤ n := by
  simp only [olderCoveringSourceCountDomain, Finset.mem_erase, Finset.mem_range]
  omega
theorem older_covering_source_atom_mem (n : Nat) (choose : Fin n → Nat)
    (s : Assignment (olderCoveringSourceWeights n).length) (p : Nat) :
    p ∈ olderCoveringSourceAtom n choose s ↔
      (1 ≤ p ∧ p ≤ n) ∧ olderCoveringSourceAssignment n choose p = s := by
  simp [olderCoveringSourceAtom, older_covering_source_count_domain_mem]
theorem older_covering_source_atom_two_roots (n : Nat) (hn : 3 ≤ n)
    (choose : Fin n → Nat) (hc : OlderCoveringSourceSelector n choose)
    (s : Assignment (olderCoveringSourceWeights n).length) (p : Nat)
    (hp : p ∈ olderCoveringSourceAtom n choose s) :
    (p : Int) = (n : Int)-1-weightedSum (olderCoveringSourceWeights n).length
        (fun k => ((olderCoveringSourceWeights n).get k : Int)) s ∨
      (p : Int) = (n : Int)-weightedSum (olderCoveringSourceWeights n).length
        (fun k => ((olderCoveringSourceWeights n).get k : Int)) s := by
  obtain ⟨hb,he⟩ := (older_covering_source_atom_mem n choose s p).mp hp
  let i : Fin n := ⟨p-1, by omega⟩
  have hi : i.val+1 = p := by dsimp [i]; omega
  have hz := (hc i).2
  have hd := covering_source_diagnostic_twice n (i.val+1) (choose i) hn
  simp only [hz,Int.mul_zero] at hd
  rw [← older_covering_source_assignment_at n choose i, hi, he] at hd
  rcases (adjacentPenalty_zero_iff _ _).mp hd.symm with h|h
  · exact Or.inl h
  · exact Or.inr (by omega)

theorem older_covering_source_atom_card_le_two (n : Nat) (hn : 3 ≤ n)
    (choose : Fin n → Nat) (hc : OlderCoveringSourceSelector n choose)
    (s : Assignment (olderCoveringSourceWeights n).length) :
    (olderCoveringSourceAtom n choose s).card ≤ 2 := by
  let r : Int := (n : Int)-1-weightedSum (olderCoveringSourceWeights n).length
    (fun k => ((olderCoveringSourceWeights n).get k : Int)) s
  have hsub : olderCoveringSourceAtom n choose s ⊆ {r.toNat, (r+1).toNat} := by
    intro p hp
    rcases older_covering_source_atom_two_roots n hn choose hc s p hp with h|h
    · have he : p = r.toNat := by
        have hi := congrArg Int.toNat h
        simpa [r] using hi
      simp [he]
    · have he : (p : Int) = r+1 := by
        calc
          (p : Int) = (n : Int)-weightedSum (olderCoveringSourceWeights n).length
            (fun k => ((olderCoveringSourceWeights n).get k : Int)) s := h
          _ = r+1 := by dsimp only [r]; omega
      have ht : p = (r+1).toNat := by
        have hi := congrArg Int.toNat he
        simpa using hi
      simp [ht]
  exact (Finset.card_le_card hsub).trans Finset.card_le_two

end CryptoQUBO
