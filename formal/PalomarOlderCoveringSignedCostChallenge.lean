module
public import Mathlib.Algebra.BigOperators.Fin
public import Mathlib.Algebra.BigOperators.Ring.List
public import Mathlib.Data.Fintype.BigOperators
public import Mathlib.Data.Finset.Image
public import Mathlib.Data.List.Forall2
public import Mathlib.Tactic.Abel
public import Mathlib.Data.Finset.Range
public import Mathlib.Data.Fintype.Fin
public import Mathlib.Data.List.FinRange
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring
/-! The finite covering construction realizes unit cost for any signed disjunction.
The source coefficient lists and compiled QUBO are retained in the statement. -/
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
abbrev Assignment (n : Nat) := Fin n → Bool
local notation "coreIntSum" =>
  @List.sum Int Int.instAdd (@Zero.ofOfNat0 Int (@instOfNat (nat_lit 0)))
local notation "powTwo" =>
  @HPow.hPow Nat Nat Nat (@instHPow Nat Nat (@instPowNat Nat instNatPowNat)) 2
def bit (b : Bool) : Int := if b then 1 else 0
structure Quadratic (n : Nat) where
  constant : Int
  linear : Fin n → Int
  pair : Fin n → Fin n → Int
def Quadratic.eval {n : Nat} (q : Quadratic n) (x : Assignment n) : Int :=
  q.constant + coreIntSum (List.ofFn fun i => q.linear i * bit (x i)) +
    coreIntSum (List.ofFn fun i => coreIntSum (List.ofFn fun j =>
      if i.val < j.val then q.pair i j * bit (x i) * bit (x j) else 0))
def quadZero (n : Nat) : Quadratic n := ⟨0, fun _ => 0, fun _ _ => 0⟩
def quadAdd {n : Nat} (a b : Quadratic n) : Quadratic n :=
  ⟨a.constant + b.constant, fun i => a.linear i + b.linear i,
    fun i j => a.pair i j + b.pair i j⟩
def quadConstant (n : Nat) (value : Int) : Quadratic n :=
  ⟨value, fun _ => 0, fun _ _ => 0⟩
def quadLinear {n : Nat} (value : Int) (i : Fin n) : Quadratic n :=
  ⟨0, fun j => if j = i then value else 0, fun _ _ => 0⟩
def quadPair {n : Nat} (value : Int) (i j : Fin n) : Quadratic n :=
  ⟨0, fun _ => 0, fun u v => if u = i ∧ v = j then value else 0⟩
structure RealizesCost {X A : Type} (energy : X → A → Int) (cost : X → Int) : Prop where
  lower_bound : ∀ x a, cost x ≤ energy x a
  attained : ∀ x, ∃ a, energy x a = cost x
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
def sumFn (n : Nat) (f : Fin n → Int) : Int := coreIntSum (List.ofFn f)
def termCompile {n : Nat} : QTerm n → Quadratic n
  | .constant value => quadConstant n value
  | .linear value i => quadLinear value i
  | .product value i j =>
    if i = j then quadLinear value i
    else if i.val < j.val then quadPair value i j else quadPair value j i
def termsCompile {n : Nat} : List (QTerm n) → Quadratic n
  | [] => quadZero n
  | t :: ts => quadAdd (termCompile t) (termsCompile ts)
private theorem ofFn_sum {n : Nat} (f : Fin n → Int) :
    coreIntSum (List.ofFn f) = ∑ i, f i := by
  induction n with
  | zero => simp
  | succ n ih => rw [List.ofFn_succ, List.sum_cons, Fin.sum_univ_succ, ih]
private theorem sumFn_fintype {n : Nat} (f : Fin n → Int) : sumFn n f = ∑ i, f i :=
  ofFn_sum f
theorem sumFn_add (n : Nat) (f g : Fin n → Int) :
    sumFn n (fun i => f i + g i) = sumFn n f + sumFn n g := by
  simp only [sumFn_fintype, Finset.sum_add_distrib]
theorem quadZero_eval (n : Nat) (x : Assignment n) : (quadZero n).eval x = 0 := by
  simp [quadZero, Quadratic.eval]
theorem quadAdd_eval {n : Nat} (a b : Quadratic n) (x : Assignment n) :
    (quadAdd a b).eval x = a.eval x + b.eval x := by
  have splitPair (i j : Fin n) : (if i.val < j.val then
      (a.pair i j + b.pair i j) * bit (x i) * bit (x j) else 0) =
    (if i.val < j.val then a.pair i j * bit (x i) * bit (x j) else 0) +
    (if i.val < j.val then b.pair i j * bit (x i) * bit (x j) else 0) := by
    split <;> simp [*, add_mul]
  simp only [quadAdd, Quadratic.eval, ofFn_sum, splitPair]
  simp only [add_mul, Finset.sum_add_distrib]
  abel
theorem bit_idempotent (b : Bool) : bit b * bit b = bit b := by cases b <;> decide
theorem quadConstant_eval (n : Nat) (value : Int) (x : Assignment n) :
    (quadConstant n value).eval x = value := by
  simp [quadConstant, Quadratic.eval]
theorem quadLinear_eval {n : Nat} (value : Int) (i : Fin n) (x : Assignment n) :
    (quadLinear value i).eval x = value * bit (x i) := by
  have localize (j : Fin n) :
      (if j = i then value else 0) * bit (x j) = if j = i then value * bit (x i) else 0 := by
    split <;> simp_all
  simp [Quadratic.eval, quadLinear, ofFn_sum, localize]
theorem quadPair_eval {n : Nat} (value : Int) (i j : Fin n) (hij : i.val < j.val)
    (x : Assignment n) : (quadPair value i j).eval x = value * bit (x i) * bit (x j) := by
  have localize (u v : Fin n) :
      (if u.val < v.val then (if u = i ∧ v = j then value else 0) *
        bit (x u) * bit (x v) else 0) =
      (if u = i then (if v = j then value * bit (x i) * bit (x j) else 0) else 0) := by
    by_cases hu : u = i <;> by_cases hv : v = j <;> simp [hu, hv, hij]
  have collapse (u : Fin n) :
      (∑ v : Fin n, if u = i then (if v = j then value * bit (x i) * bit (x j) else 0) else 0) =
      if u = i then value * bit (x i) * bit (x j) else 0 := by
    by_cases hu : u = i <;> simp [hu]
  simp only [Quadratic.eval, quadPair, zero_mul, ofFn_sum, localize, collapse]
  simp
theorem termCompile_correct {n : Nat} (t : QTerm n) (x : Assignment n) : (termCompile t).eval x = termEval x t := by
  cases t with
  | constant value => exact quadConstant_eval n value x
  | linear value i => exact quadLinear_eval value i x
  | product value i j =>
    by_cases he : i = j
    · subst j
      simp [termCompile, quadLinear_eval, termEval, Int.mul_assoc, bit_idempotent]
    · by_cases ho : i.val < j.val
      · simp [termCompile, he, ho, quadPair_eval, termEval]
      · have hne : i.val ≠ j.val := fun h => he (Fin.ext h)
        have hr : j.val < i.val := by omega
        simp [termCompile, he, ho, quadPair_eval, hr, termEval,
          Int.mul_comm, Int.mul_left_comm]
theorem termsCompile_correct {n : Nat} (ts : List (QTerm n)) (x : Assignment n) : (termsCompile ts).eval x = termsEval ts x := by
  induction ts with
  | nil => simp [termsCompile, termsEval, quadZero_eval]
  | cons t ts ih =>
    simp [termsCompile, termsEval, quadAdd_eval, termCompile_correct, ih]
def inputIndex (arity aux : Nat) (i : Fin arity) : Fin (arity + aux) :=
  ⟨i.val, by omega⟩
def auxIndex (arity aux : Nat) (i : Fin aux) : Fin (arity + aux) :=
  ⟨arity + i.val, by omega⟩
def joinAssignment {arity aux : Nat} (x : Assignment arity) (s : Assignment aux) : Assignment (arity + aux) := fun i =>
  if h : i.val < arity then x ⟨i.val, h⟩ else
    s ⟨i.val - arity, by have hi := i.isLt; omega⟩
theorem joinAssignment_input {arity aux : Nat} (x : Assignment arity) (s : Assignment aux) (i : Fin arity) : joinAssignment x s (inputIndex arity aux i) = x i := by
  simp [joinAssignment, inputIndex, i.isLt]
theorem joinAssignment_aux {arity aux : Nat} (x : Assignment arity) (s : Assignment aux)
    (i : Fin aux) : joinAssignment x s (auxIndex arity aux i) = s i := by
  have h : ¬ arity + i.val < arity := by omega
  simp [joinAssignment, auxIndex, h]
set_option bootstrap.genMatcherCode false in
def reindexTerm {n m : Nat} (index : Fin n → Fin m) : QTerm n → QTerm m
  | .constant v => .constant v
  | .linear v i => .linear v (index i)
  | .product v i j => .product v (index i) (index j)
def reindexTerms {n m : Nat} (index : Fin n → Fin m) (ts : List (QTerm n)) : List (QTerm m) :=
  ts.map (reindexTerm index)
theorem reindex_term_eval {n m : Nat} (index : Fin n → Fin m)
    (t : QTerm n) (x : Assignment m) :
    termEval x (reindexTerm index t) = termEval (fun i => x (index i)) t := by
  cases t <;> rfl
theorem reindex_terms_eval {n m : Nat} (index : Fin n → Fin m)
    (ts : List (QTerm n)) (x : Assignment m) :
    termsEval (reindexTerms index ts) x = termsEval ts (fun i => x (index i)) := by
  simp only [termsEval, reindexTerms, List.map_map, Function.comp_def, reindex_term_eval]
theorem sumFn_congr (n : Nat) (f g : Fin n → Int) (h : ∀ i, f i = g i) :
    sumFn n f = sumFn n g := congrArg (sumFn n) (funext h)
theorem termsEval_append {n : Nat} (a b : List (QTerm n)) (x : Assignment n) :
    termsEval (a ++ b) x = termsEval a x + termsEval b x := by
  simp [termsEval, List.sum_append]
theorem sumFn_left_mul (n : Nat) (v : Int) (f : Fin n → Int) :
    sumFn n (fun i => v * f i) = v * sumFn n f := by
  simp only [sumFn_fintype, Finset.mul_sum]
def natBit (b : Bool) : Nat := if b then 1 else 0
inductive LTerm (n : Nat) where
  | constant (value : Int)
  | linear (value : Int) (i : Fin n)
deriving Repr
abbrev Affine (n : Nat) := List (LTerm n)
def linearTermEval {n : Nat} (x : Assignment n) : LTerm n → Int
  | .constant value => value
  | .linear value i => value * bit (x i)
def affineEval {n : Nat} (a : Affine n) (x : Assignment n) : Int :=
  coreIntSum (a.map (linearTermEval x))
theorem affineEval_append {n : Nat} (a b : Affine n) (x : Assignment n) :
    affineEval (a ++ b) x = affineEval a x + affineEval b x := by
  simp [affineEval, List.sum_append]
def multiplyLinearTerms {n : Nat} : LTerm n → LTerm n → QTerm n
  | .constant a, .constant b => .constant (a * b)
  | .constant a, .linear b j => .linear (a * b) j
  | .linear a i, .constant b => .linear (a * b) i
  | .linear a i, .linear b j => .product (a * b) i j
theorem multiplyLinearTerms_correct {n : Nat} (a b : LTerm n) (x : Assignment n) :
    termEval x (multiplyLinearTerms a b) = linearTermEval x a * linearTermEval x b := by
  cases a <;> cases b <;>
    simp [multiplyLinearTerms, termEval, linearTermEval,
      Int.mul_comm, Int.mul_left_comm]
theorem affineProduct_row {n : Nat} (a : LTerm n) (b : Affine n) (x : Assignment n) :
    termsEval (b.map (multiplyLinearTerms a)) x = linearTermEval x a * affineEval b x := by
  simp only [termsEval, List.map_map, Function.comp_def, multiplyLinearTerms_correct,
    affineEval, List.sum_map_mul_left]
def affineProduct {n : Nat} : Affine n → Affine n → List (QTerm n)
  | [], _ => []
  | a :: ts, b => b.map (multiplyLinearTerms a) ++ affineProduct ts b
theorem affineProduct_eval {n : Nat} (a b : Affine n) (x : Assignment n) :
    termsEval (affineProduct a b) x = affineEval a x * affineEval b x := by
  induction a with
  | nil => simp [affineProduct, termsEval, affineEval]
  | cons t ts ih =>
    change termsEval (b.map (multiplyLinearTerms t) ++ affineProduct ts b) x =
      (linearTermEval x t + affineEval ts x) * affineEval b x
    rw [termsEval_append, affineProduct_row, ih, Int.add_mul]

def population : (arity : Nat) → Assignment arity → Nat
  | 0, _ => 0
  | arity + 1, x => natBit (x 0) + population arity (fun i => x i.succ)
def disjunction : (arity : Nat) → Assignment arity → Bool
  | 0, _ => false
  | arity + 1, x => x 0 || disjunction arity (fun i => x i.succ)
theorem natBit_cast (b : Bool) : (natBit b : Int) = bit b := by
  cases b <;> rfl
theorem population_positive_iff (arity : Nat) (x : Assignment arity) :
    0 < population arity x ↔ disjunction arity x = true := by
  induction arity with
  | zero => simp [population, disjunction]
  | succ arity ih =>
    have ht := ih (fun i => x i.succ)
    cases hb : x 0 <;> cases hp : disjunction arity (fun i => x i.succ) <;>
      simp [population, disjunction, natBit, hb, hp] at ht ⊢ <;> omega
theorem affineEval_nil (n : Nat) (x : Assignment n) : affineEval ([] : Affine n) x = 0 := rfl
theorem affineEval_cons {n : Nat} (t : LTerm n) (ts : Affine n) (x : Assignment n) :
    affineEval (t :: ts) x = linearTermEval x t + affineEval ts x := rfl
def populationAffine {total : Nat} : (arity : Nat) → (Fin arity → Fin total) → Affine total
  | 0, _ => []
  | arity + 1, embed => .linear 1 (embed 0) ::
      populationAffine arity (fun i => embed i.succ)
theorem populationAffine_correct {total : Nat} (arity : Nat) (embed : Fin arity → Fin total)
    (x : Assignment total) :
    affineEval (populationAffine arity embed) x =
      (population arity (fun i => x (embed i)) : Int) := by
  induction arity with
  | zero => rfl
  | succ arity ih =>
    simp only [populationAffine, affineEval_cons, linearTermEval, Int.one_mul]
    change bit (x (embed 0)) + affineEval (populationAffine arity (fun i => embed i.succ)) x =
      (natBit (x (embed 0)) : Int) + (population arity (fun i => x (embed i.succ)) : Int)
    rw [ih, natBit_cast]
set_option bootstrap.genMatcherCode false in
def populationPairTerms {total : Nat} :
    (n : Nat) → (Fin n → Fin total) → List (QTerm total)
  | 0,_ => []
  | n+1,embed =>
    affineProduct [.linear 1 (embed 0)]
      (populationAffine n (fun i => embed i.succ)) ++
        populationPairTerms n (fun i => embed i.succ)
theorem population_pair_terms_choose_two {total : Nat} (n : Nat)
    (embed : Fin n → Fin total) (x : Assignment total) :
    termsEval (populationPairTerms n embed) x =
      (population n (fun i => x (embed i)) : Int) *
        ((population n (fun i => x (embed i)) : Int)-1)/2 := by
  suffices doubled : 2 * termsEval (populationPairTerms n embed) x =
      (population n (fun i => x (embed i)) : Int) *
        ((population n (fun i => x (embed i)) : Int)-1) by omega
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [populationPairTerms,termsEval_append,affineProduct_eval,populationAffine_correct]
    have tail := ih (fun i => embed i.succ)
    simp only [population,Int.natCast_add,natBit_cast,affineEval_cons,affineEval_nil,
      linearTermEval,Int.one_mul,Int.add_zero]
    cases x (embed 0) <;>
      simp [bit,Int.add_mul,Int.mul_add,Int.mul_sub] at tail ⊢ <;> omega
def weightedAffine {total : Nat} :
    (m : Nat) → (Fin m → Int) → (Fin m → Fin total) → Affine total
  | 0,_,_ => []
  | m+1,w,embed => .linear (w 0) (embed 0) ::
      weightedAffine m (fun i => w i.succ) (fun i => embed i.succ)
theorem weighted_affine_eval {total : Nat} (m : Nat) (w : Fin m → Int)
    (embed : Fin m → Fin total) (x : Assignment total) :
    affineEval (weightedAffine m w embed) x =
      sumFn m (fun i => w i * bit (x (embed i))) := by
  induction m with
  | zero => rfl
  | succ m ih =>
    simp only [weightedAffine,affineEval_cons,linearTermEval,
      sumFn,List.ofFn_succ,List.sum_cons]
    have ht := ih (fun i => w i.succ) (fun i => embed i.succ)
    unfold sumFn at ht
    rw [ht]
def olderKSatTerms (n m : Nat) (w : Fin m → Int)
    (auxiliary : List (QTerm m)) (offset : Int) : List (QTerm (n+m)) :=
  affineProduct
    ([.constant (1-(n : Int))] ++ weightedAffine m w (auxIndex n m))
    (populationAffine n (inputIndex n m)) ++
  populationPairTerms n (inputIndex n m) ++
  reindexTerms (auxIndex n m) auxiliary ++ [.constant offset]
def olderKSatQubo (n m : Nat) (w : Fin m → Int)
    (auxiliary : List (QTerm m)) (offset : Int) : Quadratic (n+m) :=
  termsCompile (olderKSatTerms n m w auxiliary offset)
def olderKSatPopulationEnergy (n m : Nat) (w : Fin m → Int)
    (auxiliary : List (QTerm m)) (offset p : Int) (s : Assignment m) : Int :=
  (1-(n : Int)+sumFn m (fun i => w i * bit (s i))) * p +
    p*(p-1)/2 + termsEval auxiliary s + offset
theorem older_k_sat_qubo_population (n m : Nat) (w : Fin m → Int)
    (auxiliary : List (QTerm m)) (offset : Int)
    (x : Assignment n) (s : Assignment m) :
    (olderKSatQubo n m w auxiliary offset).eval (joinAssignment x s) =
      olderKSatPopulationEnergy n m w auxiliary offset (population n x : Int) s := by
  simp only [olderKSatQubo,termsCompile_correct,olderKSatTerms,termsEval_append,
    affineProduct_eval,affineEval_append,weighted_affine_eval,populationAffine_correct,
    population_pair_terms_choose_two,reindex_terms_eval,
    joinAssignment_input,joinAssignment_aux]
  simp only [affineEval,linearTermEval,termsEval,List.map_cons,List.map_nil,
    List.sum_cons,List.sum_nil,Int.add_zero]
  rfl
theorem population_bound (arity : Nat) (x : Assignment arity) : population arity x ≤ arity := by
  induction arity with
  | zero => simp [population]
  | succ arity ih =>
    have ht := ih (fun i => x i.succ)
    cases hb : x 0 <;> simp [population, natBit, hb] <;> omega
theorem log2_power_bracket (value : Nat) (hv : 0 < value) :
    2 ^ value.log2 ≤ value ∧ value < 2 ^ (value.log2 + 1) :=
  ⟨Nat.log2_self_le (by omega), Nat.lt_log2_self⟩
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
private theorem doublingWeightBalance (m w : Nat) :
    w + (2*w)*(2^m-1) = w*(2^(m+1)-1) := by
  have h : 1+2*(2^m-1) = 2^(m+1)-1 := by
    have := Nat.two_pow_pos m
    rw [Nat.pow_succ]
    omega
  rw [← h, Nat.mul_add, Nat.mul_one]
  ac_rfl
theorem doubling_weights_sum (m w : Nat) :
    (doublingWeights m w).sum = w*(2^m-1) := by
  induction m generalizing w with
  | zero => simp [doublingWeights]
  | succ m ih => simpa only [doublingWeights, List.sum_cons, ih] using doublingWeightBalance m w
theorem corrected_covering_capacity_after_carry (m w c : Nat)
    (hc : c ≤ w*(2^(m+1)-1)) :
    c-w ≤ (2*w)*(2^m-1) := by
  have hpos := Nat.two_pow_pos m
  simp only [Nat.pow_succ] at hc
  rw [Nat.mul_sub] at hc ⊢
  simp only [Nat.mul_one,Nat.mul_assoc,Nat.mul_left_comm,Nat.mul_comm] at hc ⊢
  omega
def olderComputedCoveringWeights (n : Nat) : List Nat :=
  correctedCoveringWeights (n-1).log2 1 (n-1-powTwo (n-1).log2)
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
    rw [entry, olderCoveringSourceRun]
    change (if c = 0 then state else olderCoveringSourceRun m (olderCoveringSourceStep state)).1 = _
    by_cases done : c = 0
    · subst c
      simp [state,xs,correctedCoveringWeights,List.append_assoc]
    · rw [ite_eq_right done]
      have len : xs.length = m := by simp [xs,doubling_weights_length]
      by_cases last : c ≤ w
      · let next : OlderCoveringSourceState := (xs ++ (w+c)::tail,m,0)
        have step : olderCoveringSourceStep state = next := by
          simp [olderCoveringSourceStep,state,next,done,show ¬ w < c by omega,← len]
          rfl
        have stopped : olderCoveringSourceRun m next = next := by
          cases m <;> simp [olderCoveringSourceRun, next] <;> rfl
        simp [step, stopped, next, xs, correctedCoveringWeights, last, List.append_assoc]
      · let next : OlderCoveringSourceState := (xs ++ (2*w)::tail,m-1,c-w)
        have step : olderCoveringSourceStep state = next := by
          simp [olderCoveringSourceStep,state,next,done,show w < c by omega,← len]
          rfl
        simpa [step, next, xs, correctedCoveringWeights, last, List.append_assoc] using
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
def weightedSum (m : Nat) (w : Fin m → Int) (s : Assignment m) : Int :=
  sumFn m (fun i => w i * bit (s i))
def weightedPairs (m : Nat) (w : Fin m → Int) (s : Assignment m) : Int :=
  sumFn m (fun i => sumFn m (fun j =>
    if i.val < j.val then w i * w j * bit (s i) * bit (s j) else 0))
theorem weighted_sum_succ (m : Nat) (w : Fin (m+1) → Int) (s : Assignment (m+1)) :
    weightedSum (m+1) w s = w 0 * bit (s 0) +
      weightedSum m (fun i => w i.succ) (fun i => s i.succ) := by
  simp [weightedSum,sumFn,List.ofFn_succ]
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
theorem covering_weighted_cost_twice (n : Int) (m : Nat)
    (w : Fin m → Int) (s : Assignment m) :
    2*sumFn m (fun i => (w i*(w i-(2*n-1))/2)*bit (s i)) +
      2*weightedPairs m w s =
      weightedSum m w s * weightedSum m w s - (2*n-1)*weightedSum m w s := by
  induction m with
  | zero => simp [sumFn,weightedPairs,weightedSum]
  | succ m ih =>
    have tail := ih (fun i => w i.succ) (fun i => s i.succ)
    have head := integer_adjacent_coefficient_even (w 0) n
    rw [weighted_pairs_succ,weighted_sum_succ]
    unfold sumFn at tail ⊢
    simp only [List.ofFn_succ,List.sum_cons]
    cases s 0 <;>
      simp [bit,Int.two_mul,Int.mul_add,Int.sub_mul,Int.mul_sub,
        Int.mul_assoc,Int.mul_left_comm,Int.mul_comm] at tail head ⊢ <;> omega
def adjacentPenalty (population target : Int) : Int :=
  (population - target) * (population - target - 1)
theorem adjacentPenalty_zero_iff (p t : Int) :
    adjacentPenalty p t = 0 ↔ p = t ∨ p = t + 1 := by
  simp only [adjacentPenalty, Int.mul_eq_zero]
  omega
def coveringNextCounts : Nat → Int → List Nat → List Int
  | _,_,[] => []
  | previous,p,next::rest =>
    let q := p - (max 1 (next-previous) : Nat)
    q :: coveringNextCounts next q rest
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
theorem covering_next_upper (n : Int) (a b : Nat) (h : a < b) :
    n-(a : Int)-(max 1 (b-a) : Nat) = n-(b : Int) := by
  rw [Nat.max_eq_right (by omega)]
  omega
theorem doubling_count_roots (n p : Int) (m a w : Nat) (hw : 0 < w) (ha : a ≤ w)
    (hp : p = n-(a : Int) ∨ p = n-(a : Int)-1) (upper : a = w → p = n-(a : Int)) :
    CoveringCountRoots n (doublingWeights m w) (coveringNextCounts a p (doublingWeights m w)) := by
  induction m generalizing a p w with
  | zero => trivial
  | succ m ih =>
    have step : p-(max 1 (w-a) : Nat) = n-(w : Int) ∨
        p-(max 1 (w-a) : Nat) = n-(w : Int)-1 := by
      by_cases eq : a = w
      · subst a
        exact Or.inr (by rw [upper rfl]; simp)
      · exact covering_strict_step n p a w (by omega) hp
    simp only [doublingWeights,coveringNextCounts,CoveringCountRoots]
    exact ⟨step,ih _ w (2*w) (by omega) (by omega) step (by omega)⟩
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
theorem corrected_covering_next_roots (n : Int) (m a w c : Nat)
    (hw : 0 < w) (ha : a ≤ w) (gap : a < w ∨ 0 < c)
    (cap : c ≤ w*(2^m-1)) :
    CoveringCountRoots n (correctedCoveringWeights m w c)
      (coveringNextCounts a (n-(a : Int)) (correctedCoveringWeights m w c)) := by
  induction m generalizing a w c with
  | zero => trivial
  | succ m ih =>
    by_cases last : c ≤ w
    · have first := covering_next_upper n a (w+c) (by omega)
      simp only [correctedCoveringWeights,last,ite_true,coveringNextCounts,first,CoveringCountRoots]
      exact ⟨Or.inl trivial,doubling_count_roots n _ m (w+c) (2*w)
        (by omega) (by omega) (Or.inl rfl) (fun _ => rfl)⟩
    · have first := covering_next_upper n a (2*w) (by omega)
      simp only [correctedCoveringWeights,last,ite_false,coveringNextCounts,first,CoveringCountRoots]
      exact ⟨Or.inl trivial,ih (2*w) (2*w) (c-w)
        (by omega) (by omega) (Or.inr (by omega))
        (corrected_covering_capacity_after_carry _ _ _ cap)⟩
theorem corrected_covering_zero_surplus_roots (n : Int) (m : Nat) :
    CoveringCountRoots n (correctedCoveringWeights m 1 0)
      (coveringPrintedCounts n (correctedCoveringWeights m 1 0)) := by
  cases m with
  | zero => trivial
  | succ m =>
    simp only [correctedCoveringWeights,Nat.zero_le,ite_true,Nat.add_zero,
      coveringPrintedCounts,CoveringCountRoots]
    exact ⟨Or.inr (by omega),doubling_count_roots n (n-2) m 1 2
      (by decide) (by decide) (Or.inr (by omega)) (by omega)⟩
theorem corrected_covering_positive_first_two (m c : Nat) (hc : 0 < c)
    (v : Nat) (ws : List Nat) (he : correctedCoveringWeights m 1 c = v::ws) :
    v = 2 := by
  cases m with
  | zero => simp [correctedCoveringWeights] at he
  | succ m =>
    by_cases hcw : c ≤ 1 <;> simp [correctedCoveringWeights, hcw] at he <;> omega
theorem corrected_covering_printed_count_roots (n m c : Nat)
    (hc : c ≤ 2^m-1) :
    CoveringCountRoots (n : Int) (correctedCoveringWeights m 1 c)
      (coveringPrintedCounts (n : Int) (correctedCoveringWeights m 1 c)) := by
  by_cases hz : c = 0
  · subst c
    exact corrected_covering_zero_surplus_roots (n : Int) m
  · have roots := corrected_covering_next_roots (n : Int) m 0 1 c
      (by decide) (by decide) (Or.inl (by decide)) (by simpa using hc)
    cases hws : correctedCoveringWeights m 1 c with
    | nil => trivial
    | cons v vs =>
      have first := corrected_covering_positive_first_two m c (by omega) v vs hws
      subst v
      simpa [hws,coveringNextCounts,coveringPrintedCounts] using roots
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
    rw [show (ws.reverse ++ w::previous::saved).getD ws.length 0 = w by simp,
      show (ws.reverse ++ w::previous::saved).getD (ws.length+1) 0 = previous by simp, ih]
theorem older_covering_source_counts_reverse (n : Nat) (ws : List Nat) :
    olderCoveringSourceCounts n ws.reverse = (coveringPrintedCounts (n : Int) ws).reverse := by
  cases ws with
  | nil => simp [olderCoveringSourceCounts, coveringPrintedCounts]
  | cons w ws =>
    simpa [olderCoveringSourceCounts, coveringPrintedCounts] using
      older_covering_source_count_loop_model ws w [] ((n : Int)-2) []
private theorem coveringCountRoots_iff (n : Int) (ws : List Nat) (ps : List Int) :
    CoveringCountRoots n ws ps ↔
      List.Forall₂ (fun (w : Nat) (p : Int) => p = n-(w : Int) ∨ p = n-(w : Int)-1) ws ps := by
  induction ws generalizing ps <;> cases ps <;>
    simp_all [CoveringCountRoots, List.forall₂_cons]

theorem covering_count_roots_reverse (n : Int) (ws : List Nat) (ps : List Int)
    (h : CoveringCountRoots n ws ps) : CoveringCountRoots n ws.reverse ps.reverse := by
  rwa [coveringCountRoots_iff, List.forall₂_reverse_iff, ← coveringCountRoots_iff]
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
theorem flatmap_terms_eval {n : Nat} {C : Type} (terms : C → List (QTerm n)) (cs : List C) (x : Assignment n) : termsEval (cs.flatMap terms) x = (cs.map (fun c => termsEval (terms c) x)).sum := by
  induction cs with
  | nil => simp [termsEval]
  | cons c cs ih =>
    simp only [List.flatMap_cons,List.map_cons,List.sum_cons]
    rw [termsEval_append,ih]

private theorem covering_product_row_eval (m : Nat) (w : Fin m → Int) (s : Assignment m)
    (i : Fin m) (xs : List (Fin m)) :
    termsEval (((xs.filter (fun j => i.val < j.val)).map
        (fun j => QTerm.product (w i * w j) i j))) s =
      (xs.map (fun j => if i.val < j.val then w i*w j*bit (s i)*bit (s j) else 0)).sum := by
  induction xs with
  | nil => rfl
  | cons j xs ih =>
    simp only [termsEval, List.map_map] at ih ⊢
    by_cases h : i.val < j.val <;> simp [h, termEval, ih, -Fin.val_fin_lt]
theorem older_covering_source_pairs_eval (m : Nat) (w : Fin m → Int) (s : Assignment m) :
    termsEval (olderCoveringSourcePairTerms m
      ((olderCoveringSourcePairs m).map (fun ij => w ij.1*w ij.2))) s =
      weightedPairs m w s := by
  simp only [olderCoveringSourcePairTerms, List.zipWith_map_right, List.zipWith_self]
  simp only [olderCoveringSourcePairs, List.map_flatMap, List.map_map, Function.comp_def,
    flatmap_terms_eval, covering_product_row_eval, weightedPairs, sumFn, List.finRange, List.map_ofFn]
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
  rw [hcoeff, Int.mul_add, covering_weighted_cost_twice]
def olderCoveringSourceQubo (n : Nat) : Quadratic (n+(olderCoveringSourceWeights n).length) :=
  olderKSatQubo n (olderCoveringSourceWeights n).length
    (fun i => ((olderCoveringSourceWeights n).get i : Int))
    (olderCoveringSourceAux n (olderCoveringSourceWeights n))
    ((olderCoveringSourceB n).getD 2 0)
theorem covering_weights_sum (m w c : Nat) (cap : c ≤ w*(2^m-1)) :
    (correctedCoveringWeights m w c).sum = w*(2^m-1)+c := by
  induction m generalizing w c with
  | zero =>
    have h : c = 0 := by simpa using cap
    simp [h,correctedCoveringWeights]
  | succ m ih =>
    have balance := doublingWeightBalance m w
    by_cases h : c ≤ w
    · simp only [correctedCoveringWeights,h,ite_true,List.sum_cons,doubling_weights_sum]
      omega
    · have next := ih (2*w) (c-w) (corrected_covering_capacity_after_carry _ _ _ cap)
      simp only [correctedCoveringWeights,h,ite_false,List.sum_cons,next]
      omega
theorem covering_source_sum (n : Nat) (hn : 3 ≤ n) :
    (olderCoveringSourceWeights n).sum = n-2 := by
  have bracket := log2_power_bracket (n-1) (by omega)
  have hi := bracket.2
  rw [Nat.pow_succ] at hi
  rw [covering_source_weights_reverse n hn,List.sum_reverse]
  unfold olderComputedCoveringWeights
  have cap : n-1-2^(n-1).log2 ≤ 1*(2^(n-1).log2-1) := by omega
  rw [covering_weights_sum _ _ _ cap]
  omega
theorem covering_weighted_sum_le_total (ws : List Nat) (s : Assignment ws.length) :
    weightedSum ws.length (fun i => (ws.get i : Int)) s ≤ (ws.sum : Int) := by
  induction ws with
  | nil => simp [weightedSum,sumFn]
  | cons w ws ih =>
    have tail := ih (fun i => s i.succ)
    simp only [List.length_cons,weighted_sum_succ,List.sum_cons,Int.natCast_add]
    change (w : Int)*bit (s 0) + weightedSum ws.length (fun i => (ws.get i : Int))
      (fun i => s i.succ) ≤ (w : Int)+(ws.sum : Int)
    simp only [List.get_eq_getElem] at tail ⊢
    cases s 0 <;> simp only [bit, Bool.false_eq_true, ↓reduceIte, mul_zero, mul_one] <;> omega
theorem covering_source_qubo_twice (n : Nat) (hn : 3 ≤ n)
    (x : Assignment n) (s : Assignment (olderCoveringSourceWeights n).length) :
    let ws := olderCoveringSourceWeights n
    2 * (olderCoveringSourceQubo n).eval (joinAssignment x s) =
      adjacentPenalty (population n x : Int)
        ((n : Int)-1-weightedSum ws.length (fun i => (ws.get i : Int)) s) := by
  have hl := covering_source_auxiliary_twice n hn s
  have hp := integer_choose_two_twice (population n x : Int)
  have hb := integer_choose_two_twice (n : Int)
  dsimp
  rw [olderCoveringSourceQubo,older_k_sat_qubo_population]
  simp only [olderKSatPopulationEnergy,olderCoveringSourceB,List.getD_cons_zero,
    List.getD_cons_succ,adjacentPenalty]
  simp only [weightedSum,Int.two_mul,Int.add_mul,Int.mul_add,Int.sub_mul,Int.mul_sub,
    Int.mul_one,Int.one_mul] at hl hp hb ⊢
  simp only [Int.mul_comm, List.get_eq_getElem] at hl hp hb ⊢
  omega
def WeightCoverage (ws : List Nat) (gap : Nat) : Prop :=
  ∀ v, v < ws.sum+gap → ∃ ys, List.Sublist ys ws ∧ ys.sum ≤ v ∧ v < ys.sum+gap
theorem weight_coverage_nil (gap : Nat) : WeightCoverage [] gap :=
  fun v hv => ⟨[],.slnil,by simp,by simpa using hv⟩
theorem weight_coverage_cons (ws : List Nat) (w gap tailGap : Nat)
    (hw : w ≤ gap) (hg : gap ≤ tailGap) (hb : tailGap ≤ w+gap)
    (ht : WeightCoverage ws tailGap) : WeightCoverage (w::ws) gap := by
  intro v hv
  simp only [List.sum_cons] at hv
  by_cases h : v < ws.sum+tailGap
  · obtain ⟨ys,hs,lo,hi⟩ := ht v h
    by_cases keep : v < ys.sum+gap
    · exact ⟨ys,hs.cons w,lo,keep⟩
    · exact ⟨w::ys,hs.cons_cons w,by simp only [List.sum_cons]; omega,
        by simp only [List.sum_cons]; omega⟩
  · exact ⟨w::ws,List.Sublist.refl _,by simp only [List.sum_cons]; omega,hv⟩
theorem doubling_weight_coverage (m w : Nat) :
    WeightCoverage (doublingWeights m w) w := by
  induction m generalizing w with
  | zero => exact weight_coverage_nil w
  | succ m ih => exact weight_coverage_cons _ _ _ _ (by omega) (by omega) (by omega) (ih (2*w))
theorem corrected_weight_coverage (m w c : Nat) :
    WeightCoverage (correctedCoveringWeights m w c) (2*w) := by
  induction m generalizing w c with
  | zero => exact weight_coverage_nil _
  | succ m ih =>
    by_cases h : c ≤ w
    · simp only [correctedCoveringWeights,h,ite_true]
      exact weight_coverage_cons _ _ _ _ (by omega) (by omega) (by omega) (doubling_weight_coverage m (2*w))
    · simp only [correctedCoveringWeights,h,ite_false]
      exact weight_coverage_cons _ _ _ _ (by omega) (by omega) (by omega) (ih (2*w) (c-w))
theorem source_weight_coverage (n : Nat) (hn : 3 ≤ n) :
    WeightCoverage (olderCoveringSourceWeights n) 2 := by
  rw [covering_source_weights_reverse n hn]
  intro v hv
  rw [List.sum_reverse] at hv
  obtain ⟨ys,hs,lo,hi⟩ := corrected_weight_coverage _ 1 _ v hv
  exact ⟨ys.reverse,hs.reverse,by simpa using lo,by simpa using hi⟩
theorem covering_sublist_assignment {ys ws : List Nat} (h : List.Sublist ys ws) :
    ∃ s : Assignment ws.length, weightedSum ws.length (fun i => (ws.get i : Int)) s = ys.sum := by
  induction h with
  | slnil => exact ⟨Fin.elim0,rfl⟩
  | cons a h ih =>
    obtain ⟨s,hs⟩ := ih
    exact ⟨Fin.cases false s,by simpa [weighted_sum_succ,bit,List.get_eq_getElem] using hs⟩
  | cons_cons a h ih =>
    obtain ⟨s,hs⟩ := ih
    refine ⟨Fin.cases true s,?_⟩
    simpa [weighted_sum_succ,bit,List.get_eq_getElem] using congrArg ((a : Int)+·) hs
theorem adjacent_penalty_nonnegative (p t : Int) : 0 ≤ adjacentPenalty p t := by
  unfold adjacentPenalty
  by_cases h : p ≤ t
  · exact mul_nonneg_of_nonpos_of_nonpos (by omega) (by omega)
  · exact mul_nonneg (by omega) (by omega)
theorem adjacent_penalty_zero_population (t : Int) (h : 1 ≤ t) : 2 ≤ adjacentPenalty 0 t := by
  unfold adjacentPenalty
  nlinarith [show 0 ≤ (t-1)*(t+2) from mul_nonneg (by omega) (by omega)]
theorem older_covering_source_realizes_cost (n : Nat) (hn : 3 ≤ n) :
    RealizesCost
      (fun (x : Assignment n) (s : Assignment (olderCoveringSourceWeights n).length) =>
        (olderCoveringSourceQubo n).eval (joinAssignment x s))
      (fun x => if disjunction n x then 0 else 1) := by
  let ws := olderCoveringSourceWeights n
  have hs : ws.sum = n-2 := covering_source_sum n hn
  have factor (x : Assignment n) (s : Assignment ws.length) :
      2 * (olderCoveringSourceQubo n).eval (joinAssignment x s) =
        adjacentPenalty (population n x : Int) ((n : Int)-1-weightedSum _ (fun i => (ws.get i : Int)) s) :=
    covering_source_qubo_twice n hn x s
  constructor
  · intro x s
    have he := factor x s
    by_cases hx : disjunction n x = true
    · rw [ite_eq_left hx]
      have hp := adjacent_penalty_nonnegative (population n x : Int)
        ((n : Int)-1-weightedSum _ (fun i => (ws.get i : Int)) s)
      omega
    · have hz := Nat.eq_zero_of_not_pos (fun h => hx ((population_positive_iff n x).mp h))
      rw [hz,Int.natCast_zero] at he
      have bound := covering_weighted_sum_le_total ws s
      rw [hs] at bound
      have low := adjacent_penalty_zero_population
        ((n : Int)-1-weightedSum _ (fun i => (ws.get i : Int)) s)
        (by omega)
      rw [ite_eq_right hx]
      omega
  · intro x
    let p := population n x
    have hp : p ≤ n := population_bound n x
    by_cases h : p = 0
    · have hx : ¬ disjunction n x = true := fun hh =>
        Nat.ne_of_gt ((population_positive_iff n x).mpr hh) h
      obtain ⟨s,ht⟩ := covering_sublist_assignment (List.Sublist.refl ws)
      have he := factor x s
      rw [ht,hs,show population n x = 0 from h,Int.natCast_zero,show (n : Int)-1-((n-2 : Nat) : Int) = 1 by omega] at he
      exact ⟨s,by rw [ite_eq_right hx]; simp [adjacentPenalty] at he; omega⟩
    · have hx : disjunction n x = true := (population_positive_iff n x).mp (by omega)
      obtain ⟨ys,hy,lo,hi⟩ := source_weight_coverage n hn (n-p)
        (show n-p < ws.sum+2 by rw [hs]; omega)
      obtain ⟨s,ht⟩ := covering_sublist_assignment hy
      have he := factor x s
      have hz := (adjacentPenalty_zero_iff (population n x : Int) ((n : Int)-1-(ys.sum : Int))).mpr (by dsimp [p] at lo hi; omega)
      rw [ht,hz] at he
      exact ⟨s,by rw [ite_eq_left hx]; exact (show (olderCoveringSourceQubo n).eval (joinAssignment x s) = 0 by omega)⟩

set_option linter.auxLemma false in
abbrev complementTerm.match_1.{u_1} {n : Nat}
    (motive : QTerm n → Sort u_1) (term : QTerm n)
    (constant : (v : Int) → motive (.constant v))
    (linear : (v : Int) → (i : Fin n) → motive (.linear v i))
    (product : (v : Int) → (i j : Fin n) → motive (.product v i j)) : motive term :=
  QTerm.casesOn term (fun v => constant v) (fun v i => linear v i) (fun v i j => product v i j)

set_option linter.auxLemma false in
def complementTerm {n : Nat} (flip : Fin n → Bool) (term : QTerm n) : List (QTerm n) :=
  complementTerm.match_1 (fun _ => List (QTerm n)) term
    (fun v => [.constant v])
    (fun v i =>
      if flip i then [.constant v,.linear (-v) i] else [.linear v i])
    (fun v i j =>
      if flip i then
        if flip j then [.constant v,.linear (-v) i,.linear (-v) j,.product v i j]
        else [.linear v j,.product (-v) i j]
      else
        if flip j then [.linear v i,.product (-v) i j]
        else [.product v i j])

def complementTerms {n : Nat} (flip : Fin n → Bool) (ts : List (QTerm n)) : List (QTerm n) :=
  ts.flatMap (complementTerm flip)

set_option linter.auxLemma false in
theorem complement_term_eval {n : Nat} (flip : Fin n → Bool) (t : QTerm n) (x : Assignment n) : termsEval (complementTerm flip t) x = termEval (fun i => Bool.xor (x i) (flip i)) t := by
  cases t with
  | constant v => simp [complementTerm, complementTerm.match_1,termsEval,termEval]
  | linear v i =>
    cases hf : flip i <;> cases hx : x i <;>
      simp [complementTerm, complementTerm.match_1,termsEval,termEval,hf,hx,bit]
  | product v i j =>
    cases hi : flip i <;> cases hj : flip j <;>
      cases hx : x i <;> cases hy : x j <;>
      simp [complementTerm, complementTerm.match_1,termsEval,termEval,hi,hj,hx,hy,bit]

theorem complement_terms_eval {n : Nat} (flip : Fin n → Bool) (ts : List (QTerm n)) (x : Assignment n) : termsEval (complementTerms flip ts) x = termsEval ts (fun i => Bool.xor (x i) (flip i)) := by
  unfold complementTerms
  rw [flatmap_terms_eval]
  simp only [complement_term_eval]
  rfl

def quadraticTermList {n : Nat} (q : Quadratic n) : List (QTerm n) :=
  [.constant q.constant] ++
    (List.ofFn (fun i : Fin n => QTerm.linear (q.linear i) i)) ++
    (List.ofFn (fun i : Fin n => i)).flatMap
      (fun i => List.ofFn (fun j : Fin n =>
        QTerm.product (if i.val < j.val then q.pair i j else 0) i j))

theorem quadratic_term_list_eval {n : Nat} (q : Quadratic n) (x : Assignment n) :
    termsEval (quadraticTermList q) x = q.eval x := by
  have hp (i j : Fin n) :
      (if i.val < j.val then q.pair i j else 0)*bit (x i)*bit (x j) =
        if i.val < j.val then q.pair i j * bit (x i) * bit (x j) else 0 := by
    by_cases h : i.val < j.val <;> simp [h]
  simp only [quadraticTermList,termsEval_append,flatmap_terms_eval]
  simp only [termsEval,List.map_cons,List.map_nil,List.sum_cons,List.sum_nil,
    List.map_ofFn,Function.comp_def]
  simp only [hp,termEval,Int.add_zero,Quadratic.eval]

def clauseLiteralAssignment {n : Nat} (flags x : Assignment n) : Assignment n :=
  fun i => Bool.xor (x i) (flags i)

theorem complement_join_assignment (n m : Nat) (flags x : Assignment n)
    (s : Assignment m) :
    (fun i => Bool.xor (joinAssignment x s i)
      (joinAssignment flags (fun _ => false : Assignment m) i)) =
      joinAssignment (clauseLiteralAssignment flags x) s := by
  funext i
  by_cases hi : i.val < n <;>
    simp [joinAssignment,hi,clauseLiteralAssignment]

def flipInputQubo (n m : Nat) (flags : Assignment n)
    (q : Quadratic (n+m)) : Quadratic (n+m) :=
  termsCompile (complementTerms (joinAssignment flags (fun _ => false : Assignment m))
    (quadraticTermList q))

theorem flip_input_qubo_eval (n m : Nat) (flags x : Assignment n)
    (q : Quadratic (n+m)) (s : Assignment m) :
    (flipInputQubo n m flags q).eval (joinAssignment x s) =
      q.eval (joinAssignment (clauseLiteralAssignment flags x) s) := by
  rw [flipInputQubo,termsCompile_correct,complement_terms_eval,
    complement_join_assignment,quadratic_term_list_eval]

/-- The canonical signed covering construction has minimum zero or one
according to the value of its signed disjunction. -/
theorem older_covering_source_signed_unit_cost
    (n : Nat) (hn : 3 ≤ n) (flags : Assignment n) :
    RealizesCost
      (fun (x : Assignment n) (s : Assignment (olderCoveringSourceWeights n).length) =>
        (flipInputQubo n (olderCoveringSourceWeights n).length flags
          (olderCoveringSourceQubo n)).eval (joinAssignment x s))
      (fun x => if disjunction n (clauseLiteralAssignment flags x) then 0 else 1) := by
  have unsigned := older_covering_source_realizes_cost n hn
  constructor
  · intro x s
    rw [flip_input_qubo_eval]
    exact unsigned.lower_bound _ _
  · intro x
    obtain ⟨s, hs⟩ := unsigned.attained (clauseLiteralAssignment flags x)
    exact ⟨s, (flip_input_qubo_eval _ _ flags x _ s).trans hs⟩

end CryptoQUBO
