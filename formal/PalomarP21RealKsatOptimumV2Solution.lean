module
public import Std
public import Mathlib.Basic.Real.Basic
public import Mathlib.Algebra.MvPolynomial.Degrees
public import Mathlib.Algebra.BigOperators.Fin
public import Mathlib.Data.Fintype.Pi
public import Mathlib.Tactic.Ring
public import Mathlib.Algebra.Order.BigOperators.Group.Finset
/-! Solution: full weighted indexed-family construction and manuscript separate-clause real optimum. -/
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option linter.unusedVariables false
set_option linter.unnecessarySeqFocus false
namespace CryptoQUBO
open scoped BigOperators
open Finset
abbrev Assignment (n : Nat) := Fin n → Bool
def bit (b : Bool) : Int := if b then 1 else 0
structure Quadratic (n : Nat) where
  constant : Int
  linear : Fin n → Int
  pair : Fin n → Fin n → Int
def Quadratic.eval {n : Nat} (q : Quadratic n) (x : Assignment n) : Int := q.constant + (List.ofFn fun i => q.linear i * bit (x i)).sum + (List.ofFn fun i => (List.ofFn fun j => if i.val < j.val then q.pair i j * bit (x i) * bit (x j) else 0).sum).sum
structure RealizesCost {X A : Type} (energy : X → A → Int) (cost : X → Int) : Prop where
  lower_bound : ∀ x a, cost x ≤ energy x a
  attained : ∀ x, ∃ a, energy x a = cost x
inductive QTerm (n : Nat) where
  | constant (value : Int)
  | linear (value : Int) (i : Fin n)
  | product (value : Int) (i j : Fin n)
deriving Repr
def termEval {n : Nat} (x : Assignment n) : QTerm n → Int | .constant value => value | .linear value i => value * bit (x i) | .product value i j => value * bit (x i) * bit (x j)
def termsEval {n : Nat} (ts : List (QTerm n)) (x : Assignment n) : Int := (ts.map (termEval x)).sum
def sumFn (n : Nat) (f : Fin n → Int) : Int := (List.ofFn f).sum
theorem sumFn_zero (n : Nat) : sumFn n (fun _ => 0) = 0 := by
  induction n with
  | zero => rfl
  | succ n ih => simpa only [sumFn, List.ofFn_succ, List.sum_cons, Int.zero_mul, Int.zero_add] using ih
def quadZero (n : Nat) : Quadratic n := ⟨0, fun _ => 0, fun _ _ => 0⟩
theorem quadZero_eval (n : Nat) (x : Assignment n) : (quadZero n).eval x = 0 := by
  change 0 + sumFn n (fun i => 0 * bit (x i)) +
    sumFn n (fun i => sumFn n (fun j =>
      if i.val < j.val then 0 * bit (x i) * bit (x j) else 0)) = 0
  simp [sumFn_zero]
theorem sumFn_add (n : Nat) (f g : Fin n → Int) : sumFn n (fun i => f i + g i) = sumFn n f + sumFn n g := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [sumFn, List.ofFn_succ, List.sum_cons]
    have ht := ih (fun i => f i.succ) (fun i => g i.succ)
    unfold sumFn at ht; rw [ht]; omega
def quadAdd {n : Nat} (a b : Quadratic n) : Quadratic n := ⟨a.constant + b.constant, fun i => a.linear i + b.linear i, fun i j => a.pair i j + b.pair i j⟩
theorem quadAdd_eval {n : Nat} (a b : Quadratic n) (x : Assignment n) : (quadAdd a b).eval x = a.eval x + b.eval x := by
  have hp : ∀ i j : Fin n, (if i.val < j.val then (a.pair i j + b.pair i j) * bit (x i) * bit (x j) else 0) = (if i.val < j.val then a.pair i j * bit (x i) * bit (x j) else 0) + (if i.val < j.val then b.pair i j * bit (x i) * bit (x j) else 0) := by
    intro i j
    by_cases h : i.val < j.val <;> simp [h, Int.add_mul]
  change (a.constant + b.constant) +
    sumFn n (fun i => (a.linear i + b.linear i) * bit (x i)) +
    sumFn n (fun i => sumFn n (fun j =>
      if i.val < j.val then (a.pair i j + b.pair i j) * bit (x i) * bit (x j) else 0)) = _
  simp only [hp]; simp only [Int.add_mul, sumFn_add]; change (a.constant + b.constant) + (_ + _) + (_ + _) =
    (a.constant + _) + _ + ((b.constant + _) + _)
  unfold sumFn; omega
theorem bit_idempotent (b : Bool) : bit b * bit b = bit b := by cases b <;> decide
def quadConstant (n : Nat) (value : Int) : Quadratic n := ⟨value, fun _ => 0, fun _ _ => 0⟩
theorem quadConstant_eval (n : Nat) (value : Int) (x : Assignment n) : (quadConstant n value).eval x = value := by
  change value + sumFn n (fun i => 0 * bit (x i)) +
    sumFn n (fun i => sumFn n (fun j =>
      if i.val < j.val then 0 * bit (x i) * bit (x j) else 0)) = value
  simp [sumFn_zero]
theorem sumFn_single (n : Nat) (i : Fin n) (value : Int) : sumFn n (fun j => if j = i then value else 0) = value := by
  induction n with
  | zero => exact Fin.elim0 i
  | succ n ih =>
    refine Fin.cases ?_ ?_ i
    · simp [sumFn, List.ofFn_succ, Fin.succ_ne_zero]
    · intro j
      have hz : (0 : Fin (n + 1)) ≠ j.succ := fun h => Fin.succ_ne_zero j h.symm
      simp only [sumFn, List.ofFn_succ, List.sum_cons, hz, Fin.succ_inj, ↓reduceIte, Int.zero_add]
      exact ih j
def quadLinear {n : Nat} (value : Int) (i : Fin n) : Quadratic n := ⟨0, fun j => if j = i then value else 0, fun _ _ => 0⟩
theorem quadLinear_eval {n : Nat} (value : Int) (i : Fin n) (x : Assignment n) : (quadLinear value i).eval x = value * bit (x i) := by
  have hl : (fun j => (if j = i then value else 0) * bit (x j)) = (fun j => if j = i then value * bit (x i) else 0) := by
    funext j
    by_cases h : j = i <;> simp [h]
  change 0 + sumFn n (fun j => (if j = i then value else 0) * bit (x j)) +
    sumFn n (fun u => sumFn n (fun v =>
      if u.val < v.val then 0 * bit (x u) * bit (x v) else 0)) = _
  rw [hl, sumFn_single]; simp [sumFn_zero]
def quadPair {n : Nat} (value : Int) (i j : Fin n) : Quadratic n := ⟨0, fun _ => 0, fun u v => if u = i ∧ v = j then value else 0⟩
theorem quadPair_eval {n : Nat} (value : Int) (i j : Fin n) (hij : i.val < j.val) (x : Assignment n) : (quadPair value i j).eval x = value * bit (x i) * bit (x j) := by
  have hp : ∀ u v : Fin n, (if u.val < v.val then (if u = i ∧ v = j then value else 0) * bit (x u) * bit (x v) else 0) = (if u = i then (if v = j then value * bit (x i) * bit (x j) else 0) else 0) := by
    intro u v
    by_cases hu : u = i <;> by_cases hv : v = j <;> simp [hu, hv, hij]
  have hr : ∀ u : Fin n, sumFn n (fun v => if u = i then (if v = j then value * bit (x i) * bit (x j) else 0) else 0) = (if u = i then value * bit (x i) * bit (x j) else 0) := by
    intro u
    by_cases hu : u = i <;> simp [hu, sumFn_single, sumFn_zero]
  change 0 + sumFn n (fun u => 0 * bit (x u)) +
    sumFn n (fun u => sumFn n (fun v =>
      if u.val < v.val then (if u = i ∧ v = j then value else 0) *
        bit (x u) * bit (x v) else 0)) = _
  simp only [hp, hr]; simp [sumFn_zero, sumFn_single]
def termCompile {n : Nat} : QTerm n → Quadratic n | .constant value => quadConstant n value | .linear value i => quadLinear value i | .product value i j => if i = j then quadLinear value i else if i.val < j.val then quadPair value i j else quadPair value j i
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
        simp [termCompile, he, ho, quadPair_eval, hr, termEval, Int.mul_comm, Int.mul_left_comm]
def termsCompile {n : Nat} : List (QTerm n) → Quadratic n | [] => quadZero n | t :: ts => quadAdd (termCompile t) (termsCompile ts)
theorem termsCompile_correct {n : Nat} (ts : List (QTerm n)) (x : Assignment n) : (termsCompile ts).eval x = termsEval ts x := by
  induction ts with
  | nil => simp [termsCompile, termsEval, quadZero_eval]
  | cons t ts ih =>
    simp [termsCompile, termsEval, quadAdd_eval, termCompile_correct, ih]
def inputIndex (arity aux : Nat) (i : Fin arity) : Fin (arity + aux) := ⟨i.val, by omega⟩
def auxIndex (arity aux : Nat) (i : Fin aux) : Fin (arity + aux) := ⟨arity + i.val, by omega⟩
def joinAssignment {arity aux : Nat} (x : Assignment arity) (s : Assignment aux) : Assignment (arity + aux) := fun i =>
  if h : i.val < arity then x ⟨i.val, h⟩ else
    s ⟨i.val - arity, by have hi := i.isLt; omega⟩
structure IndexedClauseLiteral (n : Nat) where
  input : Fin n
  negated : Bool
abbrev indexedClauseAuxiliaryCount {n : Nat} (cs : List (IndexedClauseLiteral n)) : Nat := (cs.length-1).log2
def disjunction : (arity : Nat) → Assignment arity → Bool | 0, _ => false | arity + 1, x => x 0 || disjunction arity (fun i => x i.succ)
def clauseLiteralAssignment {n : Nat} (flags x : Assignment n) : Assignment n := fun i => Bool.xor (x i) (flags i)
def complementTerm {n : Nat} (flip : Fin n → Bool) : QTerm n → List (QTerm n) | .constant v => [.constant v] | .linear v i => if flip i then [.constant v,.linear (-v) i] else [.linear v i] | .product v i j => if flip i then if flip j then [.constant v,.linear (-v) i,.linear (-v) j,.product v i j] else [.linear v j,.product (-v) i j] else if flip j then [.linear v i,.product (-v) i j] else [.product v i j]
def complementTerms {n : Nat} (flip : Fin n → Bool) (ts : List (QTerm n)) : List (QTerm n) := ts.flatMap (complementTerm flip)
def quadraticTermList {n : Nat} (q : Quadratic n) : List (QTerm n) := [.constant q.constant] ++ (List.ofFn (fun i : Fin n => QTerm.linear (q.linear i) i)) ++ (List.ofFn (fun i : Fin n => i)).flatMap (fun i => List.ofFn (fun j : Fin n => QTerm.product (if i.val < j.val then q.pair i j else 0) i j))
def flipInputQubo (n m : Nat) (flags : Assignment n) (q : Quadratic (n+m)) : Quadratic (n+m) := termsCompile (complementTerms (joinAssignment flags (fun _ => false : Assignment m)) (quadraticTermList q))
theorem append_terms_eval {n : Nat} (ts us : List (QTerm n)) (x : Assignment n) : termsEval (ts ++ us) x = termsEval ts x + termsEval us x := by simp [termsEval,List.map_append,List.sum_append]
theorem flatmap_terms_eval {n : Nat} {C : Type} (terms : C → List (QTerm n)) (cs : List C) (x : Assignment n) : termsEval (cs.flatMap terms) x = (cs.map (fun c => termsEval (terms c) x)).sum := by
  induction cs with
  | nil => simp [termsEval]
  | cons c cs ih =>
    simp only [List.flatMap_cons,List.map_cons,List.sum_cons]; rw [append_terms_eval,ih]
theorem complement_term_eval {n : Nat} (flip : Fin n → Bool) (t : QTerm n) (x : Assignment n) : termsEval (complementTerm flip t) x = termEval (fun i => Bool.xor (x i) (flip i)) t := by
  cases t with
  | constant v => simp [complementTerm,termsEval,termEval]
  | linear v i =>
    cases hf : flip i <;> cases hx : x i <;>
      simp [complementTerm,termsEval,termEval,hf,hx,bit]
  | product v i j =>
    cases hi : flip i <;> cases hj : flip j <;>
      cases hx : x i <;> cases hy : x j <;>
      simp [complementTerm,termsEval,termEval,hi,hj,hx,hy,bit]
theorem complement_terms_eval {n : Nat} (flip : Fin n → Bool) (ts : List (QTerm n)) (x : Assignment n) : termsEval (complementTerms flip ts) x = termsEval ts (fun i => Bool.xor (x i) (flip i)) := by
  unfold complementTerms; rw [flatmap_terms_eval]; simp only [complement_term_eval]; rfl
theorem quadratic_term_list_eval {n : Nat} (q : Quadratic n) (x : Assignment n) : termsEval (quadraticTermList q) x = q.eval x := by
  have hp (i j : Fin n) : (if i.val < j.val then q.pair i j else 0)*bit (x i)*bit (x j) = if i.val < j.val then q.pair i j * bit (x i) * bit (x j) else 0 := by
    by_cases h : i.val < j.val <;> simp [h]
  simp only [quadraticTermList,append_terms_eval,flatmap_terms_eval]
  simp only [termsEval,List.map_cons,List.map_nil,List.sum_cons,List.sum_nil, List.map_ofFn,Function.comp_def]
  simp only [hp,termEval,Int.add_zero,Quadratic.eval]
theorem complement_join_assignment (n m : Nat) (flags x : Assignment n) (s : Assignment m) : (fun i => Bool.xor (joinAssignment x s i) (joinAssignment flags (fun _ => false : Assignment m) i)) = joinAssignment (clauseLiteralAssignment flags x) s := by
  funext i
  by_cases hi : i.val < n <;>
    simp [joinAssignment,hi,clauseLiteralAssignment]
theorem flip_input_qubo_eval (n m : Nat) (flags x : Assignment n) (q : Quadratic (n+m)) (s : Assignment m) : (flipInputQubo n m flags q).eval (joinAssignment x s) = q.eval (joinAssignment (clauseLiteralAssignment flags x) s) := by
  rw [flipInputQubo,termsCompile_correct,complement_terms_eval, complement_join_assignment,quadratic_term_list_eval]
theorem flip_input_realizes_cost (n m : Nat) (flags : Assignment n) (q : Quadratic (n+m)) (cost : Assignment n → Int) (he : RealizesCost (fun (x : Assignment n) (s : Assignment m) => q.eval (joinAssignment x s)) cost) : RealizesCost (fun (x : Assignment n) (s : Assignment m) => (flipInputQubo n m flags q).eval (joinAssignment x s)) (fun x => cost (clauseLiteralAssignment flags x)) := by
  refine ⟨?_,?_⟩
  · intro x s
    rw [flip_input_qubo_eval]; exact he.lower_bound (clauseLiteralAssignment flags x) s
  · intro x
    obtain ⟨s,hs⟩ := he.attained (clauseLiteralAssignment flags x); refine ⟨s,?_⟩; rw [flip_input_qubo_eval]; exact hs
inductive LTerm (n : Nat) where
  | constant (value : Int)
  | linear (value : Int) (i : Fin n)
deriving Repr
abbrev Affine (n : Nat) := List (LTerm n)
def multiplyLinearTerms {n : Nat} : LTerm n → LTerm n → QTerm n | .constant a, .constant b => .constant (a * b) | .constant a, .linear b j => .linear (a * b) j | .linear a i, .constant b => .linear (a * b) i | .linear a i, .linear b j => .product (a * b) i j
def affineProduct {n : Nat} : Affine n → Affine n → List (QTerm n) | [], _ => [] | a :: ts, b => b.map (multiplyLinearTerms a) ++ affineProduct ts b
def populationAffine {total : Nat} : (arity : Nat) → (Fin arity → Fin total) → Affine total | 0, _ => [] | arity + 1, embed => .linear 1 (embed 0) :: populationAffine arity (fun i => embed i.succ)
def reindexTerm {n m : Nat} (index : Fin n → Fin m) : QTerm n → QTerm m | .constant v => .constant v | .linear v i => .linear v (index i) | .product v i j => .product v (index i) (index j)
def reindexTerms {n m : Nat} (index : Fin n → Fin m) (ts : List (QTerm n)) : List (QTerm m) := ts.map (reindexTerm index)
def populationPairTerms {total : Nat} : (n : Nat) → (Fin n → Fin total) → List (QTerm total) | 0,_ => [] | n+1,embed => affineProduct [.linear 1 (embed 0)] (populationAffine n (fun i => embed i.succ)) ++ populationPairTerms n (fun i => embed i.succ)
def weightedAffine {total : Nat} : (m : Nat) → (Fin m → Int) → (Fin m → Fin total) → Affine total | 0,_,_ => [] | m+1,w,embed => .linear (w 0) (embed 0) :: weightedAffine m (fun i => w i.succ) (fun i => embed i.succ)
def olderKSatTerms (n m : Nat) (w : Fin m → Int) (auxiliary : List (QTerm m)) (offset : Int) : List (QTerm (n+m)) := affineProduct ([.constant (1-(n : Int))] ++ weightedAffine m w (auxIndex n m)) (populationAffine n (inputIndex n m)) ++ populationPairTerms n (inputIndex n m) ++ reindexTerms (auxIndex n m) auxiliary ++ [.constant offset]
def olderKSatQubo (n m : Nat) (w : Fin m → Int) (auxiliary : List (QTerm m)) (offset : Int) : Quadratic (n+m) := termsCompile (olderKSatTerms n m w auxiliary offset)
def weightedPairTerms {total : Nat} : (m : Nat) → (Fin m → Int) → (Fin m → Fin total) → List (QTerm total) | 0,_,_ => [] | m+1,w,embed => affineProduct [.linear (w 0) (embed 0)] (weightedAffine m (fun i => w i.succ) (fun i => embed i.succ)) ++ weightedPairTerms m (fun i => w i.succ) (fun i => embed i.succ)
def olderAuxiliaryLinear {total : Nat} (n : Int) : (m : Nat) → (Fin m → Int) → (Fin m → Fin total) → List (QTerm total) | 0,_,_ => [] | m+1,w,embed => .linear (w 0*(w 0-(2*n-1))/2) (embed 0) :: olderAuxiliaryLinear n m (fun i => w i.succ) (fun i => embed i.succ)
def olderAuxiliaryTerms (n : Nat) (m : Nat) (w : Fin m → Int) : List (QTerm m) := olderAuxiliaryLinear (n : Int) m w id ++ weightedPairTerms m w id
def binaryWeights : (m : Nat) → Fin m → Int | 0 => Fin.elim0 | m+1 => Fin.cases 1 (fun i => 2*binaryWeights m i)
def olderRangeWeights (span : Nat) : (m : Nat) → Fin m → Int | 0 => Fin.elim0 | m+1 => Fin.cases ((span+1-2^(m+1) : Nat) : Int) (fun i => 2*binaryWeights m i)
def olderGeneralClauseQubo (n : Nat) : Quadratic (n+(n-1).log2) := olderKSatQubo n (n-1).log2 (olderRangeWeights (n-1) (n-1).log2) (olderAuxiliaryTerms n (n-1).log2 (olderRangeWeights (n-1) (n-1).log2)) ((n : Int)*((n : Int)-1)/2)
def smallDisjunctionQubo (n : Nat) : Quadratic (n+(n-1).log2) := { constant := 1, linear := fun _ => -1, pair := fun _ _ => 1 }
def optimalDisjunctionQubo (n : Nat) : Quadratic (n+(n-1).log2) := if 3 ≤ n then olderGeneralClauseQubo n else smallDisjunctionQubo n
theorem log2_power_bracket (value : Nat) (hv : 0 < value) : 2 ^ value.log2 ≤ value ∧ value < 2 ^ (value.log2 + 1) := by
  by_cases htwo : 2 ≤ value
  · have hq : 0 < value / 2 := by omega
    obtain ⟨hl, hu⟩ := log2_power_bracket (value / 2) hq
    have he : value.log2 = (value / 2).log2 + 1 := by
      rw [Nat.log2_def, ite_eq_left htwo]
    rw [he]; simp only [Nat.pow_succ] at hu ⊢; omega
  · have h1 : value = 1 := by omega
    subst value; decide
decreasing_by exact Nat.log2_terminates _ htwo
def natBit (b : Bool) : Nat := if b then 1 else 0
def binaryValue : (width : Nat) → Assignment width → Nat | 0, _ => 0 | width + 1, x => natBit (x 0) + 2 * binaryValue width (fun i => x i.succ)
theorem binaryValue_bound (width : Nat) (x : Assignment width) : binaryValue width x < 2 ^ width := by
  induction width with
  | zero => simp [binaryValue]
  | succ width ih =>
    have ht := ih (fun i => x i.succ)
    cases hb : x 0 <;> simp only [binaryValue, hb, natBit, Bool.false_eq_true,
      ↓reduceIte, Nat.pow_succ] <;> omega
def rangeBase (width span : Nat) (x : Bool × Assignment width) : Nat := 2 * binaryValue width x.2 + (span + 1 - 2 ^ (width + 1)) * natBit x.1
theorem rangeBase_bound (width span : Nat) (hlo : 2 ^ (width + 1) ≤ span + 1) (x : Bool × Assignment width) : rangeBase width span x + 1 ≤ span := by
  have hb := binaryValue_bound width x.2; simp only [Nat.pow_succ] at hlo
  cases hx : x.1 <;> simp [rangeBase, natBit, hx, Nat.pow_succ] <;> omega
theorem binaryValue_covers (width value : Nat) (hv : value < 2 ^ width) : ∃ x : Assignment width, binaryValue width x = value := by
  induction width generalizing value with
  | zero =>
    have h : value = 0 := by simpa using hv
    exact ⟨Fin.elim0, by simp [binaryValue, h]⟩
  | succ width ih =>
    have hq : value / 2 < 2 ^ width := by
      simp only [Nat.pow_succ] at hv; omega
    obtain ⟨tail, ht⟩ := ih (value / 2) hq
    by_cases hr : value % 2 = 0
    · refine ⟨Fin.cases false tail, ?_⟩
      simp [binaryValue, natBit, ht]; omega
    · refine ⟨Fin.cases true tail, ?_⟩
      simp [binaryValue, natBit, ht]; omega
theorem rangeBase_covers (width span value : Nat) (hlo : 2 ^ (width + 1) ≤ span + 1) (hhi : span + 1 ≤ 2 ^ (width + 2)) (hv : value ≤ span) : ∃ x : Bool × Assignment width, value = rangeBase width span x ∨ value = rangeBase width span x + 1 := by
  by_cases hl : value < 2 ^ (width + 1)
  · have hq : value / 2 < 2 ^ width := by
      simp only [Nat.pow_succ] at hl; omega
    obtain ⟨tail, ht⟩ := binaryValue_covers width (value / 2) hq; refine ⟨(false, tail), ?_⟩; simp [rangeBase, natBit, ht]; omega
  · have hc : span + 1 - 2 ^ (width + 1) ≤ value := by
      simp only [Nat.pow_succ] at hhi; omega
    have hu : value - (span + 1 - 2 ^ (width + 1)) < 2 ^ (width + 1) := by omega
    have hq : (value - (span + 1 - 2 ^ (width + 1))) / 2 < 2 ^ width := by
      simp only [Nat.pow_succ] at hu; omega
    obtain ⟨tail, ht⟩ := binaryValue_covers width _ hq; refine ⟨(true, tail), ?_⟩; simp [rangeBase, natBit, ht]; omega
def splitRegister (width : Nat) (x : Assignment (width + 1)) : Bool × Assignment width := (x 0, fun i => x i.succ)
theorem splitRegister_surjective (width : Nat) : ∀ x, ∃ y, splitRegister width y = x := by
  rintro ⟨top, tail⟩
  exact ⟨Fin.cases top tail, by simp [splitRegister]⟩
def population : (arity : Nat) → Assignment arity → Nat | 0, _ => 0 | arity + 1, x => natBit (x 0) + population arity (fun i => x i.succ)
def adjacentPenalty (population target : Int) : Int := (population - target) * (population - target - 1)
theorem adjacentPenalty_zero_iff (p t : Int) : adjacentPenalty p t = 0 ↔ p = t ∨ p = t + 1 := by simp only [adjacentPenalty, Int.mul_eq_zero]; omega
theorem population_positive_iff (arity : Nat) (x : Assignment arity) : 0 < population arity x ↔ disjunction arity x = true := by
  induction arity with
  | zero => simp [population, disjunction]
  | succ arity ih =>
    have ht := ih (fun i => x i.succ)
    cases hb : x 0 <;> cases hp : disjunction arity (fun i => x i.succ) <;>
      simp [population, disjunction, natBit, hb, hp] at ht ⊢ <;> omega
theorem population_bound (arity : Nat) (x : Assignment arity) : population arity x ≤ arity := by
  induction arity with
  | zero => simp [population]
  | succ arity ih =>
    have ht := ih (fun i => x i.succ)
    cases hb : x 0 <;> simp [population, natBit, hb] <;> omega
def populationFin (arity : Nat) (x : Assignment arity) : Fin (arity + 1) := ⟨population arity x, by have h := population_bound arity x; omega⟩
def weightedSum (m : Nat) (w : Fin m → Int) (s : Assignment m) : Int := sumFn m (fun i => w i * bit (s i))
def linearTermEval {n : Nat} (x : Assignment n) : LTerm n → Int | .constant value => value | .linear value i => value * bit (x i)
def affineEval {n : Nat} (a : Affine n) (x : Assignment n) : Int := (a.map (linearTermEval x)).sum
theorem affineEval_append {n : Nat} (a b : Affine n) (x : Assignment n) : affineEval (a ++ b) x = affineEval a x + affineEval b x := by simp [affineEval, List.sum_append]
theorem termsEval_append {n : Nat} (a b : List (QTerm n)) (x : Assignment n) : termsEval (a ++ b) x = termsEval a x + termsEval b x := by simp [termsEval, List.sum_append]
theorem multiplyLinearTerms_correct {n : Nat} (a b : LTerm n) (x : Assignment n) : termEval x (multiplyLinearTerms a b) = linearTermEval x a * linearTermEval x b := by
  cases a <;> cases b <;>
    simp [multiplyLinearTerms, termEval, linearTermEval, Int.mul_comm, Int.mul_left_comm]
theorem affineProduct_row {n : Nat} (a : LTerm n) (b : Affine n) (x : Assignment n) : termsEval (b.map (multiplyLinearTerms a)) x = linearTermEval x a * affineEval b x := by
  induction b with
  | nil => simp [termsEval, affineEval]
  | cons t ts ih =>
    change termEval x (multiplyLinearTerms a t) +
      termsEval (ts.map (multiplyLinearTerms a)) x =
      linearTermEval x a * (linearTermEval x t + affineEval ts x)
    rw [multiplyLinearTerms_correct, ih, Int.mul_add]
theorem affineProduct_eval {n : Nat} (a b : Affine n) (x : Assignment n) : termsEval (affineProduct a b) x = affineEval a x * affineEval b x := by
  induction a with
  | nil => simp [affineProduct, termsEval, affineEval]
  | cons t ts ih =>
    change termsEval (b.map (multiplyLinearTerms t) ++ affineProduct ts b) x =
      (linearTermEval x t + affineEval ts x) * affineEval b x
    rw [termsEval_append, affineProduct_row, ih, Int.add_mul]
theorem natBit_cast (b : Bool) : (natBit b : Int) = bit b := by
  cases b <;> rfl
theorem affineEval_cons {n : Nat} (t : LTerm n) (ts : Affine n) (x : Assignment n) : affineEval (t :: ts) x = linearTermEval x t + affineEval ts x := rfl
theorem populationAffine_correct {total : Nat} (arity : Nat) (embed : Fin arity → Fin total) (x : Assignment total) : affineEval (populationAffine arity embed) x = (population arity (fun i => x (embed i)) : Int) := by
  induction arity with
  | zero => rfl
  | succ arity ih =>
    simp only [populationAffine, affineEval_cons, linearTermEval, Int.one_mul]
    change bit (x (embed 0)) + affineEval (populationAffine arity (fun i => embed i.succ)) x =
      (natBit (x (embed 0)) : Int) + (population arity (fun i => x (embed i.succ)) : Int)
    rw [ih, natBit_cast]
theorem joinAssignment_input {arity aux : Nat} (x : Assignment arity) (s : Assignment aux) (i : Fin arity) : joinAssignment x s (inputIndex arity aux i) = x i := by simp [joinAssignment, inputIndex, i.isLt]
theorem joinAssignment_aux {arity aux : Nat} (x : Assignment arity) (s : Assignment aux) (i : Fin aux) : joinAssignment x s (auxIndex arity aux i) = s i := by
  have h : ¬ arity + i.val < arity := by omega
  simp [joinAssignment, auxIndex, h]
theorem reindex_term_eval {n m : Nat} (index : Fin n → Fin m) (t : QTerm n) (x : Assignment m) : termEval x (reindexTerm index t) = termEval (fun i => x (index i)) t := by
  cases t <;> rfl
theorem reindex_terms_eval {n m : Nat} (index : Fin n → Fin m) (ts : List (QTerm n)) (x : Assignment m) : termsEval (reindexTerms index ts) x = termsEval ts (fun i => x (index i)) := by
  unfold termsEval reindexTerms; rw [List.map_map]
  congr 1
  apply List.map_congr_left; intro t _; exact reindex_term_eval index t x
def populationPairs (n : Nat) (x : Assignment n) : Int := sumFn n (fun i => sumFn n (fun j => if i.val < j.val then bit (x i) * bit (x j) else 0))
theorem sumFn_left_mul (n : Nat) (v : Int) (f : Fin n → Int) : sumFn n (fun i => v * f i) = v * sumFn n f := by
  induction n with
  | zero => simp [sumFn]
  | succ n ih =>
    simp only [sumFn,List.ofFn_succ,List.sum_cons]
    have ht := ih (fun i => f i.succ)
    unfold sumFn at ht; rw [ht,Int.mul_add]
theorem population_int_sum (n : Nat) (x : Assignment n) : sumFn n (fun i => bit (x i)) = (population n x : Int) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [sumFn,List.ofFn_succ,List.sum_cons,population,Int.natCast_add]
    have ht := ih (fun i => x i.succ)
    unfold sumFn at ht; rw [ht,natBit_cast]
theorem population_pairs_succ (n : Nat) (x : Assignment (n+1)) : populationPairs (n+1) x = bit (x 0) * (population n (fun i => x i.succ) : Int) + populationPairs n (fun i => x i.succ) := by
  simp only [populationPairs,sumFn,List.ofFn_succ,List.sum_cons]
  simp only [Fin.val_zero,Fin.val_succ,Nat.lt_irrefl,Nat.not_lt_zero, Nat.zero_lt_succ,Nat.add_lt_add_iff_right,ite_true,ite_false, Int.zero_add]
  have hmul := sumFn_left_mul n (bit (x 0)) (fun i => bit (x i.succ))
  have hpop := population_int_sum n (fun i => x i.succ)
  unfold sumFn at hmul hpop; rw [hmul,hpop]
theorem population_pair_terms_eval {total : Nat} (n : Nat) (embed : Fin n → Fin total) (x : Assignment total) : termsEval (populationPairTerms n embed) x = populationPairs n (fun i => x (embed i)) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [populationPairTerms,termsEval_append,affineProduct_eval, populationAffine_correct,ih,population_pairs_succ]
    simp [affineEval,linearTermEval]
theorem population_pairs_twice (n : Nat) (x : Assignment n) : 2 * populationPairs n x = (population n x : Int) * ((population n x : Int)-1) := by
  induction n with
  | zero => simp [populationPairs,sumFn,population]
  | succ n ih =>
    have ht := ih (fun i => x i.succ)
    rw [population_pairs_succ]
    cases hb : x 0 <;>
      simp [population,natBit,bit,hb,Int.mul_add,Int.add_mul,Int.mul_sub] at ht ⊢ <;> omega
theorem population_pairs_choose_two (n : Nat) (x : Assignment n) : populationPairs n x = (population n x : Int)*((population n x : Int)-1)/2 := by
  have h := population_pairs_twice n x; omega
theorem weighted_affine_eval {total : Nat} (m : Nat) (w : Fin m → Int) (embed : Fin m → Fin total) (x : Assignment total) : affineEval (weightedAffine m w embed) x = sumFn m (fun i => w i * bit (x (embed i))) := by
  induction m with
  | zero => rfl
  | succ m ih =>
    simp only [weightedAffine,affineEval_cons,linearTermEval, sumFn,List.ofFn_succ,List.sum_cons]
    have ht := ih (fun i => w i.succ) (fun i => embed i.succ)
    unfold sumFn at ht; rw [ht]
def olderKSatPopulationEnergy (n m : Nat) (w : Fin m → Int) (auxiliary : List (QTerm m)) (offset p : Int) (s : Assignment m) : Int := (1-(n : Int)+sumFn m (fun i => w i * bit (s i))) * p + p*(p-1)/2 + termsEval auxiliary s + offset
theorem older_k_sat_qubo_population (n m : Nat) (w : Fin m → Int) (auxiliary : List (QTerm m)) (offset : Int) (x : Assignment n) (s : Assignment m) : (olderKSatQubo n m w auxiliary offset).eval (joinAssignment x s) = olderKSatPopulationEnergy n m w auxiliary offset (population n x : Int) s := by
  simp only [olderKSatQubo,termsCompile_correct,olderKSatTerms,termsEval_append, affineProduct_eval,affineEval_append,weighted_affine_eval,populationAffine_correct, population_pair_terms_eval,reindex_terms_eval, joinAssignment_input,joinAssignment_aux]
  simp only [affineEval,linearTermEval,termsEval,List.map_cons,List.map_nil, List.sum_cons,List.sum_nil,Int.add_zero]
  rw [population_pairs_choose_two]; rfl
def weightedPairs (m : Nat) (w : Fin m → Int) (s : Assignment m) : Int := sumFn m (fun i => sumFn m (fun j => if i.val < j.val then w i * w j * bit (s i) * bit (s j) else 0))
def weightedSquares (m : Nat) (w : Fin m → Int) (s : Assignment m) : Int := sumFn m (fun i => w i * w i * bit (s i))
theorem weighted_sum_succ (m : Nat) (w : Fin (m+1) → Int) (s : Assignment (m+1)) : weightedSum (m+1) w s = w 0 * bit (s 0) + weightedSum m (fun i => w i.succ) (fun i => s i.succ) := by simp [weightedSum,sumFn,List.ofFn_succ]
theorem weighted_squares_succ (m : Nat) (w : Fin (m+1) → Int) (s : Assignment (m+1)) : weightedSquares (m+1) w s = w 0 * w 0 * bit (s 0) + weightedSquares m (fun i => w i.succ) (fun i => s i.succ) := by simp [weightedSquares,sumFn,List.ofFn_succ]
theorem weighted_pairs_succ (m : Nat) (w : Fin (m+1) → Int) (s : Assignment (m+1)) : weightedPairs (m+1) w s = w 0 * bit (s 0) * weightedSum m (fun i => w i.succ) (fun i => s i.succ) + weightedPairs m (fun i => w i.succ) (fun i => s i.succ) := by
  simp only [weightedPairs,sumFn,List.ofFn_succ,List.sum_cons]
  simp only [Fin.val_zero,Fin.val_succ,Nat.lt_irrefl,Nat.not_lt_zero, Nat.zero_lt_succ,Nat.add_lt_add_iff_right,ite_true,ite_false, Int.zero_add]
  have hmul := sumFn_left_mul m (w 0 * bit (s 0))
    (fun i => w i.succ * bit (s i.succ))
  unfold sumFn at hmul; simp only [Int.mul_assoc,Int.mul_left_comm,Int.mul_comm] at hmul ⊢; rw [hmul]; rfl
theorem weighted_pairs_twice (m : Nat) (w : Fin m → Int) (s : Assignment m) : 2 * weightedPairs m w s = weightedSum m w s * weightedSum m w s - weightedSquares m w s := by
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
theorem weighted_pair_terms_eval {total : Nat} (m : Nat) (w : Fin m → Int) (embed : Fin m → Fin total) (z : Assignment total) : termsEval (weightedPairTerms m w embed) z = weightedPairs m w (fun i => z (embed i)) := by
  induction m with
  | zero => rfl
  | succ m ih =>
    rw [weightedPairTerms,termsEval_append,affineProduct_eval, weighted_affine_eval,ih,weighted_pairs_succ]
    simp [affineEval,linearTermEval,weightedSum]
theorem older_auxiliary_linear_eval {total : Nat} (n : Int) (m : Nat) (w : Fin m → Int) (embed : Fin m → Fin total) (z : Assignment total) : termsEval (olderAuxiliaryLinear n m w embed) z = sumFn m (fun i => (w i*(w i-(2*n-1))/2)*bit (z (embed i))) := by
  induction m with
  | zero => rfl
  | succ m ih =>
    simp only [olderAuxiliaryLinear,termsEval,List.map_cons,List.sum_cons, termEval,sumFn,List.ofFn_succ]
    have ht := ih (fun i => w i.succ) (fun i => embed i.succ)
    unfold termsEval sumFn at ht; rw [ht]
theorem integer_adjacent_coefficient_even (w n : Int) : 2 * (w * (w-(2*n-1)) / 2) = w * (w-(2*n-1)) := by
  have hodd : (2*n-1)%2 = 1 := by omega
  have hrem : w % 2 = 0 ∨ w % 2 = 1 := by omega
  have heven : (w*(w-(2*n-1)))%2 = 0 := by
    rw [Int.mul_emod,Int.sub_emod,hodd]
    rcases hrem with hr | hr <;> rw [hr] <;> decide
  have h := Int.ediv_mul_add_emod (w*(w-(2*n-1))) 2; omega
theorem older_auxiliary_linear_twice (n : Int) (m : Nat) (w : Fin m → Int) (s : Assignment m) : 2*sumFn m (fun i => (w i*(w i-(2*n-1))/2)*bit (s i)) = weightedSquares m w s - (2*n-1)*weightedSum m w s := by
  induction m with
  | zero => simp [sumFn,weightedSquares,weightedSum]
  | succ m ih =>
    have ht := ih (fun i => w i.succ) (fun i => s i.succ)
    simp only [sumFn,List.ofFn_succ,List.sum_cons, weighted_squares_succ,weighted_sum_succ,Int.mul_add]
    unfold sumFn at ht; have he := integer_adjacent_coefficient_even (w 0) n
    have he' := congrArg (fun t : Int => t*bit (s 0)) he
    simp only [Int.mul_sub,Int.sub_mul,Int.mul_assoc,Int.mul_left_comm, Int.mul_comm] at he' ht ⊢
    omega
theorem older_auxiliary_terms_twice (n m : Nat) (w : Fin m → Int) (s : Assignment m) : 2*termsEval (olderAuxiliaryTerms n m w) s = weightedSum m w s * weightedSum m w s - (2*(n : Int)-1)*weightedSum m w s := by
  simp only [olderAuxiliaryTerms,termsEval_append,older_auxiliary_linear_eval, weighted_pair_terms_eval,Int.mul_add,id_eq]
  change 2*sumFn m (fun i => (w i*(w i-(2*(n : Int)-1))/2)*bit (s i)) +
    2*weightedPairs m w s =
    weightedSum m w s * weightedSum m w s - (2*(n : Int)-1)*weightedSum m w s
  have hl := older_auxiliary_linear_twice (n : Int) m w s; have hp := weighted_pairs_twice m w s; omega
theorem integer_choose_two_twice (p : Int) : 2*(p*(p-1)/2) = p*(p-1) := by
  have he := integer_adjacent_coefficient_even p 1
  simpa using he
theorem older_population_energy_twice (n m : Nat) (w : Fin m → Int) (p : Int) (s : Assignment m) : 2*olderKSatPopulationEnergy n m w (olderAuxiliaryTerms n m w) ((n : Int)*((n : Int)-1)/2) p s = adjacentPenalty p ((n : Int)-1-weightedSum m w s) := by
  have hl := older_auxiliary_terms_twice n m w s; have hp := integer_choose_two_twice p; have hn := integer_choose_two_twice (n : Int); unfold olderKSatPopulationEnergy adjacentPenalty
  change 2*((1-(n : Int)+weightedSum m w s)*p + p*(p-1)/2 + termsEval (olderAuxiliaryTerms n m w) s + (n : Int)*((n : Int)-1)/2) =
    (p-((n : Int)-1-weightedSum m w s))*
      (p-((n : Int)-1-weightedSum m w s)-1)
  simp only [Int.two_mul,Int.add_mul,Int.mul_add,Int.sub_mul,Int.mul_sub, Int.mul_one,Int.one_mul] at hl hp hn ⊢
  simp only [Int.mul_comm] at hl hp hn ⊢; omega
theorem older_general_qubo_twice (n m : Nat) (w : Fin m → Int) (x : Assignment n) (s : Assignment m) : 2*(olderKSatQubo n m w (olderAuxiliaryTerms n m w) ((n : Int)*((n : Int)-1)/2)).eval (joinAssignment x s) = adjacentPenalty (population n x : Int) ((n : Int)-1-weightedSum m w s) := by rw [older_k_sat_qubo_population,older_population_energy_twice]
theorem adjacentPenalty_nonnegative (p t : Int) : 0 ≤ adjacentPenalty p t := by
  unfold adjacentPenalty
  by_cases h : 0 ≤ p - t
  · by_cases hz : p - t = 0
    · simp [hz]
    · exact Int.mul_nonneg h (by omega)
  · exact Int.mul_nonneg_of_nonpos_of_nonpos (by omega) (by omega)
theorem older_general_qubo_nonnegative (n m : Nat) (w : Fin m → Int) (x : Assignment n) (s : Assignment m) : 0 ≤ (olderKSatQubo n m w (olderAuxiliaryTerms n m w) ((n : Int)*((n : Int)-1)/2)).eval (joinAssignment x s) := by
  have he := older_general_qubo_twice n m w x s; have hn := adjacentPenalty_nonnegative (population n x : Int)
    ((n : Int)-1-weightedSum m w s)
  omega
theorem older_general_realizes_cost (n m : Nat) (w : Fin m → Int) (hbound : ∀ s : Assignment m, weightedSum m w s ≤ (n : Int)-2) (hmax : ∃ s : Assignment m, weightedSum m w s = (n : Int)-2) (hcover : ∀ p : Fin (n+1), 0 < p.val → ∃ s : Assignment m, (p.val : Int) = (n : Int)-1-weightedSum m w s ∨ (p.val : Int) = (n : Int)-weightedSum m w s) : RealizesCost (fun (x : Assignment n) (s : Assignment m) => (olderKSatQubo n m w (olderAuxiliaryTerms n m w) ((n : Int)*((n : Int)-1)/2)).eval (joinAssignment x s)) (fun x => if disjunction n x then 0 else 1) := by
  have hz : ∀ (x : Assignment n) (s : Assignment m), (olderKSatQubo n m w (olderAuxiliaryTerms n m w) ((n : Int)*((n : Int)-1)/2)).eval (joinAssignment x s) = 0 → disjunction n x = true := by
    intro x s he; have hh := older_general_qubo_twice n m w x s; rw [he] at hh; have hh' : adjacentPenalty (population n x : Int)
        ((n : Int)-1-weightedSum m w s) = 0 := by omega
    have hr := (adjacentPenalty_zero_iff _ _).mp hh'; have hb := hbound s
    have hp : 0 < population n x := by omega
    exact (population_positive_iff n x).mp hp
  refine ⟨?_,?_⟩
  · intro x s
    have hn := older_general_qubo_nonnegative n m w x s
    cases hx : disjunction n x
    · have hne : (olderKSatQubo n m w (olderAuxiliaryTerms n m w)
          ((n : Int)*((n : Int)-1)/2)).eval (joinAssignment x s) ≠ 0 := by
        intro he; have := hz x s he; simp [hx] at this
      omega
    · simpa [hx] using hn
  · intro x
    cases hx : disjunction n x
    · obtain ⟨s,hs⟩ := hmax
      refine ⟨s,?_⟩
      have hp : population n x = 0 := by
        have hb := population_positive_iff n x; simp [hx] at hb; omega
      have he := older_general_qubo_twice n m w x s; rw [hp,hs] at he
      have ht : (n : Int)-1-((n : Int)-2) = 1 := by omega
      rw [ht] at he; simp [adjacentPenalty] at he
      simpa [hx] using (by omega : _ = (1 : Int))
    · have hp := (population_positive_iff n x).mpr hx
      obtain ⟨s,hs⟩ := hcover (populationFin n x) hp; refine ⟨s,?_⟩; have hr : adjacentPenalty (population n x : Int)
          ((n : Int)-1-weightedSum m w s) = 0 := by
        apply (adjacentPenalty_zero_iff _ _).mpr
        rcases hs with hs | hs
        · exact Or.inl hs
        · exact Or.inr (by simp only [populationFin] at hs; omega)
      have he := older_general_qubo_twice n m w x s; rw [hr] at he
      simpa [hx] using (by omega : _ = (0 : Int))
theorem binary_weights_sum (m : Nat) (s : Assignment m) : weightedSum m (binaryWeights m) s = (binaryValue m s : Int) := by
  induction m with
  | zero => rfl
  | succ m ih =>
    rw [weighted_sum_succ]; simp only [binaryWeights,Fin.cases_zero,Fin.cases_succ,Int.one_mul]
    have ht := ih (fun i => s i.succ)
    change bit (s 0) +
      sumFn m (fun i => 2*binaryWeights m i*bit (s i.succ)) =
      (binaryValue (m+1) s : Int)
    simp only [Int.mul_assoc]; rw [sumFn_left_mul]
    change bit (s 0) + 2*weightedSum m (binaryWeights m) (fun i => s i.succ) = _
    rw [ht]; simp [binaryValue,natBit_cast]
theorem older_range_weights_sum (span m : Nat) (s : Assignment (m+1)) : weightedSum (m+1) (olderRangeWeights span (m+1)) s = (rangeBase m span (splitRegister m s) : Int) := by
  rw [weighted_sum_succ]; simp only [olderRangeWeights,Fin.cases_zero,Fin.cases_succ]; change ((span+1-2^(m+1) : Nat) : Int)*bit (s 0) +
    sumFn m (fun i => 2*binaryWeights m i*bit (s i.succ)) = _
  simp only [Int.mul_assoc]; rw [sumFn_left_mul]; change ((span+1-2^(m+1) : Nat) : Int)*bit (s 0) +
    2*weightedSum m (binaryWeights m) (fun i => s i.succ) = _
  rw [binary_weights_sum]; simp [rangeBase,splitRegister,natBit_cast]; omega
theorem weighted_sum_complement (m : Nat) (w : Fin m → Int) (s : Assignment m) : weightedSum m w (fun i => !(s i)) = weightedSum m w (fun _ => true) - weightedSum m w s := by
  induction m with
  | zero => rfl
  | succ m ih =>
    have ht := ih (fun i => w i.succ) (fun i => s i.succ)
    simp only [weighted_sum_succ]
    cases s 0 <;> simp [bit] <;> omega
theorem binary_value_all_true (m : Nat) : binaryValue m (fun _ => true) + 1 = 2^m := by
  induction m with
  | zero => rfl
  | succ m ih =>
    change 1+2*binaryValue m (fun _ => true)+1 = 2^(m+1)
    rw [Nat.pow_succ]; omega
theorem older_range_weights_total (span m : Nat) (hlo : 2^(m+1) ≤ span+1) : weightedSum (m+1) (olderRangeWeights span (m+1)) (fun _ => true) = (span : Int)-1 := by
  rw [older_range_weights_sum]; have hb := binary_value_all_true m; simp [rangeBase,splitRegister,natBit,Nat.pow_succ] at ⊢; simp only [Nat.pow_succ] at hlo; omega
theorem older_range_general_realizes_cost (n m : Nat) (hn : 3 ≤ n) (hw : (n-1).log2 = m+1) : RealizesCost (fun (x : Assignment n) (s : Assignment (m+1)) => (olderKSatQubo n (m+1) (olderRangeWeights (n-1) (m+1)) (olderAuxiliaryTerms n (m+1) (olderRangeWeights (n-1) (m+1))) ((n : Int)*((n : Int)-1)/2)).eval (joinAssignment x s)) (fun x => if disjunction n x then 0 else 1) := by
  obtain ⟨hl,hu⟩ := log2_power_bracket (n-1) (by omega)
  rw [hw] at hl hu
  have hlo : 2^(m+1) ≤ (n-1)+1 := by omega
  have hhi : (n-1)+1 ≤ 2^(m+2) := by
    simp only [Nat.pow_succ] at hu ⊢; omega
  apply older_general_realizes_cost
  · intro s
    rw [older_range_weights_sum]; have hb := rangeBase_bound m (n-1) hlo (splitRegister m s); omega
  · refine ⟨fun _ => true,?_⟩
    rw [older_range_weights_total (n-1) m hlo]; omega
  · intro p hp
    obtain ⟨s,hs⟩ := rangeBase_covers m (n-1) (p.val-1) hlo hhi (by have h := p.isLt; omega)
    obtain ⟨s',hs'⟩ := splitRegister_surjective m s
    refine ⟨fun i => !(s' i),?_⟩
    rw [weighted_sum_complement,older_range_weights_total (n-1) m hlo, older_range_weights_sum,hs']
    rcases hs with hs | hs
    · apply Or.inl
      omega
    · apply Or.inr
      omega
theorem older_general_clause_realizes_cost (n : Nat) (hn : 3 ≤ n) : RealizesCost (fun (x : Assignment n) (s : Assignment (n-1).log2) => (olderGeneralClauseQubo n).eval (joinAssignment x s)) (fun x => if disjunction n x then 0 else 1) := by
  have hm : 0 < (n-1).log2 := by
    rw [Nat.log2_def,ite_eq_left (by omega)]
    omega
  unfold olderGeneralClauseQubo
  cases hw : (n-1).log2 with
  | zero => omega
  | succ m =>
    exact older_range_general_realizes_cost n m hn hw
theorem small_disjunction_eval (n : Nat) (hn : n ≤ 2) (x : Assignment n) (s : Assignment (n-1).log2) : (smallDisjunctionQubo n).eval (joinAssignment x s) = if disjunction n x then 0 else 1 := by
  have hcases : n=0 ∨ n=1 ∨ n=2 := by omega
  rcases hcases with h | h | h <;> subst n
  · simp [smallDisjunctionQubo,Quadratic.eval,disjunction]
  · cases hx : x 0 <;> simp [smallDisjunctionQubo,Quadratic.eval,joinAssignment,
      disjunction,List.ofFn_succ,bit,hx]
  · cases hx : x 0 <;> cases hy : x 1 <;>
      simp [smallDisjunctionQubo,Quadratic.eval,joinAssignment,disjunction, List.ofFn_succ,bit,hx,hy]
theorem small_disjunction_unit_cost (n : Nat) (hn : n ≤ 2) : RealizesCost (fun (x : Assignment n) (s : Assignment (n-1).log2) => (smallDisjunctionQubo n).eval (joinAssignment x s)) (fun x => if disjunction n x then 0 else 1) := by
  refine ⟨?_,?_⟩
  · intro x s
    simpa only [small_disjunction_eval n hn] using (Int.le_refl (if disjunction n x then 0 else 1))
  · intro x; exact ⟨(fun _ => false),small_disjunction_eval n hn x _⟩
theorem optimal_disjunction_unit_cost (n : Nat) : RealizesCost (fun (x : Assignment n) (s : Assignment (n-1).log2) => (optimalDisjunctionQubo n).eval (joinAssignment x s)) (fun x => if disjunction n x then 0 else 1) := by
  by_cases hn : 3 ≤ n
  · simpa only [optimalDisjunctionQubo,hn,ite_true] using older_general_clause_realizes_cost n hn
  · simpa only [optimalDisjunctionQubo,hn,ite_false] using small_disjunction_unit_cost n (by omega)
def optimalSignedClauseQubo (n : Nat) (flags : Assignment n) : Quadratic (n+(n-1).log2) := flipInputQubo n (n-1).log2 flags (optimalDisjunctionQubo n)
theorem optimal_signed_clause_unit_cost (n : Nat) (flags : Assignment n) : RealizesCost (fun (x : Assignment n) (s : Assignment (n-1).log2) => (optimalSignedClauseQubo n flags).eval (joinAssignment x s)) (fun x => if disjunction n (clauseLiteralAssignment flags x) then 0 else 1) := by
  exact flip_input_realizes_cost n (n-1).log2 flags (optimalDisjunctionQubo n)
    (fun x => if disjunction n x then 0 else 1) (optimal_disjunction_unit_cost n)
def indexedClauseInput {n : Nat} (cs : List (IndexedClauseLiteral n)) (x : Assignment n) : Assignment cs.length := fun i => x (cs.get i).input
def indexedClauseFlags {n : Nat} (cs : List (IndexedClauseLiteral n)) : Assignment cs.length := fun i => (cs.get i).negated
def indexedClauseHolds {n : Nat} (cs : List (IndexedClauseLiteral n)) (x : Assignment n) : Bool := disjunction cs.length (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x))
def indexedClauseWires {n : Nat} (cs : List (IndexedClauseLiteral n)) : Fin (cs.length+indexedClauseAuxiliaryCount cs) → Fin (n+indexedClauseAuxiliaryCount cs) :=
  fun i =>
    if h : i.val < cs.length then
      inputIndex n (indexedClauseAuxiliaryCount cs) (cs.get ⟨i.val,h⟩).input
    else
      auxIndex n (indexedClauseAuxiliaryCount cs)
        ⟨i.val-cs.length,by have hi := i.isLt; omega⟩
def indexedClauseQubo {n : Nat} (cs : List (IndexedClauseLiteral n)) : Quadratic (n+indexedClauseAuxiliaryCount cs) := termsCompile (reindexTerms (indexedClauseWires cs) (quadraticTermList (optimalSignedClauseQubo cs.length (indexedClauseFlags cs))))
theorem indexed_clause_wires_assignment {n : Nat} (cs : List (IndexedClauseLiteral n)) (x : Assignment n) (s : Assignment (indexedClauseAuxiliaryCount cs)) : (fun i => joinAssignment x s (indexedClauseWires cs i)) = joinAssignment (indexedClauseInput cs x) s := by
  funext i
  by_cases hi : i.val < cs.length
  · simp [indexedClauseWires,hi,joinAssignment,indexedClauseInput,inputIndex]
  · have hn : ¬ n+(i.val-cs.length) < n := by omega
    simp [indexedClauseWires,hi,joinAssignment,auxIndex,hn]
theorem indexed_clause_qubo_eval {n : Nat} (cs : List (IndexedClauseLiteral n)) (x : Assignment n) (s : Assignment (indexedClauseAuxiliaryCount cs)) : (indexedClauseQubo cs).eval (joinAssignment x s) = (optimalSignedClauseQubo cs.length (indexedClauseFlags cs)).eval (joinAssignment (indexedClauseInput cs x) s) := by
  rw [indexedClauseQubo,termsCompile_correct,reindex_terms_eval, indexed_clause_wires_assignment,quadratic_term_list_eval]
theorem indexed_clause_unit_cost {n : Nat} (cs : List (IndexedClauseLiteral n)) : RealizesCost (fun (x : Assignment n) (s : Assignment (indexedClauseAuxiliaryCount cs)) => (indexedClauseQubo cs).eval (joinAssignment x s)) (fun x => if indexedClauseHolds cs x then 0 else 1) := by
  have hc := optimal_signed_clause_unit_cost cs.length (indexedClauseFlags cs); refine ⟨?_,?_⟩
  · intro x s
    rw [indexed_clause_qubo_eval]; exact hc.lower_bound (indexedClauseInput cs x) s
  · intro x
    obtain ⟨s,hs⟩ := hc.attained (indexedClauseInput cs x)
    exact ⟨s,by rw [indexed_clause_qubo_eval]; exact hs⟩
structure WeightedIndexedClause (n : Nat) where
  literals : List (IndexedClauseLiteral n)
  weight : Int
abbrev indexedFamilyAuxiliaryCount {n : Nat} (cs : List (WeightedIndexedClause n)) : Nat := match cs with | [] => 0 | c::cs => indexedClauseAuxiliaryCount c.literals + indexedFamilyAuxiliaryCount cs
theorem join_assignment_split (n m : Nat) (s : Assignment (n+m)) : joinAssignment (fun i => s (inputIndex n m i)) (fun i => s (auxIndex n m i)) = s := by
  funext i
  by_cases hi : i.val < n
  · simp [joinAssignment,hi,inputIndex]
  · simp only [joinAssignment,hi,dite_false,auxIndex]
    apply congrArg s; apply Fin.ext; change n+(i.val-n) = i.val; omega
def scaleTerm {n : Nat} (weight : Int) : QTerm n → QTerm n | .constant v => .constant (weight * v) | .linear v i => .linear (weight * v) i | .product v i j => .product (weight * v) i j
def scaleTerms {n : Nat} (weight : Int) (ts : List (QTerm n)) : List (QTerm n) := ts.map (scaleTerm weight)
def familyLeftWires (n m k : Nat) : Fin (n+m) → Fin (n+(m+k)) := fun i => ⟨i.val,by have hi := i.isLt; omega⟩
def familyTailWires (n m k : Nat) : Fin (n+k) → Fin (n+(m+k)) :=
  fun i => if h : i.val < n then ⟨i.val,by omega⟩ else
    ⟨i.val+m,by have hi := i.isLt; omega⟩
def indexedFamilyTerms {n : Nat} : (cs : List (WeightedIndexedClause n)) → List (QTerm (n+indexedFamilyAuxiliaryCount cs)) | [] => [] | c::cs => reindexTerms (familyLeftWires n (indexedClauseAuxiliaryCount c.literals) (indexedFamilyAuxiliaryCount cs)) (scaleTerms c.weight (quadraticTermList (indexedClauseQubo c.literals))) ++ reindexTerms (familyTailWires n (indexedClauseAuxiliaryCount c.literals) (indexedFamilyAuxiliaryCount cs)) (indexedFamilyTerms cs)
def indexedFamilyQubo {n : Nat} (cs : List (WeightedIndexedClause n)) : Quadratic (n+indexedFamilyAuxiliaryCount cs) := termsCompile (indexedFamilyTerms cs)
def indexedFamilyCost {n : Nat} (cs : List (WeightedIndexedClause n)) (x : Assignment n) : Int := (cs.map (fun c => c.weight*(if indexedClauseHolds c.literals x then 0 else 1))).sum
theorem indexed_family_cost_cons {n : Nat} (c : WeightedIndexedClause n) (cs : List (WeightedIndexedClause n)) (x : Assignment n) : indexedFamilyCost (c::cs) x = c.weight*(if indexedClauseHolds c.literals x then 0 else 1)+indexedFamilyCost cs x := by rfl
theorem scale_term_eval {n : Nat} (weight : Int) (t : QTerm n) (x : Assignment n) : termEval x (scaleTerm weight t) = weight * termEval x t := by
  cases t <;> simp [scaleTerm,termEval,Int.mul_assoc]
theorem scale_terms_eval {n : Nat} (weight : Int) (ts : List (QTerm n)) (x : Assignment n) : termsEval (scaleTerms weight ts) x = weight * termsEval ts x := by
  induction ts with
  | nil => simp [scaleTerms,termsEval]
  | cons t ts ih =>
    simp only [scaleTerms,termsEval,List.map_cons,List.sum_cons] at *; rw [scale_term_eval,ih,Int.mul_add]
theorem family_left_wires_assignment (n m k : Nat) (x : Assignment n) (s : Assignment m) (t : Assignment k) : (fun i => joinAssignment x (joinAssignment s t) (familyLeftWires n m k i)) = joinAssignment x s := by
  funext i
  by_cases hi : i.val < n
  · simp [familyLeftWires,joinAssignment,hi]
  · have hin : i.val-n < m := by have hb := i.isLt; omega
    simp [familyLeftWires,joinAssignment,hi,hin]
theorem family_tail_wires_assignment (n m k : Nat) (x : Assignment n) (s : Assignment m) (t : Assignment k) : (fun i => joinAssignment x (joinAssignment s t) (familyTailWires n m k i)) = joinAssignment x t := by
  funext i
  by_cases hi : i.val < n
  · simp [familyTailWires,joinAssignment,hi]
  · have hg : ¬ i.val+m < n := by omega
    have hin : ¬ i.val+m-n < m := by omega
    have he : i.val+m-n-m = i.val-n := by omega
    simp [familyTailWires,joinAssignment,hi,hg,hin,he]
theorem indexed_family_terms_join {n : Nat} (c : WeightedIndexedClause n) (cs : List (WeightedIndexedClause n)) (x : Assignment n) (s : Assignment (indexedClauseAuxiliaryCount c.literals)) (t : Assignment (indexedFamilyAuxiliaryCount cs)) : termsEval (indexedFamilyTerms (c::cs)) (joinAssignment x (joinAssignment s t)) = c.weight*(indexedClauseQubo c.literals).eval (joinAssignment x s) + termsEval (indexedFamilyTerms cs) (joinAssignment x t) := by
  rw [indexedFamilyTerms,termsEval_append,reindex_terms_eval,reindex_terms_eval, family_left_wires_assignment,family_tail_wires_assignment, scale_terms_eval,quadratic_term_list_eval]
theorem indexed_family_weighted_cost {n : Nat} (cs : List (WeightedIndexedClause n)) (hw : ∀ c ∈ cs, 0 ≤ c.weight) : RealizesCost (fun (x : Assignment n) (s : Assignment (indexedFamilyAuxiliaryCount cs)) => (indexedFamilyQubo cs).eval (joinAssignment x s)) (indexedFamilyCost cs) := by
  induction cs with
  | nil =>
    refine ⟨?_,?_⟩
    · intro x s; simp [indexedFamilyQubo,indexedFamilyTerms,termsCompile_correct,termsEval,indexedFamilyCost]
    · intro x; exact ⟨(fun _ => false),by
        simp [indexedFamilyQubo,indexedFamilyTerms,termsCompile_correct,termsEval,indexedFamilyCost]⟩
  | cons c cs ih =>
    have hc : 0 ≤ c.weight := hw c (by simp)
    have ht : ∀ d ∈ cs, 0 ≤ d.weight := by intro d hd; exact hw d (by simp [hd])
    have htail := ih ht; have hhead := indexed_clause_unit_cost c.literals; refine ⟨?_,?_⟩
    · intro x s
      let a : Assignment (indexedClauseAuxiliaryCount c.literals) :=
        fun i => s (inputIndex (indexedClauseAuxiliaryCount c.literals) (indexedFamilyAuxiliaryCount cs) i)
      let b : Assignment (indexedFamilyAuxiliaryCount cs) :=
        fun i => s (auxIndex (indexedClauseAuxiliaryCount c.literals) (indexedFamilyAuxiliaryCount cs) i)
      have hs : joinAssignment a b = s := join_assignment_split _ _ s; have hh := Int.mul_le_mul_of_nonneg_left (hhead.lower_bound x a) hc; have hh' := htail.lower_bound x b
      rw [indexedFamilyQubo,termsCompile_correct,← hs, indexed_family_terms_join,indexed_family_cost_cons]
      rw [indexedFamilyQubo,termsCompile_correct] at hh'; omega
    · intro x
      obtain ⟨a,ha⟩ := hhead.attained x; obtain ⟨b,hb⟩ := htail.attained x; refine ⟨joinAssignment a b,?_⟩
      rw [indexedFamilyQubo,termsCompile_correct,indexed_family_terms_join, indexed_family_cost_cons,ha]
      rw [indexedFamilyQubo,termsCompile_correct] at hb; rw [hb]
def realBit (b : Bool) : ℝ := if b then 1 else 0
def realBoolVector {n : Nat} (x : Fin n → Bool) : Fin n → ℝ := fun i => realBit (x i)
noncomputable def realQuadraticMatrix {n : Nat} (Q : Fin n → Fin n → ℝ) (x : Fin n → ℝ) : ℝ := ∑ i, ∑ j, x i * Q i j * x j
noncomputable def realBoolMatrixEnergy {n : Nat} (Q : Fin n → Fin n → ℝ) (x : Fin n → Bool) : ℝ := realQuadraticMatrix Q (realBoolVector x)
abbrev RealBooleanDegreeAssignment (n : Nat) := Fin n → Bool
def realBooleanDegreeJoin {n m : Nat} (x : RealBooleanDegreeAssignment n) (a : RealBooleanDegreeAssignment m) (i : Fin (n+m)) : Bool := if h : i.val<n then x ⟨i.val,h⟩ else a ⟨i.val-n,by omega⟩
structure RealRealizesCost {X A : Type} (energy : X → A → ℝ) (cost : X → ℝ) : Prop where
  lower_bound : ∀ x a, cost x≤energy x a
  attained : ∀ x, ∃ a, energy x a=cost x
noncomputable def realIntegerQuadraticMatrix {n : Nat} (q : Quadratic n) : Fin n → Fin n → ℝ := fun i j => if i=j then (q.linear i : ℝ) else if i<j then (q.pair i j : ℝ) else 0
theorem real_cast_int_le_iff (z w : Int) : (z : ℝ)≤(w : ℝ) ↔ z≤w :=
  Int.cast_le
noncomputable def realJoinedIntegerMatrixEnergy {n m : Nat} (q : Quadratic (n+m)) (x : Assignment n) (a : Assignment m) : ℝ := (q.constant : ℝ)+realBoolMatrixEnergy (realIntegerQuadraticMatrix q) (realBooleanDegreeJoin x a)
theorem real_cast_int_bit (b : Bool) : (bit b : ℝ)=realBit b := by
  cases b <;> simp [bit,realBit]
theorem real_cast_int_sum_fn (n : Nat) (f : Fin n → Int) : ((List.ofFn f).sum : ℝ)=∑ i, (f i : ℝ) := by rw [List.sum_ofFn,Int.cast_sum]
noncomputable def realIntegerQuadraticEnergy {n : Nat} (q : Quadratic n) (x : Assignment n) : ℝ := (q.constant : ℝ)+(∑ i, (q.linear i : ℝ)*realBit (x i))+ ∑ i, ∑ j, if i.val<j.val then (q.pair i j : ℝ)*realBit (x i)*realBit (x j) else 0
theorem real_integer_quadratic_energy {n : Nat} (q : Quadratic n) (x : Assignment n) : realIntegerQuadraticEnergy q x=(q.eval x : ℝ) := by
  simp only [realIntegerQuadraticEnergy,Quadratic.eval,Int.cast_add, real_cast_int_sum_fn,Int.cast_mul,real_cast_int_bit,apply_ite,Int.cast_zero]
theorem real_quadratic_matrix_diagonal_and_pairs {n : Nat} (Q : Fin n → Fin n → ℝ) (x : Fin n → ℝ) : realQuadraticMatrix Q x= (∑ i, x i * Q i i * x i)+ ∑ i, ∑ j, if i<j then x i * (Q i j+Q j i) * x j else 0 := by
  let f : Fin n → Fin n → ℝ := fun i j => x i * Q i j * x j
  have partition : ∀ i j, f i j=(if i=j then f i j else 0)+ (if i<j then f i j else 0)+(if j<i then f i j else 0) := by
    intro i j
    rcases lt_trichotomy i j with h | h | h
    · have hij : i≠j := ne_of_lt h
      have hnot : ¬j<i := not_lt_of_ge (le_of_lt h); simp only [hij,h,hnot,ite_true,ite_false,zero_add,add_zero]
    · subst j
      simp
    · have hij : i≠j := Ne.symm (ne_of_lt h)
      have hnot : ¬i<j := not_lt_of_ge (le_of_lt h); simp only [hij,h,hnot,ite_true,ite_false,zero_add,add_zero]
  have split_sum : realQuadraticMatrix Q x= (∑ i, f i i)+(∑ i, ∑ j, if i<j then f i j else 0)+ (∑ i, ∑ j, if j<i then f i j else 0) := by
    unfold realQuadraticMatrix
    calc
      (∑ i, ∑ j, x i * Q i j * x j)=
          ∑ i, ∑ j, ((if i=j then f i j else 0)+
            (if i<j then f i j else 0)+(if j<i then f i j else 0)) := by
        apply Finset.sum_congr rfl; intro i _; apply Finset.sum_congr rfl; intro j _; exact partition i j
      _ = _ := by simp only [Finset.sum_add_distrib,Finset.sum_ite_eq,Finset.mem_univ,ite_true]
  have flipped : (∑ i, ∑ j, if j<i then f i j else 0)= ∑ i, ∑ j, if i<j then x i * Q j i * x j else 0 := by
    rw [Finset.sum_comm]; apply Finset.sum_congr rfl; intro i _; apply Finset.sum_congr rfl; intro j _
    by_cases h : i<j
    · simp only [h,ite_true,f]
      ring
    · simp only [h,ite_false]
  rw [split_sum,flipped,add_assoc]
  congr 1
  rw [← Finset.sum_add_distrib]; apply Finset.sum_congr rfl; intro i _; rw [← Finset.sum_add_distrib]; apply Finset.sum_congr rfl; intro j _
  by_cases h : i<j <;> simp [h,f,mul_add,add_mul]
theorem real_bool_matrix_diagonal_and_pairs {n : Nat} (Q : Fin n → Fin n → ℝ) (x : Fin n → Bool) : realBoolMatrixEnergy Q x= (∑ i, Q i i * realBit (x i))+ ∑ i, ∑ j, if i<j then realBit (x i) * (Q i j+Q j i) * realBit (x j) else 0 := by
  rw [realBoolMatrixEnergy,real_quadratic_matrix_diagonal_and_pairs]
  congr 1
  apply Finset.sum_congr rfl; intro i _
  cases h : x i <;> simp [realBoolVector,realBit,h]
theorem real_integer_quadratic_matrix_diagonal {n : Nat} (q : Quadratic n) (i : Fin n) : realIntegerQuadraticMatrix q i i=(q.linear i : ℝ) := by simp [realIntegerQuadraticMatrix]
theorem real_integer_quadratic_matrix_energy {n : Nat} (q : Quadratic n) (x : Assignment n) : realIntegerQuadraticEnergy q x= (q.constant : ℝ)+realBoolMatrixEnergy (realIntegerQuadraticMatrix q) x := by
  rw [real_bool_matrix_diagonal_and_pairs]; have hp : ∀ i j : Fin n,
      (if i<j then realBit (x i)*
        (realIntegerQuadraticMatrix q i j+realIntegerQuadraticMatrix q j i)*realBit (x j)
        else 0)=
      (if i.val<j.val then (q.pair i j : ℝ)*realBit (x i)*realBit (x j) else 0) := by
    intro i j
    by_cases h : i<j
    · have hval : i.val<j.val := h
      have hij : i≠j := ne_of_lt h; have hji : j≠i := Ne.symm hij; have hnot : ¬j<i := not_lt_of_ge (le_of_lt h); simp only [h,hval,hij,hji,hnot,realIntegerQuadraticMatrix,ite_true,ite_false,add_zero]; ring
    · have hval : ¬i.val<j.val := h
      simp only [h,hval,ite_false]
  simp only [realIntegerQuadraticEnergy,real_integer_quadratic_matrix_diagonal,hp]; ring
theorem real_degree_join_assignment {n m : Nat} (x : Assignment n) (a : Assignment m) : realBooleanDegreeJoin x a=joinAssignment x a := by rfl
theorem real_joined_integer_matrix_eval {n m : Nat} (q : Quadratic (n+m)) (x : Assignment n) (a : Assignment m) : realJoinedIntegerMatrixEnergy q x a=(q.eval (joinAssignment x a) : ℝ) := by
  unfold realJoinedIntegerMatrixEnergy
  rw [←real_integer_quadratic_matrix_energy,real_integer_quadratic_energy, real_degree_join_assignment]
theorem real_joined_matrix_realizes_cost_of_int {n m : Nat} (q : Quadratic (n+m)) (cost : Assignment n → Int) (he : RealizesCost (fun (x : Assignment n) (a : Assignment m) => q.eval (joinAssignment x a)) cost) : RealRealizesCost (realJoinedIntegerMatrixEnergy q) (fun x => (cost x : ℝ)) := by
  constructor
  · intro x a
    rw [real_joined_integer_matrix_eval]; exact (real_cast_int_le_iff _ _).mpr (he.lower_bound x a)
  · intro x
    obtain ⟨a,ha⟩:=he.attained x; refine ⟨a,?_⟩; rw [real_joined_integer_matrix_eval,ha]
theorem power_two_monotone (a b : Nat) (h : a ≤ b) : 2 ^ a ≤ 2 ^ b := by
  induction b with
  | zero =>
    have ha : a = 0 := by omega
    subst a; decide
  | succ b ih =>
    by_cases he : a = b + 1
    · subst a; exact Nat.le_refl _
    · have hab : a ≤ b := by omega
      have hp := ih hab; simp only [Nat.pow_succ]; omega
theorem older_family_floor_log_monotone (a b : Nat) (hab : a≤b) : a.log2≤b.log2 := by
  by_cases ha : a=0
  · subst a
    exact Nat.zero_le _
  · have hap : 0<a := by omega
    have hbp : 0<b := by omega
    have hl := (log2_power_bracket a hap).1; have hu := (log2_power_bracket b hbp).2
    by_contra h
    have hd : b.log2+1≤a.log2 := by omega
    have hm := power_two_monotone (b.log2+1) a.log2 hd; omega
theorem older_bounded_family_auxiliary_count {n : Nat} (cs : List (WeightedIndexedClause n)) (k : Nat) (hk : ∀ c∈cs,c.literals.length≤k) : indexedFamilyAuxiliaryCount cs≤cs.length*(k-1).log2 := by
  induction cs with
  | nil => simp [indexedFamilyAuxiliaryCount]
  | cons c cs ih =>
    have hc := hk c (by simp)
    have ht := ih (by intro d hd;exact hk d (by simp [hd]))
    have hm := older_family_floor_log_monotone (c.literals.length-1) (k-1)
      (Nat.sub_le_sub_right hc 1)
    simp only [indexedFamilyAuxiliaryCount,indexedClauseAuxiliaryCount, List.length_cons,Nat.succ_mul]
    omega
def olderFamilyAuxiliaryBudget {n : Nat} (cs : List (WeightedIndexedClause n)) (k : Nat) : Nat := cs.length*(k-1).log2
def olderFamilyPaddingWire {n : Nat} (cs : List (WeightedIndexedClause n)) (k : Nat) (hb : indexedFamilyAuxiliaryCount cs≤olderFamilyAuxiliaryBudget cs k) : Fin (n+indexedFamilyAuxiliaryCount cs) → Fin (n+olderFamilyAuxiliaryBudget cs k) := fun i => ⟨i.val,Nat.lt_of_lt_of_le i.isLt (Nat.add_le_add_left hb n)⟩
def olderPaddedFamilyQubo {n : Nat} (cs : List (WeightedIndexedClause n)) (k : Nat) (hb : indexedFamilyAuxiliaryCount cs≤olderFamilyAuxiliaryBudget cs k) : Quadratic (n+olderFamilyAuxiliaryBudget cs k) := termsCompile (reindexTerms (olderFamilyPaddingWire cs k hb) (quadraticTermList (indexedFamilyQubo cs)))
def olderFamilyAuxiliaryExtend {n : Nat} (cs : List (WeightedIndexedClause n)) (k : Nat) (s : Assignment (indexedFamilyAuxiliaryCount cs)) : Assignment (olderFamilyAuxiliaryBudget cs k) := fun i => if h : i.val<indexedFamilyAuxiliaryCount cs then s ⟨i.val,h⟩ else false
def olderFamilyAuxiliaryPrefix {n : Nat} (cs : List (WeightedIndexedClause n)) (k : Nat) (hb : indexedFamilyAuxiliaryCount cs≤olderFamilyAuxiliaryBudget cs k) (s : Assignment (olderFamilyAuxiliaryBudget cs k)) : Assignment (indexedFamilyAuxiliaryCount cs) := fun i => s ⟨i.val,Nat.lt_of_lt_of_le i.isLt hb⟩
theorem older_family_prefix_extend {n : Nat} (cs : List (WeightedIndexedClause n)) (k : Nat) (hb : indexedFamilyAuxiliaryCount cs≤olderFamilyAuxiliaryBudget cs k) (s : Assignment (indexedFamilyAuxiliaryCount cs)) : olderFamilyAuxiliaryPrefix cs k hb (olderFamilyAuxiliaryExtend cs k s)=s := by
  funext i
  simp [olderFamilyAuxiliaryPrefix,olderFamilyAuxiliaryExtend,i.isLt]
theorem older_family_padding_wire_assignment {n : Nat} (cs : List (WeightedIndexedClause n)) (k : Nat) (hb : indexedFamilyAuxiliaryCount cs≤olderFamilyAuxiliaryBudget cs k) (x : Assignment n) (s : Assignment (olderFamilyAuxiliaryBudget cs k)) : (fun i => joinAssignment x s (olderFamilyPaddingWire cs k hb i))= joinAssignment x (olderFamilyAuxiliaryPrefix cs k hb s) := by
  funext i
  by_cases h : i.val<n
  · simp [olderFamilyPaddingWire,joinAssignment,h]
  · simp [olderFamilyPaddingWire,joinAssignment,olderFamilyAuxiliaryPrefix,h]
theorem older_padded_family_eval {n : Nat} (cs : List (WeightedIndexedClause n)) (k : Nat) (hb : indexedFamilyAuxiliaryCount cs≤olderFamilyAuxiliaryBudget cs k) (x : Assignment n) (s : Assignment (olderFamilyAuxiliaryBudget cs k)) : (olderPaddedFamilyQubo cs k hb).eval (joinAssignment x s)= (indexedFamilyQubo cs).eval (joinAssignment x (olderFamilyAuxiliaryPrefix cs k hb s)) := by
  rw [olderPaddedFamilyQubo,termsCompile_correct,reindex_terms_eval, older_family_padding_wire_assignment,quadratic_term_list_eval]
theorem older_padded_family_weighted_cost {n : Nat} (cs : List (WeightedIndexedClause n)) (k : Nat) (hb : indexedFamilyAuxiliaryCount cs≤olderFamilyAuxiliaryBudget cs k) (hw : ∀ c∈cs,0≤c.weight) : RealizesCost (fun (x : Assignment n) (s : Assignment (olderFamilyAuxiliaryBudget cs k)) => (olderPaddedFamilyQubo cs k hb).eval (joinAssignment x s)) (indexedFamilyCost cs) := by
  have he := indexed_family_weighted_cost cs hw; constructor
  · intro x s
    rw [older_padded_family_eval]; exact he.lower_bound x _
  · intro x
    obtain ⟨s,hs⟩ := he.attained x; refine ⟨olderFamilyAuxiliaryExtend cs k s,?_⟩; rw [older_padded_family_eval,older_family_prefix_extend]; exact hs
theorem older_bounded_family_real_matrix_cost {n : Nat} (cs : List (WeightedIndexedClause n)) (k : Nat) (hk : ∀ c∈cs,c.literals.length≤k) (hw : ∀ c∈cs,0≤c.weight) : ∃ (c : ℝ) (Q : Fin (n+cs.length*(k-1).log2) → Fin (n+cs.length*(k-1).log2) → ℝ), RealRealizesCost (fun (x : Assignment n) (s : Assignment (cs.length*(k-1).log2)) => c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x s)) (fun x => (indexedFamilyCost cs x : ℝ)) := by
  have hb := older_bounded_family_auxiliary_count cs k hk; let q := olderPaddedFamilyQubo cs k hb; refine ⟨(q.constant : ℝ),realIntegerQuadraticMatrix q,?_⟩; exact real_joined_matrix_realizes_cost_of_int q _
    (older_padded_family_weighted_cost cs k hb hw)
theorem older_uniform_family_real_matrix_cost {n : Nat} (cs : List (WeightedIndexedClause n)) (k : Nat) (hk : ∀ c∈cs,c.literals.length=k) (hw : ∀ c∈cs,0≤c.weight) : ∃ (c : ℝ) (Q : Fin (n+cs.length*(k-1).log2) → Fin (n+cs.length*(k-1).log2) → ℝ), RealRealizesCost (fun (x : Assignment n) (s : Assignment (cs.length*(k-1).log2)) => c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x s)) (fun x => (indexedFamilyCost cs x : ℝ)) :=
  older_bounded_family_real_matrix_cost cs k
    (fun c hc => Nat.le_of_eq (hk c hc)) hw
def RealNonnegative {X A : Type} (energy : X → A → ℝ) : Prop := ∀ x a, 0≤energy x a
structure RealEncodes {X A : Type} (energy : X → A → ℝ) (relation : X → Prop) : Prop where
  nonnegative : RealNonnegative energy
  zero_iff : ∀ x, (∃ a, energy x a=0) ↔ relation x
abbrev registerWidth (cap : Nat) : Nat := if cap = 0 then 0 else cap.log2 + 1
def ceilLog2 (value : Nat) : Nat := registerWidth (value - 1)
theorem power_two_positive (width : Nat) : 0 < 2 ^ width := by
  induction width with
  | zero => decide
  | succ width ih => simp only [Nat.pow_succ]; omega
theorem registerWidth_least (cap width : Nat) (h : cap < 2 ^ width) : registerWidth cap ≤ width := by
  by_cases hc : cap = 0
  · simp [registerWidth, hc]
  · have hl := (log2_power_bracket cap (by omega)).1
    by_cases hle : registerWidth cap ≤ width
    · exact hle
    · have hw : width ≤ cap.log2 := by simp [registerWidth, hc] at hle; omega
      have hp := power_two_monotone width cap.log2 hw; omega
theorem ceilLog2_least (value width : Nat) (h : value ≤ 2 ^ width) : ceilLog2 value ≤ width := by
  have hp := power_two_positive width
  exact registerWidth_least (value - 1) width (by omega)
theorem real_auxiliary_log_lower_of_degree_capacity (n m : Nat) (hcapacity : n≤2^(m+1)) : (n-1).log2≤m := by
  have hwidth:=ceilLog2_least n (m+1) hcapacity
  by_cases h : n-1=0
  · simp [h]
  · simp only [ceilLog2,registerWidth,h,↓reduceIte] at hwidth
    omega
noncomputable def realAuxiliaryCoordinate {n m : Nat} (a : RealBooleanDegreeAssignment m) (i : Fin (n+m)) : MvPolynomial (Fin n) ℝ :=
  if h : i.val<n then MvPolynomial.X ⟨i.val,h⟩
  else MvPolynomial.C (realBit (a ⟨i.val-n,by omega⟩))
noncomputable def realAuxiliaryQuadratic {n m : Nat} (c : ℝ) (Q : Fin (n+m) → Fin (n+m) → ℝ) (a : RealBooleanDegreeAssignment m) : MvPolynomial (Fin n) ℝ := MvPolynomial.C c+ ∑ i : Fin (n+m), ∑ j : Fin (n+m), realAuxiliaryCoordinate a i * MvPolynomial.C (Q i j) * realAuxiliaryCoordinate a j
noncomputable def realAuxiliaryProduct {n m : Nat} (c : ℝ) (Q : Fin (n+m) → Fin (n+m) → ℝ) : MvPolynomial (Fin n) ℝ := ∏ a : RealBooleanDegreeAssignment m, realAuxiliaryQuadratic c Q a
theorem real_auxiliary_coordinate_eval {n m : Nat} (a : RealBooleanDegreeAssignment m) (i : Fin (n+m)) (x : RealBooleanDegreeAssignment n) : MvPolynomial.eval (realBoolVector x) (realAuxiliaryCoordinate a i)= realBit (realBooleanDegreeJoin x a i) := by
  unfold realAuxiliaryCoordinate realBooleanDegreeJoin
  split_ifs <;> simp [realBoolVector]
theorem real_auxiliary_quadratic_eval {n m : Nat} (c : ℝ) (Q : Fin (n+m) → Fin (n+m) → ℝ) (a : RealBooleanDegreeAssignment m) (x : RealBooleanDegreeAssignment n) : MvPolynomial.eval (realBoolVector x) (realAuxiliaryQuadratic c Q a)= c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x a) := by
  unfold realAuxiliaryQuadratic
  simp only [MvPolynomial.eval_add,MvPolynomial.eval_C,MvPolynomial.eval_sum, MvPolynomial.eval_mul,real_auxiliary_coordinate_eval]
  rfl
theorem real_auxiliary_product_eval {n m : Nat} (c : ℝ) (Q : Fin (n+m) → Fin (n+m) → ℝ) (x : RealBooleanDegreeAssignment n) : MvPolynomial.eval (realBoolVector x) (realAuxiliaryProduct c Q)= ∏ a : RealBooleanDegreeAssignment m, (c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x a)) := by
  classical
  unfold realAuxiliaryProduct; rw [MvPolynomial.eval_prod]; apply Finset.prod_congr rfl; intro a _; exact real_auxiliary_quadratic_eval c Q a x
theorem real_auxiliary_coordinate_degree {n m : Nat} (a : RealBooleanDegreeAssignment m) (i : Fin (n+m)) : (realAuxiliaryCoordinate (n:=n) a i).totalDegree≤1 := by
  unfold realAuxiliaryCoordinate
  split_ifs <;> simp [MvPolynomial.totalDegree_X,MvPolynomial.totalDegree_C]
theorem real_auxiliary_quadratic_degree {n m : Nat} (c : ℝ) (Q : Fin (n+m) → Fin (n+m) → ℝ) (a : RealBooleanDegreeAssignment m) : (realAuxiliaryQuadratic c Q a).totalDegree≤2 := by
  classical
  unfold realAuxiliaryQuadratic; apply le_trans (MvPolynomial.totalDegree_add _ _); apply max_le
  · simp [MvPolynomial.totalDegree_C]
  · apply MvPolynomial.totalDegree_finsetSum_le
    intro i _; apply MvPolynomial.totalDegree_finsetSum_le; intro j _; have h₁:=real_auxiliary_coordinate_degree (n:=n) a i; have h₂:=real_auxiliary_coordinate_degree (n:=n) a j; have h₃:=MvPolynomial.totalDegree_mul
      (realAuxiliaryCoordinate (n:=n) a i) (MvPolynomial.C (Q i j))
    have h₄:=MvPolynomial.totalDegree_mul
      (realAuxiliaryCoordinate a i * MvPolynomial.C (Q i j))
      (realAuxiliaryCoordinate a j)
    simp only [MvPolynomial.totalDegree_C] at h₃; omega
theorem real_auxiliary_assignment_cardinality (m : Nat) : Fintype.card (RealBooleanDegreeAssignment m)=2^m := by simp [RealBooleanDegreeAssignment]
theorem real_auxiliary_product_degree {n m : Nat} (c : ℝ) (Q : Fin (n+m) → Fin (n+m) → ℝ) : (realAuxiliaryProduct (n:=n) (m:=m) c Q).totalDegree≤2^(m+1) := by
  classical
  unfold realAuxiliaryProduct; apply le_trans (MvPolynomial.totalDegree_finsetProd _ _); have h :
      (∑ a : RealBooleanDegreeAssignment m,
        (realAuxiliaryQuadratic (n:=n) c Q a).totalDegree)≤
      ∑ _a : RealBooleanDegreeAssignment m, 2 :=
    Finset.sum_le_sum (fun a _ => real_auxiliary_quadratic_degree c Q a)
  simpa [real_auxiliary_assignment_cardinality,Nat.pow_succ,Nat.mul_comm] using h
noncomputable def realBooleanDegreeSign {n : Nat} (x : RealBooleanDegreeAssignment n) : ℝ := ∏ i : Fin n, if x i then (-1 : ℝ) else 1
noncomputable def realBooleanAlternating {n : Nat} (p : MvPolynomial (Fin n) ℝ) : ℝ := ∑ x : RealBooleanDegreeAssignment n, realBooleanDegreeSign x * MvPolynomial.eval (realBoolVector x) p
noncomputable def realBooleanMonomial {n : Nat} (d : Fin n →₀ Nat) (x : RealBooleanDegreeAssignment n) : ℝ := ∏ i : Fin n, realBit (x i) ^ d i
def realBooleanDegreeFlip {n : Nat} (i : Fin n) (x : RealBooleanDegreeAssignment n) : RealBooleanDegreeAssignment n := Function.update x i (!x i)
theorem real_boolean_degree_flip_involution {n : Nat} (i : Fin n) (x : RealBooleanDegreeAssignment n) : realBooleanDegreeFlip i (realBooleanDegreeFlip i x)=x := by
  funext j
  by_cases h : j=i
  · subst j
    simp [realBooleanDegreeFlip]
  · simp [realBooleanDegreeFlip,Function.update_of_ne h]
theorem real_boolean_degree_flip_ne {n : Nat} (i : Fin n) (x : RealBooleanDegreeAssignment n) : realBooleanDegreeFlip i x≠x := by
  intro h; have hi:=congrFun h i
  cases hx : x i <;> simp [realBooleanDegreeFlip,hx] at hi
theorem real_boolean_degree_sign_flip {n : Nat} (i : Fin n) (x : RealBooleanDegreeAssignment n) : realBooleanDegreeSign (realBooleanDegreeFlip i x) = -realBooleanDegreeSign x := by
  classical
  unfold realBooleanDegreeSign
  rw [←Finset.mul_prod_erase Finset.univ (fun j : Fin n => if realBooleanDegreeFlip i x j then (-1 : ℝ) else 1) (Finset.mem_univ i)]
  rw [←Finset.mul_prod_erase Finset.univ (fun j : Fin n => if x j then (-1 : ℝ) else 1) (Finset.mem_univ i)]
  have he : (∏ j ∈ (Finset.univ : Finset (Fin n)).erase i, if realBooleanDegreeFlip i x j then (-1 : ℝ) else 1) = ∏ j ∈ (Finset.univ : Finset (Fin n)).erase i, if x j then (-1 : ℝ) else 1 := by
    apply Finset.prod_congr rfl; intro j hj
    exact congrArg (fun b : Bool => if b then (-1 : ℝ) else 1)
      (Function.update_of_ne (Finset.mem_erase.mp hj).1 _ _)
  rw [he]
  cases hx : x i <;> simp [realBooleanDegreeFlip,hx]
theorem real_boolean_monomial_flip {n : Nat} (d : Fin n →₀ Nat) (i : Fin n) (hi : d i=0) (x : RealBooleanDegreeAssignment n) : realBooleanMonomial d (realBooleanDegreeFlip i x)=realBooleanMonomial d x := by
  classical
  unfold realBooleanMonomial; apply Finset.prod_congr rfl; intro j _
  by_cases h : j=i
  · subst j
    simp [hi]
  · simp [realBooleanDegreeFlip,Function.update_of_ne h]
theorem real_boolean_monomial_alternating_zero {n : Nat} (d : Fin n →₀ Nat) (c : ℝ) (i : Fin n) (hi : d i=0) : (∑ x : RealBooleanDegreeAssignment n, realBooleanDegreeSign x * (c*realBooleanMonomial d x))=0 := by
  classical
  apply Finset.sum_involution
    (fun x (_ : x ∈ (Finset.univ : Finset (RealBooleanDegreeAssignment n))) =>
      realBooleanDegreeFlip i x)
  · intro x _
    rw [real_boolean_degree_sign_flip,real_boolean_monomial_flip d i hi]; rw [neg_mul,add_neg_cancel]
  · intro x _ _
    exact real_boolean_degree_flip_ne i x
  · intro x _
    exact Finset.mem_univ _
  · intro x _
    exact real_boolean_degree_flip_involution i x
theorem real_boolean_polynomial_alternating_zero {n : Nat} (p : MvPolynomial (Fin n) ℝ) (hdegree : p.totalDegree<n) : realBooleanAlternating p=0 := by
  classical
  unfold realBooleanAlternating
  simp_rw [MvPolynomial.eval_eq',Finset.mul_sum]
  rw [Finset.sum_comm]; apply Finset.sum_eq_zero; intro d hd
  obtain ⟨i,hi⟩:=MvPolynomial.exists_degree_lt p 1 (by simpa using hdegree) hd
  have hi0 : d i=0 := by omega
  simpa [realBooleanMonomial,realBoolVector] using
    real_boolean_monomial_alternating_zero d (p.coeff d) i hi0
theorem real_boolean_degree_sign_values {n : Nat} (x : RealBooleanDegreeAssignment n) : realBooleanDegreeSign x=1 ∨ realBooleanDegreeSign x= -1 := by
  classical
  have h : ∀ s : Finset (Fin n), (∏ i ∈ s, if x i then (-1 : ℝ) else 1)=1 ∨ (∏ i ∈ s, if x i then (-1 : ℝ) else 1)= -1 := by
    intro s
    induction s using Finset.induction_on with
    | empty => simp
    | @insert i s hi ih =>
      rw [Finset.prod_insert hi]
      cases hx : x i <;> rcases ih with ih|ih <;> simp [ih]
  exact h Finset.univ
theorem real_boolean_degree_sign_nonzero {n : Nat} (x : Assignment n) : realBooleanDegreeSign x≠0 := by
  rcases real_boolean_degree_sign_values x with h|h <;> rw [h] <;> simp
theorem real_boolean_vertex_polynomial_degree_lower_bound {n : Nat} (p : MvPolynomial (Fin n) ℝ) (v : Assignment n) (hzero : MvPolynomial.eval (realBoolVector v) p≠0) (hvanish : ∀ x : Assignment n,x≠v → MvPolynomial.eval (realBoolVector x) p=0) : n≤p.totalDegree := by
  classical
  by_contra h
  have hd : p.totalDegree<n := Nat.lt_of_not_ge h; have hcancel:=real_boolean_polynomial_alternating_zero p hd; have heq : realBooleanAlternating p=
      realBooleanDegreeSign v*MvPolynomial.eval (realBoolVector v) p := by
    unfold realBooleanAlternating; rw [Finset.sum_eq_single v]
    · intro x _ hx
      rw [hvanish x hx,mul_zero]
    · simp
  exact (mul_ne_zero (real_boolean_degree_sign_nonzero v) hzero) (heq.symm.trans hcancel)
theorem real_vertex_arbitrary_real_auxiliary_lower_bound {n m : Nat} (c : ℝ) (Q : Fin (n+m) → Fin (n+m) → ℝ) (v : Assignment n) (hencoding : ∀ x : Assignment n, (∃ a : Assignment m,c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x a)=0) ↔ x≠v) : n≤2^(m+1) := by
  classical
  have hzero : MvPolynomial.eval (realBoolVector v) (realAuxiliaryProduct c Q)≠0 := by
    rw [real_auxiliary_product_eval]; apply Finset.prod_ne_zero_iff.mpr; intro a _ ha; exact ((hencoding v).mp ⟨a,ha⟩) rfl
  have hvanish : ∀ x : Assignment n,x≠v → MvPolynomial.eval (realBoolVector x) (realAuxiliaryProduct c Q)=0 := by
    intro x hx; rw [real_auxiliary_product_eval]; obtain ⟨a,ha⟩:=(hencoding x).mpr hx; exact Finset.prod_eq_zero (Finset.mem_univ a) ha
  exact (real_boolean_vertex_polynomial_degree_lower_bound _ v hzero hvanish).trans
    (real_auxiliary_product_degree c Q)
def realBooleanDegreeOr {n : Nat} (x : RealBooleanDegreeAssignment n) : Prop := ∃ i, x i=true
theorem real_boolean_degree_or_iff_nonzero {n : Nat} (x : RealBooleanDegreeAssignment n) : realBooleanDegreeOr x ↔ x≠(fun _ => false) := by
  constructor
  · rintro ⟨i,hi⟩ h
    have he:=congrFun h i; simp [hi] at he
  · intro hx
    by_contra h
    apply hx
    funext i
    cases hi : x i
    · rfl
    · exact False.elim (h ⟨i,hi⟩)
theorem real_boolean_degree_or_disjunction (n : Nat) (x : Assignment n) : realBooleanDegreeOr x ↔ disjunction n x=true := by
  have h : disjunction n x=true ↔ ∃ i : Fin n,x i=true := by
    induction n with
    | zero => simp [disjunction]
    | succ n ih =>
      simp only [disjunction,Bool.or_eq_true,Fin.exists_fin_succ]; rw [ih]
  exact h.symm
theorem real_signed_clause_satisfaction_iff_nonvertex (n : Nat) (flags x : Assignment n) : disjunction n (clauseLiteralAssignment flags x)=true ↔ x≠flags := by
  rw [←real_boolean_degree_or_disjunction,real_boolean_degree_or_iff_nonzero]; constructor
  · intro h hx
    subst x; apply h
    funext i
    cases hi : flags i <;> simp [clauseLiteralAssignment,hi]
  · intro h hv
    apply h
    funext i
    have he:=congrFun hv i
    cases hf : flags i <;> cases hx : x i <;>
      simp [clauseLiteralAssignment,hf,hx] at he ⊢
theorem real_signed_clause_arbitrary_real_auxiliary_minimum {n m : Nat} (flags : Assignment n) (c : ℝ) (Q : Fin (n+m) → Fin (n+m) → ℝ) (he : RealEncodes (fun (x : Assignment n) (a : Assignment m) => c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x a)) (fun x => disjunction n (clauseLiteralAssignment flags x)=true)) : (n-1).log2≤m := by
  apply real_auxiliary_log_lower_of_degree_capacity; apply real_vertex_arbitrary_real_auxiliary_lower_bound c Q flags; intro x; exact (he.zero_iff x).trans (real_signed_clause_satisfaction_iff_nonvertex n flags x)
theorem older_separate_auxiliary_list_lower_bound (budget : Nat) (widths : List Nat) (h : ∀ w∈widths,budget≤w) : widths.length*budget≤widths.sum := by
  induction widths with
  | nil => simp
  | cons w widths ih =>
    have hw := h w (by simp)
    have ht := ih (by intro v hv;exact h v (by simp [hv]))
    simp only [List.length_cons,List.sum_cons,Nat.succ_mul]; omega
theorem older_separate_clause_real_auxiliary_total_minimum (m k : Nat) (widths : Fin m → Nat) (flags : Fin m → Assignment k) (offsets : Fin m → ℝ) (matrices : (i : Fin m) → Fin (k+widths i) → Fin (k+widths i) → ℝ) (he : ∀ i,RealEncodes (fun (x : Assignment k) (s : Assignment (widths i)) => offsets i+realBoolMatrixEnergy (matrices i) (realBooleanDegreeJoin x s)) (fun x => disjunction k (clauseLiteralAssignment (flags i) x)=true)) : m*(k-1).log2≤(List.ofFn widths).sum := by
  have hi : ∀ i,(k-1).log2≤widths i :=
    fun i => real_signed_clause_arbitrary_real_auxiliary_minimum
      (flags i) (offsets i) (matrices i) (he i)
  have hs := older_separate_auxiliary_list_lower_bound (k-1).log2
    (List.ofFn widths) (by
      intro w hw; obtain ⟨i,hi'⟩ := List.mem_ofFn.mp hw; subst w
      exact hi i)
  simpa only [List.length_ofFn] using hs
theorem older_k_sat_manuscript_separate_clause_optimum {n : Nat} (cs : List (WeightedIndexedClause n)) (k : Nat) (hk : ∀ c∈cs,c.literals.length=k) (hw : ∀ c∈cs,0≤c.weight) : (∃ (c : ℝ) (Q : Fin (n+cs.length*(k-1).log2) → Fin (n+cs.length*(k-1).log2) → ℝ), RealRealizesCost (fun (x : Assignment n) (s : Assignment (cs.length*(k-1).log2)) => c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x s)) (fun x => (indexedFamilyCost cs x : ℝ))) ∧ ∀ (widths : Fin cs.length → Nat) (flags : Fin cs.length → Assignment k) (offsets : Fin cs.length → ℝ) (matrices : (i : Fin cs.length) → Fin (k+widths i) → Fin (k+widths i) → ℝ), (∀ i,RealEncodes (fun (x : Assignment k) (s : Assignment (widths i)) => offsets i+realBoolMatrixEnergy (matrices i) (realBooleanDegreeJoin x s)) (fun x => disjunction k (clauseLiteralAssignment (flags i) x)=true)) → cs.length*(k-1).log2≤(List.ofFn widths).sum := by
  refine ⟨older_uniform_family_real_matrix_cost cs k hk hw,?_⟩; intro widths flags offsets matrices he; exact older_separate_clause_real_auxiliary_total_minimum cs.length k
    widths flags offsets matrices he
end CryptoQUBO
