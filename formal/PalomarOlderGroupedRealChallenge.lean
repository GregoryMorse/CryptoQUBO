module
public import Mathlib.Basic.Real.Basic
public import Mathlib.Algebra.BigOperators.Fin
public import Mathlib.Data.Fintype.Fin
public import Mathlib.Tactic.Ring
public import Mathlib.Algebra.Order.BigOperators.Group.Finset

/-! The greedy shared-pair construction attains weighted MaxSAT cost.
Each chunk uses a single witness for all its rows, and the real matrix
retains the offset and the compiled upper-triangular coefficients. -/
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped BigOperators

abbrev Assignment (n : Nat) := Fin n → Bool

local notation "coreIntSum" =>
  @List.sum Int Int.instAdd (@Zero.ofOfNat0 Int (@instOfNat (nat_lit 0)))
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

theorem sumFn_zero (n : Nat) : sumFn n (fun _ => 0) = 0 := by
  induction n with
  | zero => rfl
  | succ n ih => simpa only [sumFn, List.ofFn_succ, List.sum_cons, Int.zero_mul, Int.zero_add] using ih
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
    unfold sumFn at ht
    rw [ht]
    omega
theorem quadAdd_eval {n : Nat} (a b : Quadratic n) (x : Assignment n) : (quadAdd a b).eval x = a.eval x + b.eval x := by
  have hp : ∀ i j : Fin n,
      (if i.val < j.val then (a.pair i j + b.pair i j) * bit (x i) * bit (x j) else 0) =
      (if i.val < j.val then a.pair i j * bit (x i) * bit (x j) else 0) +
      (if i.val < j.val then b.pair i j * bit (x i) * bit (x j) else 0) := by
    intro i j
    by_cases h : i.val < j.val <;> simp [h, Int.add_mul]
  change (a.constant + b.constant) +
    sumFn n (fun i => (a.linear i + b.linear i) * bit (x i)) +
    sumFn n (fun i => sumFn n (fun j =>
      if i.val < j.val then (a.pair i j + b.pair i j) * bit (x i) * bit (x j) else 0)) = _
  simp only [hp]
  simp only [Int.add_mul, sumFn_add]
  change (a.constant + b.constant) + (_ + _) + (_ + _) =
    (a.constant + _) + _ + ((b.constant + _) + _)
  unfold sumFn
  omega
theorem bit_idempotent (b : Bool) : bit b * bit b = bit b := by cases b <;> decide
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
    · simp only [sumFn, List.ofFn_succ, List.sum_cons, Fin.succ_ne_zero, ↓reduceIte]
      change value + sumFn n (fun _ => 0) = value
      rw [sumFn_zero, Int.add_zero]
    · intro j
      have hz : (0 : Fin (n + 1)) ≠ j.succ := fun h => Fin.succ_ne_zero j h.symm
      simp only [sumFn, List.ofFn_succ, List.sum_cons, hz,
        Fin.succ_inj, ↓reduceIte, Int.zero_add]
      exact ih j
theorem quadLinear_eval {n : Nat} (value : Int) (i : Fin n) (x : Assignment n) : (quadLinear value i).eval x = value * bit (x i) := by
  have hl : (fun j => (if j = i then value else 0) * bit (x j)) =
      (fun j => if j = i then value * bit (x i) else 0) := by
    funext j
    by_cases h : j = i <;> simp [h]
  change 0 + sumFn n (fun j => (if j = i then value else 0) * bit (x j)) +
    sumFn n (fun u => sumFn n (fun v =>
      if u.val < v.val then 0 * bit (x u) * bit (x v) else 0)) = _
  rw [hl, sumFn_single]
  simp [sumFn_zero]
theorem quadPair_eval {n : Nat} (value : Int) (i j : Fin n) (hij : i.val < j.val) (x : Assignment n) : (quadPair value i j).eval x = value * bit (x i) * bit (x j) := by
  have hp : ∀ u v : Fin n,
      (if u.val < v.val then (if u = i ∧ v = j then value else 0) *
        bit (x u) * bit (x v) else 0) =
      (if u = i then (if v = j then value * bit (x i) * bit (x j) else 0) else 0) := by
    intro u v
    by_cases hu : u = i <;> by_cases hv : v = j <;> simp [hu, hv, hij]
  have hr : ∀ u : Fin n, sumFn n (fun v =>
      if u = i then (if v = j then value * bit (x i) * bit (x j) else 0) else 0) =
      (if u = i then value * bit (x i) * bit (x j) else 0) := by
    intro u
    by_cases hu : u = i <;> simp [hu, sumFn_single, sumFn_zero]
  change 0 + sumFn n (fun u => 0 * bit (x u)) +
    sumFn n (fun u => sumFn n (fun v =>
      if u.val < v.val then (if u = i ∧ v = j then value else 0) *
        bit (x u) * bit (x v) else 0)) = _
  simp only [hp, hr]
  simp [sumFn_zero, sumFn_single]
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
  unfold termsEval reindexTerms
  rw [List.map_map]
  congr 1
  apply List.map_congr_left
  intro t _
  exact reindex_term_eval index t x
theorem sumFn_congr (n : Nat) (f g : Fin n → Int) (h : ∀ i, f i = g i) :
    sumFn n f = sumFn n g := congrArg (sumFn n) (funext h)
theorem termsEval_append {n : Nat} (a b : List (QTerm n)) (x : Assignment n) :
    termsEval (a ++ b) x = termsEval a x + termsEval b x := by
  simp [termsEval, List.sum_append]

structure RealizesCost {X A : Type} (energy : X → A → Int) (cost : X → Int) : Prop where
  lower_bound : ∀ x a, cost x ≤ energy x a
  attained : ∀ x, ∃ a, energy x a = cost x

theorem flatmap_terms_eval {n : Nat} {C : Type} (terms : C → List (QTerm n)) (cs : List C) (x : Assignment n) : termsEval (cs.flatMap terms) x = (cs.map (fun c => termsEval (terms c) x)).sum := by
  induction cs with
  | nil => simp [termsEval]
  | cons c cs ih =>
    simp only [List.flatMap_cons,List.map_cons,List.sum_cons]
    rw [termsEval_append,ih]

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

def realBit (b : Bool) : ℝ := if b then 1 else 0
def realBoolVector {n : Nat} (x : Fin n → Bool) : Fin n → ℝ := fun i => realBit (x i)
noncomputable def realQuadraticMatrix {n : Nat} (Q : Fin n → Fin n → ℝ) (x : Fin n → ℝ) : ℝ := ∑ i, ∑ j, x i * Q i j * x j
noncomputable def realBoolMatrixEnergy {n : Nat} (Q : Fin n → Fin n → ℝ) (x : Fin n → Bool) : ℝ := realQuadraticMatrix Q (realBoolVector x)
abbrev RealBooleanDegreeAssignment (n : Nat) := Fin n → Bool
-- Preserve the subtraction proof used by the canonical real join.
set_option linter.auxLemma false in
theorem realBooleanDegreeJoin._proof_2 {n m : Nat}
    (i : Fin (n+m)) (h : ¬ i.val < n) : i.val-n < m := by omega
set_option linter.auxLemma false in
def realBooleanDegreeJoin {n m : Nat}
    (x : RealBooleanDegreeAssignment n) (a : RealBooleanDegreeAssignment m)
    (i : Fin (n+m)) : Bool :=
  if h : i.val<n then x ⟨i.val,h⟩ else a ⟨i.val-n,realBooleanDegreeJoin._proof_2 i h⟩

structure RealRealizesCost {X A : Type} (energy : X → A → ℝ) (cost : X → ℝ) : Prop where
  lower_bound : ∀ x a, cost x≤energy x a
  attained : ∀ x, ∃ a, energy x a=cost x
noncomputable def realIntegerQuadraticMatrix {n : Nat} (q : Quadratic n) : Fin n → Fin n → ℝ := fun i j => if i=j then (q.linear i : ℝ) else if i<j then (q.pair i j : ℝ) else 0
noncomputable def realJoinedIntegerMatrixEnergy {n m : Nat} (q : Quadratic (n+m)) (x : Assignment n) (a : Assignment m) : ℝ :=
  (q.constant : ℝ)+realBoolMatrixEnergy (realIntegerQuadraticMatrix q)
    (realBooleanDegreeJoin x a)

theorem real_cast_int_le_iff (z w : Int) : (z : ℝ)≤(w : ℝ) ↔ z≤w :=
  Int.cast_le
theorem real_cast_int_bit (b : Bool) : (bit b : ℝ)=realBit b := by
  cases b <;> simp [bit,realBit]
theorem real_cast_int_sum_fn (n : Nat) (f : Fin n → Int) : ((List.ofFn f).sum : ℝ)=∑ i, (f i : ℝ) := by rw [List.sum_ofFn,Int.cast_sum]
noncomputable def realIntegerQuadraticEnergy {n : Nat} (q : Quadratic n) (x : Assignment n) : ℝ :=
  (q.constant : ℝ)+(∑ i, (q.linear i : ℝ)*realBit (x i))+
    ∑ i, ∑ j, if i.val<j.val then (q.pair i j : ℝ)*realBit (x i)*realBit (x j) else 0
theorem real_integer_quadratic_energy {n : Nat} (q : Quadratic n) (x : Assignment n) : realIntegerQuadraticEnergy q x=(q.eval x : ℝ) := by
  simp only [realIntegerQuadraticEnergy,Quadratic.eval,Int.cast_add,
    real_cast_int_sum_fn,Int.cast_mul,real_cast_int_bit,apply_ite,Int.cast_zero]
theorem real_quadratic_matrix_diagonal_and_pairs {n : Nat} (Q : Fin n → Fin n → ℝ) (x : Fin n → ℝ) : realQuadraticMatrix Q x= (∑ i, x i * Q i i * x i)+ ∑ i, ∑ j, if i<j then x i * (Q i j+Q j i) * x j else 0 := by
  let f : Fin n → Fin n → ℝ := fun i j => x i * Q i j * x j
  have partition : ∀ i j,
      f i j=(if i=j then f i j else 0)+
        (if i<j then f i j else 0)+(if j<i then f i j else 0) := by
    intro i j
    rcases lt_trichotomy i j with h | h | h
    · have hij : i≠j := ne_of_lt h
      have hnot : ¬j<i := not_lt_of_ge (le_of_lt h); simp only [hij,h,hnot,ite_true,ite_false,zero_add,add_zero]
    · subst j
      simp
    · have hij : i≠j := Ne.symm (ne_of_lt h)
      have hnot : ¬i<j := not_lt_of_ge (le_of_lt h); simp only [hij,h,hnot,ite_true,ite_false,zero_add,add_zero]
  have split_sum : realQuadraticMatrix Q x=
      (∑ i, f i i)+(∑ i, ∑ j, if i<j then f i j else 0)+
        (∑ i, ∑ j, if j<i then f i j else 0) := by
    unfold realQuadraticMatrix
    calc
      (∑ i, ∑ j, x i * Q i j * x j)=
          ∑ i, ∑ j, ((if i=j then f i j else 0)+
            (if i<j then f i j else 0)+(if j<i then f i j else 0)) := by
        apply Finset.sum_congr rfl; intro i _; apply Finset.sum_congr rfl; intro j _; exact partition i j
      _ = _ := by simp only [Finset.sum_add_distrib,Finset.sum_ite_eq,Finset.mem_univ,ite_true]
  have flipped : (∑ i, ∑ j, if j<i then f i j else 0)=
      ∑ i, ∑ j, if i<j then x i * Q j i * x j else 0 := by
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
  rw [←real_integer_quadratic_matrix_energy,real_integer_quadratic_energy,
    real_degree_join_assignment]
theorem real_joined_matrix_realizes_cost_of_int {n m : Nat} (q : Quadratic (n+m)) (cost : Assignment n → Int) (he : RealizesCost (fun (x : Assignment n) (a : Assignment m) => q.eval (joinAssignment x a)) cost) : RealRealizesCost (realJoinedIntegerMatrixEnergy q) (fun x => (cost x : ℝ)) := by
  constructor
  · intro x a
    rw [real_joined_integer_matrix_eval]; exact (real_cast_int_le_iff _ _).mpr (he.lower_bound x a)
  · intro x
    obtain ⟨a,ha⟩:=he.attained x; refine ⟨a,?_⟩; rw [real_joined_integer_matrix_eval,ha]

section GreedyIncidence

structure PairIncidenceRow (α κ : Type) where
  payload : α
  first : κ
  rest : List κ

variable {α κ : Type} [BEq κ]

def pairIncidenceKeys (r : PairIncidenceRow α κ) : List κ :=
  r.first :: r.rest

def pairIncidenceHit (p : κ) (r : PairIncidenceRow α κ) : Bool :=
  (pairIncidenceKeys r).contains p

def pairIncidenceCandidates (rs : List (PairIncidenceRow α κ)) : List κ :=
  rs.flatMap pairIncidenceKeys

def pairIncidenceTake (rs : List (PairIncidenceRow α κ)) (p : κ) :
    List (PairIncidenceRow α κ) :=
  rs.filter (pairIncidenceHit p)

def pairIncidenceLeave (rs : List (PairIncidenceRow α κ)) (p : κ) :
    List (PairIncidenceRow α κ) :=
  rs.filter (fun r => !pairIncidenceHit p r)

def pairIncidenceFrequency (rs : List (PairIncidenceRow α κ)) (p : κ) : Nat :=
  (pairIncidenceTake rs p).length

def pairIncidenceBestFrom (rs : List (PairIncidenceRow α κ)) :
    κ → List κ → κ
  | best, [] => best
  | best, p :: ps =>
    pairIncidenceBestFrom rs
      (if pairIncidenceFrequency rs best < pairIncidenceFrequency rs p then p else best) ps

def pairIncidenceChosen (r : PairIncidenceRow α κ)
    (rs : List (PairIncidenceRow α κ)) : κ :=
  pairIncidenceBestFrom (r :: rs) r.first (pairIncidenceCandidates (r :: rs))

def pairIncidenceGreedyFuel : Nat → List (PairIncidenceRow α κ) →
    List (κ × List (PairIncidenceRow α κ))
  | 0, _ => []
  | _ + 1, [] => []
  | fuel + 1, r :: rs =>
    let p := pairIncidenceChosen r rs
    (p, pairIncidenceTake (r :: rs) p) ::
      pairIncidenceGreedyFuel fuel (pairIncidenceLeave (r :: rs) p)

def pairIncidenceRemainderFuel : Nat → List (PairIncidenceRow α κ) →
    List (PairIncidenceRow α κ)
  | 0, rs => rs
  | _ + 1, [] => []
  | fuel + 1, r :: rs =>
    pairIncidenceRemainderFuel fuel
      (pairIncidenceLeave (r :: rs) (pairIncidenceChosen r rs))

def pairIncidenceGreedy (rs : List (PairIncidenceRow α κ)) :
    List (κ × List (PairIncidenceRow α κ)) :=
  pairIncidenceGreedyFuel rs.length rs

private theorem scanNeverDrops (rs : List (PairIncidenceRow α κ)) (ps : List κ)
    (best : κ) : pairIncidenceFrequency rs best ≤
      pairIncidenceFrequency rs (pairIncidenceBestFrom rs best ps) := by
  induction ps generalizing best with
  | nil => exact Nat.le_refl _
  | cons p ps ih =>
    by_cases hp : pairIncidenceFrequency rs best < pairIncidenceFrequency rs p
    · simp only [pairIncidenceBestFrom, ite_eq_left hp]
      exact Nat.le_trans (Nat.le_of_lt hp) (ih p)
    · simpa only [pairIncidenceBestFrom, ite_eq_right hp] using ih best

private theorem leaveShorter [LawfulBEq κ] (r : PairIncidenceRow α κ)
    (rs : List (PairIncidenceRow α κ)) :
    (pairIncidenceLeave (r :: rs) (pairIncidenceChosen r rs)).length < (r :: rs).length := by
  let p := pairIncidenceChosen r rs
  have initial : 0 < pairIncidenceFrequency (r :: rs) r.first := by
    have found : r ∈ pairIncidenceTake (r :: rs) r.first :=
      List.mem_filter.mpr ⟨by simp, by simp [pairIncidenceHit, pairIncidenceKeys]⟩
    exact List.length_pos_of_mem found
  have chosen : 0 < (pairIncidenceTake (r :: rs) p).length :=
    Nat.lt_of_lt_of_le initial (scanNeverDrops _ _ _)
  obtain ⟨covered, hm⟩ := List.exists_mem_of_ne_nil _ (List.ne_nil_of_length_pos chosen)
  have ⟨hrow, hhit⟩ := List.mem_filter.mp hm
  change ((r :: rs).filter (fun row => !pairIncidenceHit p row)).length < (r :: rs).length
  apply Nat.lt_of_le_of_ne (List.length_filter_le _ _)
  intro he
  have hkeep := (List.length_filter_eq_length_iff.mp he) covered hrow
  simp [hhit] at hkeep

theorem pair_incidence_greedy_terminates [LawfulBEq κ] (fuel : Nat)
    (rs : List (PairIncidenceRow α κ)) (hf : rs.length ≤ fuel) :
    pairIncidenceRemainderFuel fuel rs = [] := by
  induction fuel generalizing rs with
  | zero =>
    cases rs with
    | nil => rfl
    | cons r rs => simp at hf
  | succ fuel ih =>
    cases rs with
    | nil => rfl
    | cons r rs =>
      exact ih _ (Nat.le_of_lt_succ (Nat.lt_of_lt_of_le (leaveShorter r rs) hf))

end GreedyIncidence

def ternaryPairIncidenceRow {α κ : Type} (payload : α) (ab ac bc : κ) : PairIncidenceRow α κ :=
  ⟨payload,ab,[ac,bc]⟩

abbrev GroupedLiteral (n : Nat) := Fin n × Bool
abbrev GroupedLiteralPair (n : Nat) := GroupedLiteral n × GroupedLiteral n

structure GroupedTernaryClause (n : Nat) where
  first : GroupedLiteral n
  second : GroupedLiteral n
  third : GroupedLiteral n
  weight : Int

def groupedLiteralEval {n : Nat} (literal : GroupedLiteral n) (x : Assignment n) : Bool :=
  Bool.xor (x literal.1) literal.2

def groupedClauseHolds {n : Nat} (c : GroupedTernaryClause n) (x : Assignment n) : Bool :=
  (groupedLiteralEval c.first x || groupedLiteralEval c.second x) ||
    groupedLiteralEval c.third x

def groupedLiteralCode {n : Nat} (literal : GroupedLiteral n) : Nat :=
  2*literal.1.val+(if literal.2 then 1 else 0)

def groupedCanonicalPair {n : Nat} (a b : GroupedLiteral n) : GroupedLiteralPair n :=
  if groupedLiteralCode a≤groupedLiteralCode b then (a,b) else (b,a)

def groupedClauseIncidence {n : Nat} (c : GroupedTernaryClause n) :
    PairIncidenceRow (GroupedTernaryClause n) (GroupedLiteralPair n) :=
  ternaryPairIncidenceRow c (groupedCanonicalPair c.first c.second)
    (groupedCanonicalPair c.first c.third) (groupedCanonicalPair c.second c.third)

def groupedPairRemainingLiteral {n : Nat} (c : GroupedTernaryClause n)
    (p : GroupedLiteralPair n) : GroupedLiteral n :=
  if p=groupedCanonicalPair c.first c.second then c.third
  else if p=groupedCanonicalPair c.first c.third then c.second
  else c.first

def groupedSharedSignTag (a b c : Bool) : Fin 8 :=
  match a,b,c with
  | false,false,false => 0
  | false,false,true => 1
  | false,true,false => 2
  | true,false,false => 3
  | false,true,true => 4
  | true,false,true => 5
  | true,true,false => 6
  | true,true,true => 7

structure SharedTernaryClause (n : Nat) where
  tag : Fin 8
  third : Fin n
  weight : Int

def groupedPairSharedClause {n : Nat} (c : GroupedTernaryClause n)
    (p : GroupedLiteralPair n) : SharedTernaryClause n :=
  { tag := groupedSharedSignTag p.1.2 p.2.2 (groupedPairRemainingLiteral c p).2
    third := (groupedPairRemainingLiteral c p).1
    weight := c.weight }

def groupedClauseUnitCost {n : Nat} (c : GroupedTernaryClause n) (x : Assignment n) : Int :=
  if groupedClauseHolds c x then 0 else 1

def groupedClauseInputRows {n : Nat} (cs : List (GroupedTernaryClause n)) :
    List (PairIncidenceRow (GroupedTernaryClause n) (GroupedLiteralPair n)) :=
  cs.map groupedClauseIncidence

def groupedGreedyChunks {n : Nat} (cs : List (GroupedTernaryClause n)) :
    List (GroupedLiteralPair n ×
      List (PairIncidenceRow (GroupedTernaryClause n) (GroupedLiteralPair n))) :=
  pairIncidenceGreedy (groupedClauseInputRows cs)

def groupedOriginalCost {n : Nat} (cs : List (GroupedTernaryClause n))
    (x : Assignment n) : Int :=
  coreIntSum (cs.map (fun c => c.weight*groupedClauseUnitCost c x))

def ternaryAuxiliaryAssignment (a b c s : Bool) : Assignment 4 :=
  fun i => if i.val = 0 then a else if i.val = 1 then b else if i.val = 2 then c else s

def olderSharedClause01Predicate (a b c : Bool) : Bool := ((a || b) || c)

def olderSharedClause01Terms : List (QTerm 4) := [QTerm.linear (-1) 1, QTerm.linear (-1) 2, QTerm.product 1 1 2, QTerm.product (-1) 0 3, QTerm.product 1 1 3, QTerm.product 1 2 3, QTerm.constant 1]

def olderSharedClause02Predicate (a b c : Bool) : Bool := ((a || b) || (!c))

def olderSharedClause02Terms : List (QTerm 4) := [QTerm.linear 1 2, QTerm.product (-1) 1 2, QTerm.product (-1) 0 3, QTerm.product 1 1 3, QTerm.product (-1) 2 3, QTerm.linear 1 3]

def olderSharedClause03Predicate (a b c : Bool) : Bool := ((a || (!b)) || c)

def olderSharedClause03Terms : List (QTerm 4) := [QTerm.linear 1 1, QTerm.product (-1) 0 1, QTerm.product 1 0 2, QTerm.product (-1) 1 2, QTerm.product (-1) 0 3, QTerm.product 1 1 3, QTerm.product (-1) 2 3, QTerm.linear 1 3]

def olderSharedClause04Predicate (a b c : Bool) : Bool := (((!a) || b) || c)

def olderSharedClause04Terms : List (QTerm 4) := [QTerm.linear 1 0, QTerm.product (-1) 0 1, QTerm.product (-1) 0 3, QTerm.product 1 1 3, QTerm.product (-1) 2 3, QTerm.linear 1 3]

def olderSharedClause05Predicate (a b c : Bool) : Bool := ((a || (!b)) || (!c))

def olderSharedClause05Terms : List (QTerm 4) := [QTerm.linear 1 0, QTerm.product (-1) 0 1, QTerm.product (-1) 0 2, QTerm.product 1 1 2, QTerm.product (-1) 0 3, QTerm.product 1 1 3, QTerm.product 1 2 3]

def olderSharedClause06Predicate (a b c : Bool) : Bool := (((!a) || b) || (!c))

def olderSharedClause06Terms : List (QTerm 4) := [QTerm.linear 1 0, QTerm.product (-1) 0 1, QTerm.product (-1) 0 3, QTerm.product 1 1 3, QTerm.product 1 2 3]

def olderSharedClause07Predicate (a b c : Bool) : Bool := (((!a) || (!b)) || c)

def olderSharedClause07Terms : List (QTerm 4) := [QTerm.linear 1 0, QTerm.product (-1) 0 2, QTerm.product (-1) 0 3, QTerm.product 1 1 3, QTerm.product 1 2 3]

def olderSharedClause08Predicate (a b c : Bool) : Bool := (((!a) || (!b)) || (!c))

def olderSharedClause08Terms : List (QTerm 4) := [QTerm.product 1 0 2, QTerm.product (-1) 0 3, QTerm.product 1 1 3, QTerm.product (-1) 2 3, QTerm.linear 1 3]

def olderSharedSelectedPredicate (tag : Fin 8) (a b c : Bool) : Bool :=
  match tag.val with
  | 0 => olderSharedClause01Predicate a b c
  | 1 => olderSharedClause02Predicate a b c
  | 2 => olderSharedClause03Predicate a b c
  | 3 => olderSharedClause04Predicate a b c
  | 4 => olderSharedClause05Predicate a b c
  | 5 => olderSharedClause06Predicate a b c
  | 6 => olderSharedClause07Predicate a b c
  | _ => olderSharedClause08Predicate a b c

def olderSharedSelectedTerms (tag : Fin 8) : List (QTerm 4) :=
  match tag.val with
  | 0 => olderSharedClause01Terms
  | 1 => olderSharedClause02Terms
  | 2 => olderSharedClause03Terms
  | 3 => olderSharedClause04Terms
  | 4 => olderSharedClause05Terms
  | 5 => olderSharedClause06Terms
  | 6 => olderSharedClause07Terms
  | _ => olderSharedClause08Terms

-- Share the matcher with reindexTerm, as in the transport module.
set_option bootstrap.genMatcherCode false in
def scaleTerm {n : Nat} (weight : Int) : QTerm n → QTerm n
  | .constant v => .constant (weight * v)
  | .linear v i => .linear (weight * v) i
  | .product v i j => .product (weight * v) i j

def scaleTerms {n : Nat} (weight : Int) (ts : List (QTerm n)) : List (QTerm n) :=
  ts.map (scaleTerm weight)

def sharedClauseIndex {n : Nat} (a b c : Fin n) : Fin 4 → Fin (n+1) :=
  fun i => if i.val = 0 then a.castSucc else if i.val = 1 then b.castSucc
    else if i.val = 2 then c.castSucc else Fin.last n

def sharedClauseTerms {n : Nat} (a b : Fin n) (c : SharedTernaryClause n) :
    List (QTerm (n+1)) :=
  scaleTerms c.weight
    (reindexTerms (sharedClauseIndex a b c.third) (olderSharedSelectedTerms c.tag))

def sharedClauseFamilyQubo {n : Nat} (a b : Fin n) (cs : List (SharedTernaryClause n)) :
    Quadratic (n+1) :=
  termsCompile (cs.flatMap (sharedClauseTerms a b))

def familyLeftWires (n m k : Nat) : Fin (n+m) → Fin (n+(m+k)) :=
  fun i => ⟨i.val,by have hi := i.isLt; omega⟩

def familyTailWires (n m k : Nat) : Fin (n+k) → Fin (n+(m+k)) :=
  fun i => if h : i.val < n then ⟨i.val,by omega⟩ else
    ⟨i.val+m,by have hi := i.isLt; omega⟩

abbrev GroupedChunk (n : Nat) := GroupedLiteralPair n ×
  List (PairIncidenceRow (GroupedTernaryClause n) (GroupedLiteralPair n))

def groupedChunkRows {n : Nat} (chunk : GroupedChunk n) : List (SharedTernaryClause n) :=
  chunk.2.map (fun r => groupedPairSharedClause r.payload chunk.1)

def groupedChunkQubo {n : Nat} (chunk : GroupedChunk n) : Quadratic (n+1) :=
  sharedClauseFamilyQubo chunk.1.1.1 chunk.1.2.1 (groupedChunkRows chunk)

abbrev groupedChunksAuxiliaryCount {n : Nat} : List (GroupedChunk n) → Nat
  | [] => 0
  | _::chunks => 1+groupedChunksAuxiliaryCount chunks

def groupedChunksTerms {n : Nat} :
    (chunks : List (GroupedChunk n)) → List (QTerm (n+groupedChunksAuxiliaryCount chunks))
  | [] => []
  | chunk::chunks =>
    reindexTerms (familyLeftWires n 1 (groupedChunksAuxiliaryCount chunks))
      (quadraticTermList (groupedChunkQubo chunk)) ++
    reindexTerms (familyTailWires n 1 (groupedChunksAuxiliaryCount chunks))
      (groupedChunksTerms chunks)

def groupedChunksQubo {n : Nat} (chunks : List (GroupedChunk n)) :
    Quadratic (n+groupedChunksAuxiliaryCount chunks) :=
  termsCompile (groupedChunksTerms chunks)

def groupedGreedyQubo {n : Nat} (cs : List (GroupedTernaryClause n)) :
    Quadratic (n+groupedChunksAuxiliaryCount (groupedGreedyChunks cs)) :=
  groupedChunksQubo (groupedGreedyChunks cs)

noncomputable def groupedRealGreedyEnergy {n : Nat}
    (cs : List (GroupedTernaryClause n)) :
    Assignment n → Assignment (groupedChunksAuxiliaryCount (groupedGreedyChunks cs)) → ℝ :=
  realJoinedIntegerMatrixEnergy (groupedGreedyQubo cs)

private theorem pairOr {n : Nat} (a b : GroupedLiteral n) (x : Assignment n) :
    (groupedLiteralEval (groupedCanonicalPair a b).1 x ||
      groupedLiteralEval (groupedCanonicalPair a b).2 x) =
      (groupedLiteralEval a x || groupedLiteralEval b x) := by
  unfold groupedCanonicalPair
  split <;> simp [Bool.or_comm]

private theorem orientation {n : Nat} (c : GroupedTernaryClause n) (p : GroupedLiteralPair n)
    (hp : p ∈ pairIncidenceKeys (groupedClauseIncidence c)) (x : Assignment n) :
    ((groupedLiteralEval p.1 x || groupedLiteralEval p.2 x) ||
      groupedLiteralEval (groupedPairRemainingLiteral c p) x) = groupedClauseHolds c x := by
  change p ∈ [groupedCanonicalPair c.first c.second, groupedCanonicalPair c.first c.third,
    groupedCanonicalPair c.second c.third] at hp
  by_cases h₁ : p = groupedCanonicalPair c.first c.second
  · subst p
    simp [groupedPairRemainingLiteral, pairOr, groupedClauseHolds]
  · by_cases h₂ : p = groupedCanonicalPair c.first c.third
    · subst p
      simp [groupedPairRemainingLiteral, h₁, pairOr, groupedClauseHolds,
        Bool.or_assoc, Bool.or_left_comm, Bool.or_comm]
    · have h₃ : p = groupedCanonicalPair c.second c.third := by
        simpa [h₁, h₂] using hp
      subst p
      simp [groupedPairRemainingLiteral, h₁, h₂, pairOr, groupedClauseHolds,
        Bool.or_assoc, Bool.or_comm]

private theorem signTag (f g h a b c : Bool) :
    olderSharedSelectedPredicate (groupedSharedSignTag f g h) a b c =
      ((Bool.xor a f || Bool.xor b g) || Bool.xor c h) := by
  cases f <;> cases g <;> cases h <;> cases a <;> cases b <;> cases c <;> decide

private theorem gadgetBound :
    ∀ (tag : Fin 8) (a b c z : Bool),
      let cost : Int := if olderSharedSelectedPredicate tag a b c then 0 else 1
      let energy := fun s =>
        termsEval (olderSharedSelectedTerms tag) (ternaryAuxiliaryAssignment a b c s)
      cost ≤ energy z ∧ energy (a && !b) = cost := by decide

private theorem scaledTerms {n : Nat} (w : Int) (ts : List (QTerm n)) (x : Assignment n) :
    termsEval (scaleTerms w ts) x = w * termsEval ts x := by
  induction ts with
  | nil => simp [scaleTerms, termsEval]
  | cons t ts ih =>
    have step : termEval x (scaleTerm w t) = w * termEval x t := by
      cases t <;> simp [scaleTerm, termEval, Int.mul_assoc]
    simp only [scaleTerms, termsEval, List.map_cons, List.sum_cons] at *
    rw [step, ih, Int.mul_add]

private theorem gadgetWires {n : Nat} (a b c : Fin n) (x : Assignment n) (s : Assignment 1) :
    (fun i => joinAssignment x s (sharedClauseIndex a b c i)) =
      ternaryAuxiliaryAssignment (x a) (x b) (x c) (s 0) := by
  funext i
  have hi : i.val = 0 ∨ i.val = 1 ∨ i.val = 2 ∨ i.val = 3 := by omega
  rcases hi with h | h | h | h <;>
    simp [sharedClauseIndex, ternaryAuxiliaryAssignment, joinAssignment, h, a.isLt, b.isLt, c.isLt]

private abbrev SignedPair (n : Nat) := GroupedLiteralPair n
private abbrev Row (n : Nat) := PairIncidenceRow (GroupedTernaryClause n) (SignedPair n)

private def paid {n : Nat} (x : Assignment n) (r : Row n) : Int :=
  r.payload.weight * groupedClauseUnitCost r.payload x

private def rowTotal {n : Nat} (x : Assignment n) (rs : List (Row n)) : Int :=
  (rs.map (paid x)).sum

private def chunkTotal {n : Nat} (x : Assignment n) (g : GroupedChunk n) : Int :=
  rowTotal x g.2

private theorem rowSplit {n : Nat} (x : Assignment n) (p : SignedPair n) (rs : List (Row n)) :
    rowTotal x (pairIncidenceTake rs p) + rowTotal x (pairIncidenceLeave rs p) =
      rowTotal x rs := by
  induction rs with
  | nil => rfl
  | cons r rs ih =>
    cases ht : pairIncidenceHit p r <;>
      simp [pairIncidenceTake, pairIncidenceLeave, ht, rowTotal] at ih ⊢ <;> omega

private theorem partitionCost {n : Nat} (x : Assignment n) (fuel : Nat) (rs : List (Row n)) :
    ((pairIncidenceGreedyFuel fuel rs).map (chunkTotal x)).sum +
      rowTotal x (pairIncidenceRemainderFuel fuel rs) = rowTotal x rs := by
  induction fuel generalizing rs with
  | zero => simp [pairIncidenceGreedyFuel, pairIncidenceRemainderFuel]
  | succ fuel ih =>
    cases rs with
    | nil => rfl
    | cons r rs =>
      let p := pairIncidenceChosen r rs
      have step := ih (pairIncidenceLeave (r :: rs) p)
      have split := rowSplit x p (r :: rs)
      change rowTotal x (pairIncidenceTake (r :: rs) p) +
        ((pairIncidenceGreedyFuel fuel (pairIncidenceLeave (r :: rs) p)).map (chunkTotal x)).sum +
        rowTotal x (pairIncidenceRemainderFuel fuel (pairIncidenceLeave (r :: rs) p)) = _
      omega

private theorem partitionRows {n : Nat} (fuel : Nat) (rs : List (Row n)) :
    ∀ g ∈ pairIncidenceGreedyFuel fuel rs, ∀ r ∈ g.2,
      r ∈ rs ∧ g.1 ∈ pairIncidenceKeys r := by
  induction fuel generalizing rs with
  | zero => simp [pairIncidenceGreedyFuel]
  | succ fuel ih =>
    cases rs with
    | nil => simp [pairIncidenceGreedyFuel]
    | cons head tail =>
      intro g hg r hr
      rcases List.mem_cons.mp hg with same | later
      · subst g
        have hit := List.mem_filter.mp hr
        exact ⟨hit.1, List.contains_iff_mem.mp hit.2⟩
      · have found := ih _ g later r hr
        exact ⟨(List.mem_filter.mp found.1).1, found.2⟩

private theorem paidRow {n : Nat} (x : Assignment n) (r : Row n) (p : SignedPair n)
    (hp : p ∈ pairIncidenceKeys (groupedClauseIncidence r.payload)) (hw : 0 ≤ r.payload.weight)
    (s : Assignment 1) :
    let c := groupedPairSharedClause r.payload p
    let energy := fun t : Assignment 1 =>
      termsEval (sharedClauseTerms p.1.1 p.2.1 c) (joinAssignment x t)
    paid x r ≤ energy s ∧ energy (fun _ => x p.1.1 && !(x p.2.1)) = paid x r := by
  let c := groupedPairSharedClause r.payload p
  have pred : olderSharedSelectedPredicate c.tag (x p.1.1) (x p.2.1) (x c.third) =
      groupedClauseHolds r.payload x := by
    change olderSharedSelectedPredicate (groupedSharedSignTag p.1.2 p.2.2
      (groupedPairRemainingLiteral r.payload p).2) _ _ _ = _
    rw [signTag]
    exact orientation r.payload p hp x
  have evaluated (t : Assignment 1) :
      termsEval (sharedClauseTerms p.1.1 p.2.1 c) (joinAssignment x t) =
        r.payload.weight * termsEval (olderSharedSelectedTerms c.tag)
          (ternaryAuxiliaryAssignment (x p.1.1) (x p.2.1) (x c.third) (t 0)) := by
    rw [sharedClauseTerms, scaledTerms, reindex_terms_eval, gadgetWires]
    rfl
  obtain ⟨lo, eq⟩ := gadgetBound c.tag (x p.1.1) (x p.2.1) (x c.third) (s 0)
  dsimp only at lo eq
  rw [pred] at lo eq
  refine ⟨?_, ?_⟩
  · change paid x r ≤ termsEval (sharedClauseTerms p.1.1 p.2.1 c) (joinAssignment x s)
    rw [evaluated]
    exact Int.mul_le_mul_of_nonneg_left lo hw
  · change termsEval (sharedClauseTerms p.1.1 p.2.1 c)
        (joinAssignment x (fun _ : Fin 1 => x p.1.1 && !(x p.2.1))) = paid x r
    rw [evaluated]
    exact congrArg (fun e => r.payload.weight * e) eq

private theorem sumBounds {α : Type} (rs : List α) (a b : α → Int)
    (h : ∀ r ∈ rs, a r ≤ b r) : (rs.map a).sum ≤ (rs.map b).sum := by
  induction rs with
  | nil => exact Int.le_refl _
  | cons r rs ih =>
    exact Int.add_le_add (h r (by simp)) (ih (fun u hu => h u (by simp [hu])))

private theorem chunkBounds {n : Nat} (x : Assignment n) (g : GroupedChunk n)
    (valid : ∀ r ∈ g.2, g.1 ∈ pairIncidenceKeys (groupedClauseIncidence r.payload) ∧
      0 ≤ r.payload.weight) :
    RealizesCost (fun (_ : Unit) (s : Assignment 1) =>
      (groupedChunkQubo g).eval (joinAssignment x s)) (fun _ => chunkTotal x g) := by
  let e (s : Assignment 1) (r : Row n) :=
    termsEval (sharedClauseTerms g.1.1.1 g.1.2.1 (groupedPairSharedClause r.payload g.1))
      (joinAssignment x s)
  have eq (s : Assignment 1) : (groupedChunkQubo g).eval (joinAssignment x s) =
      (g.2.map (e s)).sum := by
    rw [groupedChunkQubo, sharedClauseFamilyQubo, termsCompile_correct, flatmap_terms_eval,
      groupedChunkRows, List.map_map]
    rfl
  constructor
  · intro _ s
    rw [eq]
    exact sumBounds g.2 _ _ (fun r hr => (paidRow x r g.1 (valid r hr).1 (valid r hr).2 s).1)
  · intro _
    refine ⟨fun _ => x g.1.1.1 && !(x g.1.2.1), ?_⟩
    rw [eq]
    apply congrArg List.sum
    exact List.map_congr_left (fun r hr =>
      (paidRow x r g.1 (valid r hr).1 (valid r hr).2 (fun _ => false)).2)

private theorem splitJoin (n m : Nat) (s : Assignment (n+m)) :
    joinAssignment (fun i => s (inputIndex n m i)) (fun i => s (auxIndex n m i)) = s := by
  funext i
  by_cases h : i.val < n
  · simp [joinAssignment, inputIndex, h]
  · simp only [joinAssignment, h, dite_false, auxIndex]
    congr 1
    apply Fin.ext
    change n + (i.val - n) = i.val
    omega

private theorem layoutLeft {n m k : Nat} (x : Assignment n) (s : Assignment m)
    (t : Assignment k) :
    (fun i => joinAssignment x (joinAssignment s t) (familyLeftWires n m k i)) =
      joinAssignment x s := by
  funext i
  by_cases h : i.val < n
  · simp [familyLeftWires, joinAssignment, h]
  · have inLeft : i.val - n < m := by have := i.isLt; omega
    simp [familyLeftWires, joinAssignment, h, inLeft]

private theorem layoutTail {n m k : Nat} (x : Assignment n) (s : Assignment m)
    (t : Assignment k) :
    (fun i => joinAssignment x (joinAssignment s t) (familyTailWires n m k i)) =
      joinAssignment x t := by
  funext i
  by_cases h : i.val < n
  · simp [familyTailWires, joinAssignment, h]
  · have beyondPrimary : ¬ i.val+m < n := by omega
    have beyondLeft : ¬ i.val+m-n < m := by omega
    have shift : i.val+m-n-m = i.val-n := by omega
    simp [familyTailWires, joinAssignment, h, beyondPrimary, beyondLeft, shift]

private theorem appendChunk {n : Nat} (g : GroupedChunk n) (gs : List (GroupedChunk n))
    (x : Assignment n) (s : Assignment 1) (t : Assignment (groupedChunksAuxiliaryCount gs)) :
    (groupedChunksQubo (g :: gs)).eval (joinAssignment x (joinAssignment s t)) =
      (groupedChunkQubo g).eval (joinAssignment x s) +
        (groupedChunksQubo gs).eval (joinAssignment x t) := by
  simp only [groupedChunksQubo, termsCompile_correct, groupedChunksTerms, termsEval_append,
    reindex_terms_eval, layoutLeft, layoutTail, quadratic_term_list_eval]

private theorem allChunks {n : Nat} (x : Assignment n) (gs : List (GroupedChunk n))
    (valid : ∀ g ∈ gs, ∀ r ∈ g.2,
      g.1 ∈ pairIncidenceKeys (groupedClauseIncidence r.payload) ∧ 0 ≤ r.payload.weight) :
    RealizesCost (fun (_ : Unit) (s : Assignment (groupedChunksAuxiliaryCount gs)) =>
      (groupedChunksQubo gs).eval (joinAssignment x s)) (fun _ => (gs.map (chunkTotal x)).sum) := by
  induction gs with
  | nil =>
    exact ⟨fun _ _ => by simp [groupedChunksQubo, termsCompile_correct, groupedChunksTerms, termsEval],
      fun _ => ⟨Fin.elim0, by simp [groupedChunksQubo, termsCompile_correct, groupedChunksTerms, termsEval]⟩⟩
  | cons g gs ih =>
    have head := chunkBounds x g (valid g (by simp))
    have tail := ih (fun t ht => valid t (by simp [ht]))
    constructor
    · intro _ s
      let a : Assignment 1 := fun i => s (inputIndex 1 (groupedChunksAuxiliaryCount gs) i)
      let b : Assignment (groupedChunksAuxiliaryCount gs) :=
        fun i => s (auxIndex 1 (groupedChunksAuxiliaryCount gs) i)
      have same : joinAssignment a b = s := splitJoin _ _ s
      rw [← same, appendChunk]
      exact Int.add_le_add (head.lower_bound () a) (tail.lower_bound () b)
    · intro _
      obtain ⟨a, ha⟩ := head.attained ()
      obtain ⟨b, hb⟩ := tail.attained ()
      exact ⟨joinAssignment a b, by rw [appendChunk, ha, hb]; rfl⟩

theorem grouped_real_greedy_weighted_maxsat {n : Nat}
    (cs : List (GroupedTernaryClause n)) (hw : ∀ c∈cs,0≤c.weight) :
    RealRealizesCost (groupedRealGreedyEnergy cs) (fun x=>(groupedOriginalCost cs x : ℝ)) := by
  unfold groupedRealGreedyEnergy
  apply real_joined_matrix_realizes_cost_of_int
  let rs := groupedClauseInputRows cs
  have valid (g : GroupedChunk n) (hg : g ∈ groupedGreedyChunks cs) (r : Row n) (hr : r ∈ g.2) :
      g.1 ∈ pairIncidenceKeys (groupedClauseIncidence r.payload) ∧ 0 ≤ r.payload.weight := by
    obtain ⟨original, keys⟩ := partitionRows rs.length rs g hg r hr
    obtain ⟨c, hc, rfl⟩ := List.mem_map.mp original
    exact ⟨keys, hw c hc⟩
  have payload (c : GroupedTernaryClause n) :
      (groupedClauseIncidence c).payload = c := rfl
  have cost (x : Assignment n) :
      ((groupedGreedyChunks cs).map (chunkTotal x)).sum = groupedOriginalCost cs x := by
    have h := partitionCost x rs.length rs
    rw [pair_incidence_greedy_terminates _ _ (Nat.le_refl _)] at h
    simpa [rs, groupedClauseInputRows, rowTotal, paid, groupedOriginalCost, payload,
      groupedGreedyChunks, pairIncidenceGreedy, List.map_map, Function.comp_def] using h
  constructor
  · intro x s
    rw [← cost x]
    exact (allChunks x (groupedGreedyChunks cs) valid).lower_bound () s
  · intro x
    rw [← cost x]
    exact (allChunks x (groupedGreedyChunks cs) valid).attained ()

end CryptoQUBO
