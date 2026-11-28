module
public import Mathlib.Data.Finset.Image
public import Mathlib.Data.Finset.Range
public import Mathlib.Data.Fintype.Fin
public import Mathlib.Data.List.FinRange
public import Mathlib.Tactic.Abel
public import Mathlib.Algebra.MvPolynomial.Degrees
public import Mathlib.Algebra.MvPolynomial.Eval
public import Mathlib.Data.Fintype.BigOperators
public import Mathlib.Algebra.BigOperators.Fin
/-! Exact signed covering width and Boolean complement evaluation.
The final assembly uses the independently checked unsigned cost and selector statements. -/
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
def Nonnegative {X A : Type} (energy : X → A → Int) : Prop :=
  ∀ x a, 0 ≤ energy x a

structure Encodes {X A : Type} (energy : X → A → Int) (relation : X → Prop) : Prop where
  nonnegative : Nonnegative energy
  zero_iff : ∀ x, (∃ a, energy x a = 0) ↔ relation x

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
def joinAssignment {arity aux : Nat} (x : Assignment arity) (s : Assignment aux) : Assignment (arity + aux) := fun i =>
  if h : i.val < arity then x ⟨i.val, h⟩ else
    s ⟨i.val - arity, by have hi := i.isLt; omega⟩
def natBit (b : Bool) : Nat := if b then 1 else 0
def population : (arity : Nat) → Assignment arity → Nat
  | 0, _ => 0
  | arity + 1, x => natBit (x 0) + population arity (fun i => x i.succ)
def disjunction : (arity : Nat) → Assignment arity → Bool
  | 0, _ => false
  | arity + 1, x => x 0 || disjunction arity (fun i => x i.succ)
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
theorem termsEval_append {n : Nat} (a b : List (QTerm n)) (x : Assignment n) :
    termsEval (a ++ b) x = termsEval a x + termsEval b x := by
  simp [termsEval, List.sum_append]

theorem flatmap_terms_eval {n : Nat} {C : Type} (terms : C → List (QTerm n)) (cs : List C) (x : Assignment n) : termsEval (cs.flatMap terms) x = (cs.map (fun c => termsEval (terms c) x)).sum := by
  induction cs with
  | nil => simp [termsEval]
  | cons c cs ih =>
    simp only [List.flatMap_cons,List.map_cons,List.sum_cons]
    rw [termsEval_append,ih]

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

private theorem source_step_preserves_length (s : OlderCoveringSourceState) :
    (olderCoveringSourceStep s).1.length = s.1.length := by
  obtain ⟨xs, i, d⟩ := s
  by_cases done : d = 0
  · simp [olderCoveringSourceStep, done]
  · by_cases carry : xs[i]?.getD 0 < d <;> simp [olderCoveringSourceStep, done, carry]

private theorem source_run_preserves_length (fuel : Nat) (s : OlderCoveringSourceState) :
    (olderCoveringSourceRun fuel s).1.length = s.1.length := by
  induction fuel generalizing s with
  | zero => rfl
  | succ fuel ih =>
    rw [olderCoveringSourceRun]
    split
    · rfl
    · rw [ih, source_step_preserves_length]

private theorem covering_length (n : Nat) :
    (olderCoveringSourceWeights n).length = (n-1).log2 := by
  rw [olderCoveringSourceWeights, source_run_preserves_length]
  simp [olderCoveringSourceInitial]

private def alternatingSum : (n : Nat) → (Assignment n → Int) → Int
  | 0, f => f Fin.elim0
  | n+1, f => alternatingSum n (fun x => f (Fin.cases false x)) -
      alternatingSum n (fun x => f (Fin.cases true x))

private theorem alternating_add (n : Nat) (f g : Assignment n → Int) :
    alternatingSum n (fun x => f x + g x) = alternatingSum n f + alternatingSum n g := by
  induction n with
  | zero => rfl
  | succ n ih => simp only [alternatingSum, ih]; omega

private theorem alternating_const_zero (n : Nat) :
    alternatingSum n (fun _ => 0) = 0 := by
  induction n with
  | zero => rfl
  | succ n ih => simp [alternatingSum, ih]

private theorem alternating_ignores (n : Nat) (f : Assignment n → Int) (i : Fin n)
    (h : ∀ x y, (∀ j, j ≠ i → x j = y j) → f x = f y) : alternatingSum n f = 0 := by
  induction n with
  | zero => exact i.elim0
  | succ n ih =>
    refine Fin.cases ?_ (fun i => ?_) i h
    · intro h
      have hf : (fun x => f (Fin.cases false x)) = (fun x => f (Fin.cases true x)) := by
        funext x
        exact h _ _ (fun j => Fin.cases (by simp) (fun _ _ => rfl) j)
      simp [alternatingSum, hf]
    · intro h
      have hz (b : Bool) : alternatingSum n (fun x => f (Fin.cases b x)) = 0 :=
        ih _ i fun x y hxy => h _ _ (fun j => Fin.cases (fun _ => rfl)
          (fun k hn => hxy k (fun he => hn (congrArg Fin.succ he))) j)
      simp [alternatingSum, hz]

private theorem alternating_single_support (n : Nat) (f : Assignment n → Int)
    (h : ∀ x, disjunction n x = true → f x = 0) :
    alternatingSum n f = f (fun _ => false) := by
  induction n with
  | zero => rw [alternatingSum]; congr 1; funext i; exact i.elim0
  | succ n ih =>
    have hz : (fun x => f (Fin.cases true x)) = fun _ => 0 := by
      funext x; apply h; simp [disjunction]
    have hf : (Fin.cases false (fun _ : Fin n => false) : Assignment (n+1)) = fun _ => false := by
      funext i; exact Fin.cases rfl (fun _ => rfl) i
    rw [alternatingSum, hz, alternating_const_zero, sub_zero, ih, hf]
    intro x hx
    apply h
    simpa [disjunction] using hx

open MvPolynomial
open scoped BigOperators

private abbrev InputPolynomial (n : Nat) := MvPolynomial (Fin n) Int

private theorem alternating_eval_short (n : Nat) (p : InputPolynomial n) (h : p.totalDegree < n) :
    alternatingSum n (fun x => eval (fun i => bit (x i)) p) = 0 := by
  classical
  have hsum (s : Finset (Fin n →₀ Nat)) (hz : ∀ d ∈ s, d ∈ p.support) :
      alternatingSum n (fun x => ∑ d ∈ s, eval (fun i => bit (x i)) (monomial d (p.coeff d))) = 0 := by
    induction s using Finset.cons_induction with
    | empty => simpa only [Finset.sum_empty] using alternating_const_zero n
    | cons d s hd ih =>
      simp only [Finset.sum_cons, alternating_add, ih (fun e he => hz e (Finset.mem_cons_of_mem he)), add_zero]
      obtain ⟨i, hi⟩ := p.exists_degree_lt 1 (by simpa using h) (hz d (by simp))
      apply alternating_ignores n _ i
      intro x y he
      simp only [eval_monomial, Finsupp.prod]
      congr 1
      exact Finset.prod_congr rfl fun j hj => by
        rw [he j (by rintro rfl; exact (Finsupp.mem_support_iff.mp hj) (by omega))]
  have hmap : (fun x : Assignment n => eval (fun i => bit (x i)) p) =
      (fun x => ∑ d ∈ p.support, eval (fun i => bit (x i)) (monomial d (p.coeff d))) := by
    funext x
    rw [← map_sum, ← p.as_sum]
  rw [hmap]
  exact hsum p.support fun _ hd => hd

private noncomputable def signedVariable {n m : Nat} (flags : Assignment n) (s : Assignment m)
    (i : Fin (n+m)) : InputPolynomial n :=
  if hi : i.val < n then
    if flags ⟨i.val,hi⟩ then 1 + C (-1) * X ⟨i.val,hi⟩ else X ⟨i.val,hi⟩
  else C (bit (s ⟨i.val - n, by omega⟩))

private theorem signedVariable_eval {n m : Nat} (flags x : Assignment n) (s : Assignment m)
    (i : Fin (n+m)) :
    eval (fun j => bit (x j)) (signedVariable flags s i) =
      bit (joinAssignment (clauseLiteralAssignment flags x) s i) := by
  by_cases hi : i.val < n
  · cases hf : flags ⟨i.val,hi⟩ <;> cases hx : x ⟨i.val,hi⟩ <;>
      simp [signedVariable, joinAssignment, clauseLiteralAssignment, hi, hf, hx, bit]
  · simp [signedVariable, joinAssignment, hi]

private theorem signedVariable_degree {n m : Nat} (flags : Assignment n) (s : Assignment m)
    (i : Fin (n+m)) : (signedVariable flags s i).totalDegree ≤ 1 := by
  unfold signedVariable
  split
  · split
    · exact (totalDegree_add _ _).trans (max_le (by simp)
        ((totalDegree_mul _ _).trans (by rw [totalDegree_C, totalDegree_X])))
    · simp
  · rw [totalDegree_C]; omega

private noncomputable def signedQuadratic {n m : Nat} (flags : Assignment n)
    (q : Quadratic (n+m)) (s : Assignment m) : InputPolynomial n :=
  let v := signedVariable flags s
  C q.constant + (∑ i, C (q.linear i) * v i) +
    ∑ i, ∑ j, if i.val < j.val then C (q.pair i j) * v i * v j else 0

private theorem signedQuadratic_eval {n m : Nat} (flags x : Assignment n)
    (q : Quadratic (n+m)) (s : Assignment m) :
    eval (fun i => bit (x i)) (signedQuadratic flags q s) =
      q.eval (joinAssignment (clauseLiteralAssignment flags x) s) := by
  simp [signedQuadratic, Quadratic.eval, map_sum, apply_ite, signedVariable_eval, ofFn_sum]

private theorem signedQuadratic_degree {n m : Nat} (flags : Assignment n)
    (q : Quadratic (n+m)) (s : Assignment m) : (signedQuadratic flags q s).totalDegree ≤ 2 := by
  have h := signedVariable_degree flags s
  unfold signedQuadratic
  apply (totalDegree_add _ _).trans (max_le ?_ ?_)
  · apply (totalDegree_add _ _).trans (max_le (by rw [totalDegree_C]; decide) ?_)
    apply totalDegree_finsetSum_le
    intro i _
    exact (totalDegree_mul _ _).trans (by rw [totalDegree_C, zero_add]; exact (h i).trans (by decide))
  · apply totalDegree_finsetSum_le
    intro i _
    apply totalDegree_finsetSum_le
    intro j _
    split
    · exact (totalDegree_mul _ _).trans
        (add_le_add ((totalDegree_mul _ _).trans (by rw [totalDegree_C, zero_add]; exact h i)) (h j))
    · simp

private theorem disjunction_false (n : Nat) : disjunction n (fun _ => false) = false := by
  induction n with
  | zero => rfl
  | succ n ih => simp [disjunction, ih]

private theorem signedDisjunctionWidth (n m : Nat) (flags : Assignment n) (q : Quadratic (n+m))
    (hn : 3 ≤ n) (he : Encodes (fun (x : Assignment n) (s : Assignment m) => q.eval (joinAssignment x s))
      (fun x => disjunction n (clauseLiteralAssignment flags x) = true)) : (n-1).log2 ≤ m := by
  classical
  let p : InputPolynomial n := ∏ s : Assignment m, signedQuadratic flags q s
  have hp : p.totalDegree ≤ 2 * 2^m := by
    calc
      _ ≤ ∑ s : Assignment m, (signedQuadratic flags q s).totalDegree := totalDegree_finsetProd _ _
      _ ≤ ∑ _s : Assignment m, 2 := Finset.sum_le_sum fun s _ => signedQuadratic_degree flags q s
      _ = _ := by simp [mul_comm]
  have heval (x : Assignment n) : eval (fun i => bit (x i)) p =
      ∏ s : Assignment m, q.eval (joinAssignment (clauseLiteralAssignment flags x) s) := by
    simp [p, map_prod, signedQuadratic_eval]
  have hflag (x : Assignment n) : clauseLiteralAssignment flags (clauseLiteralAssignment flags x) = x := by
    funext i; cases hf : flags i <;> cases hx : x i <;> simp [clauseLiteralAssignment, hf, hx]
  have hs (x : Assignment n) (hx : disjunction n x = true) : eval (fun i => bit (x i)) p = 0 := by
    obtain ⟨s, hz⟩ := (he.zero_iff (clauseLiteralAssignment flags x)).mpr (by rwa [hflag])
    exact (heval x).trans (Finset.prod_eq_zero (Finset.mem_univ s) hz)
  have hnonzero : eval (fun i => bit (false : Bool)) p ≠ 0 := by
    rw [heval (fun _ => false), Finset.prod_ne_zero_iff]
    intro s _ hz
    have ht := (he.zero_iff _).mp ⟨s,hz⟩
    rw [hflag, disjunction_false] at ht
    contradiction
  have hdim : n ≤ 2 * 2^m := by
    by_contra! hlarge
    exact hnonzero ((alternating_single_support n _ hs).symm.trans
      (alternating_eval_short n p (lt_of_le_of_lt hp hlarge)))
  by_contra! hlog
  have ht := Nat.log2_self_le (show n-1 ≠ 0 by omega)
  have hpow : 2^(m+1) ≤ 2^(n-1).log2 := Nat.pow_le_pow_right (by decide) (by omega)
  rw [Nat.pow_succ, mul_comm] at hpow
  omega
theorem older_covering_source_signed_width (n : Nat) (hn : 3 ≤ n) (flags : Assignment n) :
    ∀ m (q : Quadratic (n+m)),
      Encodes (fun (x : Assignment n) (s : Assignment m) => q.eval (joinAssignment x s))
        (fun x => disjunction n (clauseLiteralAssignment flags x) = true) →
      (olderCoveringSourceWeights n).length ≤ m := by
  intro m q he
  rw [covering_length n]
  exact signedDisjunctionWidth n m flags q hn he


structure RealizesCost {X A : Type} (energy : X → A → Int) (cost : X → Int) : Prop where
  lower_bound : ∀ x a, cost x ≤ energy x a
  attained : ∀ x, ∃ a, energy x a = cost x
def inputIndex (arity aux : Nat) (i : Fin arity) : Fin (arity + aux) :=
  ⟨i.val, by omega⟩
def auxIndex (arity aux : Nat) (i : Fin aux) : Fin (arity + aux) :=
  ⟨arity + i.val, by omega⟩
set_option bootstrap.genMatcherCode false in
def reindexTerm {n m : Nat} (index : Fin n → Fin m) : QTerm n → QTerm m
  | .constant v => .constant v
  | .linear v i => .linear v (index i)
  | .product v i j => .product v (index i) (index j)
def reindexTerms {n m : Nat} (index : Fin n → Fin m) (ts : List (QTerm n)) : List (QTerm m) :=
  ts.map (reindexTerm index)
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
def multiplyLinearTerms {n : Nat} : LTerm n → LTerm n → QTerm n
  | .constant a, .constant b => .constant (a * b)
  | .constant a, .linear b j => .linear (a * b) j
  | .linear a i, .constant b => .linear (a * b) i
  | .linear a i, .linear b j => .product (a * b) i j
def affineProduct {n : Nat} : Affine n → Affine n → List (QTerm n)
  | [], _ => []
  | a :: ts, b => b.map (multiplyLinearTerms a) ++ affineProduct ts b
def populationAffine {total : Nat} : (arity : Nat) → (Fin arity → Fin total) → Affine total
  | 0, _ => []
  | arity + 1, embed => .linear 1 (embed 0) ::
      populationAffine arity (fun i => embed i.succ)
set_option bootstrap.genMatcherCode false in
def populationPairTerms {total : Nat} :
    (n : Nat) → (Fin n → Fin total) → List (QTerm total)
  | 0,_ => []
  | n+1,embed =>
    affineProduct [.linear 1 (embed 0)]
      (populationAffine n (fun i => embed i.succ)) ++
        populationPairTerms n (fun i => embed i.succ)
def weightedAffine {total : Nat} :
    (m : Nat) → (Fin m → Int) → (Fin m → Fin total) → Affine total
  | 0,_,_ => []
  | m+1,w,embed => .linear (w 0) (embed 0) ::
      weightedAffine m (fun i => w i.succ) (fun i => embed i.succ)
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
def weightedSum (m : Nat) (w : Fin m → Int) (s : Assignment m) : Int :=
  sumFn m (fun i => w i * bit (s i))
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
def olderCoveringSourceQubo (n : Nat) : Quadratic (n+(olderCoveringSourceWeights n).length) :=
  olderKSatQubo n (olderCoveringSourceWeights n).length
    (fun i => ((olderCoveringSourceWeights n).get i : Int))
    (olderCoveringSourceAux n (olderCoveringSourceWeights n))
    ((olderCoveringSourceB n).getD 2 0)
def coveringSourceBits (m j : Nat) : Assignment m := fun i => Nat.testBit j i.val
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

theorem flip_input_realizes_cost (n m : Nat) (flags : Assignment n)
    (q : Quadratic (n+m)) (cost : Assignment n → Int)
    (he : RealizesCost
      (fun (x : Assignment n) (s : Assignment m) => q.eval (joinAssignment x s)) cost) :
    RealizesCost
      (fun (x : Assignment n) (s : Assignment m) => (flipInputQubo n m flags q).eval (joinAssignment x s))
      (fun x => cost (clauseLiteralAssignment flags x)) := by
  refine ⟨?_,?_⟩
  · intro x s
    rw [flip_input_qubo_eval]
    exact he.lower_bound (clauseLiteralAssignment flags x) s
  · intro x
    obtain ⟨s,hs⟩ := he.attained (clauseLiteralAssignment flags x)
    refine ⟨s,?_⟩
    simpa only [flip_input_qubo_eval] using hs

def olderCoveringSignedConclusion (n : Nat) (flags : Assignment n) : Prop :=
    RealizesCost
      (fun (x : Assignment n) (s : Assignment (olderCoveringSourceWeights n).length) =>
        (flipInputQubo n (olderCoveringSourceWeights n).length flags
          (olderCoveringSourceQubo n)).eval (joinAssignment x s))
      (fun x => if disjunction n (clauseLiteralAssignment flags x) then 0 else 1) ∧
    (∀ m (q : Quadratic (n+m)),
      Encodes (fun (x : Assignment n) (s : Assignment m) => q.eval (joinAssignment x s))
        (fun x => disjunction n (clauseLiteralAssignment flags x) = true) →
      (olderCoveringSourceWeights n).length ≤ m) ∧
    (∀ choose : Fin n → Nat, OlderCoveringSourceSelector n choose → ∀ x : Assignment n,
      (flipInputQubo n (olderCoveringSourceWeights n).length flags
        (olderCoveringSourceQubo n)).eval
        (joinAssignment x (olderCoveringSourceAssignment n choose
          (population n (clauseLiteralAssignment flags x)))) = 0 ↔
      disjunction n (clauseLiteralAssignment flags x) = true)

/-- Assemble the exact signed statement from the independently stated unsigned
unit-cost and chosen-zero claims. The width clause is proved for arbitrary integer QUBOs. -/
theorem older_covering_source_assemble_signed
    (n : Nat) (hn : 3 ≤ n) (flags : Assignment n)
    (unit : RealizesCost
      (fun (x : Assignment n) (s : Assignment (olderCoveringSourceWeights n).length) =>
        (olderCoveringSourceQubo n).eval (joinAssignment x s))
      (fun x => if disjunction n x then 0 else 1))
    (zero : ∀ choose : Fin n → Nat, OlderCoveringSourceSelector n choose → ∀ x : Assignment n,
      (olderCoveringSourceQubo n).eval
        (joinAssignment x (olderCoveringSourceAssignment n choose (population n x))) = 0 ↔
      disjunction n x = true) :
    olderCoveringSignedConclusion n flags := by
  refine ⟨flip_input_realizes_cost n _ flags _ _ unit, older_covering_source_signed_width n hn flags, ?_⟩
  intro choose hc x
  rw [flip_input_qubo_eval]
  exact zero choose hc _

end CryptoQUBO
