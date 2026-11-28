module
public import Mathlib.Data.Finset.Image
public import Mathlib.Data.Finset.Range
public import Mathlib.Data.Fintype.Fin
public import Mathlib.Data.List.FinRange
public import Mathlib.Data.List.OfFn
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring
/-! Signed QUBO transport, finite constraint composition and projection, and the AND assertion. -/
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
noncomputable section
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
def population : (arity : Nat) → Assignment arity → Nat
  | 0, _ => 0
  | arity + 1, x => natBit (x 0) + population arity (fun i => x i.succ)
def Nonnegative {X A : Type} (energy : X → A → Int) : Prop := ∀ x a, 0 ≤ energy x a

structure Encodes {X A : Type} (energy : X → A → Int) (relation : X → Prop) : Prop where
  nonnegative : Nonnegative energy
  zero_iff : ∀ x, (∃ a, energy x a = 0) ↔ relation x

theorem flatmap_terms_eval {n : Nat} {C : Type} (terms : C → List (QTerm n)) (cs : List C) (x : Assignment n) : termsEval (cs.flatMap terms) x = (cs.map (fun c => termsEval (terms c) x)).sum := by
  induction cs with
  | nil => simp [termsEval]
  | cons c cs ih =>
    simp only [List.flatMap_cons,List.map_cons,List.sum_cons]
    rw [termsEval_append,ih]

-- Keep the matcher name from the separate complement module.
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

theorem flip_input_encodes (n m : Nat) (flags : Assignment n)
    (q : Quadratic (n+m)) (relation : Assignment n → Prop)
    (he : Encodes (fun (x : Assignment n) (s : Assignment m) => q.eval (joinAssignment x s))
      relation) :
    Encodes
      (fun (x : Assignment n) (s : Assignment m) => (flipInputQubo n m flags q).eval (joinAssignment x s))
      (fun x => relation (clauseLiteralAssignment flags x)) := by
  refine ⟨?_,?_⟩
  · intro x s
    change 0 ≤ (flipInputQubo n m flags q).eval (joinAssignment x s)
    rw [flip_input_qubo_eval]
    exact he.nonnegative (clauseLiteralAssignment flags x) s
  · intro x
    simp only [flip_input_qubo_eval]
    exact he.zero_iff (clauseLiteralAssignment flags x)

def conjunction : (arity : Nat) → Assignment arity → Bool
  | 0, _ => true
  | arity + 1, x => x 0 && conjunction arity (fun i => x i.succ)

structure CompiledConstraint (n : Nat) where
  auxiliaryCount : Nat
  qubo : Quadratic (n+auxiliaryCount)
  relation : Assignment n → Prop
  certificate : Encodes
    (fun (x : Assignment n) (s : Assignment auxiliaryCount) =>
      qubo.eval (joinAssignment x s)) relation

abbrev constraintFamilyAuxiliaryCount {n : Nat} :
    List (CompiledConstraint n) → Nat
  | [] => 0
  | c::cs => c.auxiliaryCount + constraintFamilyAuxiliaryCount cs

-- Preserve the proof name used by the canonical wire pullback.
set_option linter.auxLemma false in
theorem pullbackPrimaryWires._proof_2 (k m : Nat) (i : Fin (k+m))
    (h : ¬ i.val < k) : i.val-k < m := by
  have hi := i.isLt
  omega

set_option linter.auxLemma false in
def pullbackPrimaryWires (n k m : Nat) (w : Fin k → Fin n) :
    Fin (k+m) → Fin (n+m) :=
  fun i => if h : i.val < k then inputIndex n m (w ⟨i.val,h⟩)
    else auxIndex n m ⟨i.val-k,pullbackPrimaryWires._proof_2 k m i h⟩

theorem pullback_primary_assignment (n k m : Nat) (w : Fin k → Fin n)
    (x : Assignment n) (s : Assignment m) :
    (fun i => joinAssignment x s (pullbackPrimaryWires n k m w i)) =
      joinAssignment (fun i => x (w i)) s := by
  funext i
  by_cases hi : i.val < k
  · simp [pullbackPrimaryWires,hi,joinAssignment,inputIndex]
  · have hn : ¬ n+(i.val-k) < n := by omega
    simp [pullbackPrimaryWires,hi,joinAssignment,auxIndex,hn]

def pullbackPrimaryQubo (n k m : Nat) (w : Fin k → Fin n)
    (q : Quadratic (k+m)) : Quadratic (n+m) :=
  termsCompile (reindexTerms (pullbackPrimaryWires n k m w) (quadraticTermList q))

theorem pullback_primary_qubo_eval (n k m : Nat) (w : Fin k → Fin n)
    (q : Quadratic (k+m)) (x : Assignment n) (s : Assignment m) :
    (pullbackPrimaryQubo n k m w q).eval (joinAssignment x s) =
      q.eval (joinAssignment (fun i => x (w i)) s) := by
  rw [pullbackPrimaryQubo,termsCompile_correct,reindex_terms_eval,
    pullback_primary_assignment,quadratic_term_list_eval]

theorem pullback_primary_encodes (n k m : Nat) (w : Fin k → Fin n)
    (q : Quadratic (k+m)) (relation : Assignment k → Prop)
    (he : Encodes (fun (z : Assignment k) (s : Assignment m) =>
      q.eval (joinAssignment z s)) relation) :
    Encodes (fun (x : Assignment n) (s : Assignment m) =>
      (pullbackPrimaryQubo n k m w q).eval (joinAssignment x s))
      (fun x => relation (fun i => x (w i))) := by
  refine ⟨?_,?_⟩
  · intro x s
    change 0 ≤ (pullbackPrimaryQubo n k m w q).eval (joinAssignment x s)
    rw [pullback_primary_qubo_eval]
    exact he.nonnegative (fun i => x (w i)) s
  · intro x
    simp only [pullback_primary_qubo_eval]
    exact he.zero_iff (fun i => x (w i))

theorem join_zero_assignment (n : Nat) (x : Assignment n) (s : Assignment 0) :
    joinAssignment x s = x := by
  funext i
  exact joinAssignment_input x s i

theorem nonnegative_sum_zero_iff (p q : Int) (hp : 0 ≤ p) (hq : 0 ≤ q) :
    p + q = 0 ↔ p = 0 ∧ q = 0 := by omega
theorem list_sum_nonnegative (values : List Int) :
    (∀ v ∈ values, 0 ≤ v) → 0 ≤ values.sum := by
  induction values with
  | nil => simp
  | cons v vs ih =>
    intro hn
    have hv : 0 ≤ v := hn v (by simp)
    have ht : ∀ x ∈ vs, 0 ≤ x := by
      intro x hx
      exact hn x (by simp [hx])
    have hs := ih ht
    simp only [List.sum_cons]
    omega
theorem list_sum_zero_iff (values : List Int) :
    (∀ v ∈ values, 0 ≤ v) → (values.sum = 0 ↔ ∀ v ∈ values, v = 0) := by
  induction values with
  | nil => simp
  | cons v vs ih =>
    intro hn
    have hv : 0 ≤ v := hn v (by simp)
    have ht : ∀ x ∈ vs, 0 ≤ x := by
      intro x hx
      exact hn x (by simp [hx])
    have hs := list_sum_nonnegative vs ht
    simp only [List.sum_cons, List.mem_cons, forall_eq_or_imp]
    rw [nonnegative_sum_zero_iff v vs.sum hv hs, ih ht]

theorem conjunction_true_iff_all (n : Nat) (x : Assignment n) :
    conjunction n x = true ↔ ∀ i, x i = true := by
  induction n with
  | zero =>
    constructor
    · intro _ i; exact Fin.elim0 i
    · intro _; rfl
  | succ n ih =>
    rw [conjunction,Bool.and_eq_true,ih]
    constructor
    · rintro ⟨h0,ht⟩ i
      exact Fin.cases h0 ht i
    · intro h
      exact ⟨h 0,fun i => h i.succ⟩

def conjunctionPairEven (p : Nat) (i : Fin p) : Fin (2*p) :=
  ⟨2*i.val,by have hi := i.isLt; omega⟩

def conjunctionPairOdd (p : Nat) (i : Fin p) : Fin (2*p) :=
  ⟨2*i.val+1,by have hi := i.isLt; omega⟩

theorem conjunction_pair_covers (p : Nat) (x : Assignment (2*p)) :
    (∀ i, x (conjunctionPairEven p i) = true ∧ x (conjunctionPairOdd p i) = true) ↔
      ∀ j, x j = true := by
  constructor
  · intro h j
    let i : Fin p := ⟨j.val/2,by have hj := j.isLt; omega⟩
    by_cases hm : j.val%2 = 0
    · have he : conjunctionPairEven p i = j := by
        apply Fin.ext
        simp only [conjunctionPairEven,i]
        omega
      rw [← he]
      exact (h i).1
    · have he : conjunctionPairOdd p i = j := by
        apply Fin.ext
        simp only [conjunctionPairOdd,i]
        omega
      rw [← he]
      exact (h i).2
  · intro h i
    exact ⟨h _,h _⟩

def pairedConjunctionPenalty (p : Nat) (x : Assignment (2*p)) : Int :=
  sumFn p (fun i => 1-bit (x (conjunctionPairEven p i))*bit (x (conjunctionPairOdd p i)))

theorem paired_conjunction_penalty_nonnegative (p : Nat) (x : Assignment (2*p)) :
    0 ≤ pairedConjunctionPenalty p x := by
  apply list_sum_nonnegative
  intro v hv
  obtain ⟨i,hi⟩ := List.mem_ofFn.mp hv
  rw [← hi]
  cases x (conjunctionPairEven p i) <;> cases x (conjunctionPairOdd p i) <;>
    decide

theorem paired_conjunction_penalty_zero_iff (p : Nat) (x : Assignment (2*p)) :
    pairedConjunctionPenalty p x = 0 ↔ conjunction (2*p) x = true := by
  have hn : ∀ v ∈ List.ofFn (fun i =>
      1-bit (x (conjunctionPairEven p i))*bit (x (conjunctionPairOdd p i))), 0 ≤ v := by
    intro v hv
    obtain ⟨i,hi⟩ := List.mem_ofFn.mp hv
    rw [← hi]
    cases x (conjunctionPairEven p i) <;> cases x (conjunctionPairOdd p i) <;> decide
  have hz := list_sum_zero_iff _ hn
  rw [conjunction_true_iff_all,← conjunction_pair_covers]
  rw [pairedConjunctionPenalty,sumFn,hz]
  constructor
  · intro h i
    have he := h _ (List.mem_ofFn.mpr ⟨i,rfl⟩)
    cases h0 : x (conjunctionPairEven p i) <;>
      cases h1 : x (conjunctionPairOdd p i) <;> simp [bit,h0,h1] at he ⊢
  · intro h v hv
    obtain ⟨i,hi⟩ := List.mem_ofFn.mp hv
    rw [← hi,(h i).1,(h i).2]
    rfl

def pairedConjunctionTerms (p : Nat) : List (QTerm (2*p)) :=
  (List.ofFn (fun i : Fin p => i)).flatMap (fun i =>
    [.constant 1,.product (-1) (conjunctionPairEven p i) (conjunctionPairOdd p i)])

def pairedConjunctionQubo (p : Nat) : Quadratic (2*p+0) :=
  termsCompile (pairedConjunctionTerms p)

theorem paired_conjunction_qubo_eval (p : Nat) (x : Assignment (2*p))
    (s : Assignment 0) :
    (pairedConjunctionQubo p).eval (joinAssignment x s) = pairedConjunctionPenalty p x := by
  have hx : joinAssignment x s = x := by
    funext i
    exact joinAssignment_input x s i
  rw [pairedConjunctionQubo,hx,termsCompile_correct,pairedConjunctionTerms,flatmap_terms_eval]
  simp [termsEval,termEval,List.map_ofFn,pairedConjunctionPenalty,sumFn,
    Function.comp_def,Int.sub_eq_add_neg]

theorem paired_conjunction_qubo_encodes (p : Nat) :
    Encodes
      (fun (x : Assignment (2*p)) (s : Assignment 0) =>
        (pairedConjunctionQubo p).eval (joinAssignment x s))
      (fun x => conjunction (2*p) x = true) := by
  refine ⟨?_,?_⟩
  · intro x s
    change 0 ≤ (pairedConjunctionQubo p).eval (joinAssignment x s)
    rw [paired_conjunction_qubo_eval]
    exact paired_conjunction_penalty_nonnegative p x
  · intro x
    simp only [paired_conjunction_qubo_eval]
    constructor
    · rintro ⟨_,h⟩
      exact (paired_conjunction_penalty_zero_iff p x).mp h
    · intro h
      exact ⟨fun _ => false,(paired_conjunction_penalty_zero_iff p x).mpr h⟩

theorem paired_conjunction_terms_eval (p : Nat) (x : Assignment (2*p)) :
    termsEval (pairedConjunctionTerms p) x = pairedConjunctionPenalty p x := by
  have he := paired_conjunction_qubo_eval p x (fun _ => false)
  simpa only [pairedConjunctionQubo,join_zero_assignment,termsCompile_correct] using he

def oddPairedConjunctionTerms (p : Nat) : List (QTerm (2*p+1)) :=
  reindexTerms (inputIndex (2*p) 1) (pairedConjunctionTerms p) ++
    [.constant 1,.linear (-1) (auxIndex (2*p) 1 0)]

def oddPairedConjunctionQubo (p : Nat) : Quadratic ((2*p+1)+0) :=
  termsCompile (oddPairedConjunctionTerms p)

theorem odd_paired_conjunction_qubo_eval (p : Nat) (x : Assignment (2*p+1))
    (s : Assignment 0) :
    (oddPairedConjunctionQubo p).eval (joinAssignment x s) =
      pairedConjunctionPenalty p (fun i => x (inputIndex (2*p) 1 i)) +
        (1-bit (x (auxIndex (2*p) 1 0))) := by
  rw [oddPairedConjunctionQubo,join_zero_assignment,termsCompile_correct,
    oddPairedConjunctionTerms,termsEval_append,reindex_terms_eval,paired_conjunction_terms_eval]
  simp [termsEval,termEval,Int.sub_eq_add_neg]

theorem conjunction_prefix_and_last (p : Nat) (x : Assignment (2*p+1)) :
    conjunction (2*p+1) x = true ↔
      conjunction (2*p) (fun i => x (inputIndex (2*p) 1 i)) = true ∧
      x (auxIndex (2*p) 1 0) = true := by
  simp only [conjunction_true_iff_all]
  constructor
  · intro h
    exact ⟨fun i => h _,h _⟩
  · rintro ⟨hp,hl⟩ j
    by_cases hj : j.val < 2*p
    · have he : inputIndex (2*p) 1 ⟨j.val,hj⟩ = j := by
        apply Fin.ext; rfl
      rw [← he]
      exact hp _
    · have he : auxIndex (2*p) 1 0 = j := by
        apply Fin.ext
        have hi := j.isLt
        simp only [auxIndex]
        omega
      rw [← he]
      exact hl

theorem odd_paired_conjunction_nonnegative (p : Nat) (x : Assignment (2*p+1))
    (s : Assignment 0) :
    0 ≤ (oddPairedConjunctionQubo p).eval (joinAssignment x s) := by
  rw [odd_paired_conjunction_qubo_eval]
  have hn := paired_conjunction_penalty_nonnegative p
    (fun i => x (inputIndex (2*p) 1 i))
  cases hx : x (auxIndex (2*p) 1 0) <;> simp [bit] <;> omega

theorem odd_paired_conjunction_zero_iff (p : Nat) (x : Assignment (2*p+1))
    (s : Assignment 0) :
    (oddPairedConjunctionQubo p).eval (joinAssignment x s) = 0 ↔
      conjunction (2*p+1) x = true := by
  rw [odd_paired_conjunction_qubo_eval,conjunction_prefix_and_last]
  have hn := paired_conjunction_penalty_nonnegative p
    (fun i => x (inputIndex (2*p) 1 i))
  have hz := paired_conjunction_penalty_zero_iff p
    (fun i => x (inputIndex (2*p) 1 i))
  cases hx : x (auxIndex (2*p) 1 0) <;> simp [bit] <;> omega

theorem odd_paired_conjunction_encodes (p : Nat) :
    Encodes
      (fun (x : Assignment (2*p+1)) (s : Assignment 0) =>
        (oddPairedConjunctionQubo p).eval (joinAssignment x s))
      (fun x => conjunction (2*p+1) x = true) := by
  refine ⟨odd_paired_conjunction_nonnegative p,?_⟩
  intro x
  constructor
  · rintro ⟨s,hs⟩
    exact (odd_paired_conjunction_zero_iff p x s).mp hs
  · intro hx
    exact ⟨fun _ => false,(odd_paired_conjunction_zero_iff p x _).mpr hx⟩

theorem dependent_function_heq {A : Type} {B : A → Type}
    (f : (a : A) → B a) {a b : A} (h : a=b) : HEq (f a) (f b) := by
  cases h
  rfl

def allPairedConjunctionQubo (n : Nat) : Quadratic (n+0) :=
  if h : n%2 = 0 then
    cast (congrArg (fun k => Quadratic (k+0)) (by omega : 2*(n/2)=n))
      (pairedConjunctionQubo (n/2))
  else
    cast (congrArg (fun k => Quadratic (k+0)) (by omega : 2*(n/2)+1=n))
      (oddPairedConjunctionQubo (n/2))

theorem all_paired_conjunction_even (p : Nat) :
    allPairedConjunctionQubo (2*p) = pairedConjunctionQubo p := by
  have hd : (2*p)/2=p := by omega
  have hm : (2*p)%2=0 := by omega
  rw [allPairedConjunctionQubo,dite_eq_left hm]
  apply eq_of_heq
  exact (cast_heq _ _).trans (dependent_function_heq pairedConjunctionQubo hd)

theorem all_paired_conjunction_odd (p : Nat) :
    allPairedConjunctionQubo (2*p+1) = oddPairedConjunctionQubo p := by
  have hd : (2*p+1)/2=p := by omega
  have hm : (2*p+1)%2=1 := by omega
  rw [allPairedConjunctionQubo,dite_eq_right (by omega : ¬ (2*p+1)%2=0)]
  apply eq_of_heq
  exact (cast_heq _ _).trans (dependent_function_heq oddPairedConjunctionQubo hd)

theorem all_paired_conjunction_encodes (n : Nat) :
    Encodes
      (fun (x : Assignment n) (s : Assignment 0) =>
        (allPairedConjunctionQubo n).eval (joinAssignment x s))
      (fun x => conjunction n x = true) := by
  obtain ⟨p,hp⟩ : ∃ p, n=2*p ∨ n=2*p+1 := ⟨n/2,by omega⟩
  rcases hp with hp | hp
  · subst n
    rw [all_paired_conjunction_even]
    exact paired_conjunction_qubo_encodes p
  · subst n
    rw [all_paired_conjunction_odd]
    exact odd_paired_conjunction_encodes p

def familyLeftWires (n m k : Nat) : Fin (n+m) → Fin (n+(m+k)) :=
  fun i => ⟨i.val,by have hi := i.isLt; omega⟩

def familyTailWires (n m k : Nat) : Fin (n+k) → Fin (n+(m+k)) :=
  fun i => if h : i.val < n then ⟨i.val,by omega⟩ else
    ⟨i.val+m,by have hi := i.isLt; omega⟩

theorem join_assignment_split (n m : Nat) (s : Assignment (n+m)) :
    joinAssignment (fun i => s (inputIndex n m i)) (fun i => s (auxIndex n m i)) = s := by
  funext i
  by_cases hi : i.val < n
  · simp [joinAssignment,hi,inputIndex]
  · simp only [joinAssignment,hi,dite_false,auxIndex]
    apply congrArg s
    apply Fin.ext
    change n+(i.val-n) = i.val
    omega

theorem family_left_wires_assignment (n m k : Nat) (x : Assignment n)
    (s : Assignment m) (t : Assignment k) :
    (fun i => joinAssignment x (joinAssignment s t) (familyLeftWires n m k i)) =
      joinAssignment x s := by
  funext i
  by_cases hi : i.val < n
  · simp [familyLeftWires,joinAssignment,hi]
  · have hin : i.val-n < m := by have hb := i.isLt; omega
    simp [familyLeftWires,joinAssignment,hi,hin]

theorem family_tail_wires_assignment (n m k : Nat) (x : Assignment n)
    (s : Assignment m) (t : Assignment k) :
    (fun i => joinAssignment x (joinAssignment s t) (familyTailWires n m k i)) =
      joinAssignment x t := by
  funext i
  by_cases hi : i.val < n
  · simp [familyTailWires,joinAssignment,hi]
  · have hg : ¬ i.val+m < n := by omega
    have hin : ¬ i.val+m-n < m := by omega
    have he : i.val+m-n-m = i.val-n := by omega
    simp [familyTailWires,joinAssignment,hi,hg,hin,he]

def constraintFamilyTerms {n : Nat} :
    (cs : List (CompiledConstraint n)) →
      List (QTerm (n+constraintFamilyAuxiliaryCount cs))
  | [] => []
  | c::cs =>
    reindexTerms
      (familyLeftWires n c.auxiliaryCount (constraintFamilyAuxiliaryCount cs))
      (quadraticTermList c.qubo) ++
    reindexTerms
      (familyTailWires n c.auxiliaryCount (constraintFamilyAuxiliaryCount cs))
      (constraintFamilyTerms cs)

def constraintFamilyQubo {n : Nat} (cs : List (CompiledConstraint n)) :
    Quadratic (n+constraintFamilyAuxiliaryCount cs) :=
  termsCompile (constraintFamilyTerms cs)

theorem constraint_family_qubo_join {n : Nat} (c : CompiledConstraint n)
    (cs : List (CompiledConstraint n)) (x : Assignment n)
    (s : Assignment c.auxiliaryCount)
    (t : Assignment (constraintFamilyAuxiliaryCount cs)) :
    (constraintFamilyQubo (c::cs)).eval
        (joinAssignment x (joinAssignment s t)) =
      c.qubo.eval (joinAssignment x s) +
      (constraintFamilyQubo cs).eval (joinAssignment x t) := by
  simp only [constraintFamilyQubo,termsCompile_correct]
  rw [constraintFamilyTerms,termsEval_append,reindex_terms_eval,reindex_terms_eval,
    family_left_wires_assignment,family_tail_wires_assignment,
    quadratic_term_list_eval]

theorem constraint_family_encodes {n : Nat} (cs : List (CompiledConstraint n)) :
    Encodes
      (fun (x : Assignment n) (s : Assignment (constraintFamilyAuxiliaryCount cs)) =>
        (constraintFamilyQubo cs).eval (joinAssignment x s))
      (fun x => ∀ c ∈ cs, c.relation x) := by
  induction cs with
  | nil =>
    refine ⟨?_,?_⟩
    · intro x s
      simp [constraintFamilyQubo,constraintFamilyTerms,termsCompile_correct,termsEval]
    · intro x
      constructor
      · intro _ c hc
        cases hc
      · intro _
        exact ⟨fun _ => false,by
          simp [constraintFamilyQubo,constraintFamilyTerms,termsCompile_correct,termsEval]⟩
  | cons c cs ih =>
    refine ⟨?_,?_⟩
    · intro x s
      change 0 ≤ (constraintFamilyQubo (c::cs)).eval (joinAssignment x s)
      let a : Assignment c.auxiliaryCount :=
        fun i => s (inputIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) i)
      let b : Assignment (constraintFamilyAuxiliaryCount cs) :=
        fun i => s (auxIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) i)
      have hs : joinAssignment a b = s := join_assignment_split _ _ s
      have ha := c.certificate.nonnegative x a
      have hb := ih.nonnegative x b
      rw [← hs,constraint_family_qubo_join]
      omega
    · intro x
      constructor
      · rintro ⟨s,hs⟩
        let a : Assignment c.auxiliaryCount :=
          fun i => s (inputIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) i)
        let b : Assignment (constraintFamilyAuxiliaryCount cs) :=
          fun i => s (auxIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) i)
        have hs' : joinAssignment a b = s := join_assignment_split _ _ s
        rw [← hs',constraint_family_qubo_join] at hs
        have ha := c.certificate.nonnegative x a
        have hb := ih.nonnegative x b
        have hca := (c.certificate.zero_iff x).mp ⟨a,by omega⟩
        have hcb := (ih.zero_iff x).mp ⟨b,by omega⟩
        intro d hd
        rcases List.mem_cons.mp hd with he | ht
        · subst d; exact hca
        · exact hcb d ht
      · intro hx
        obtain ⟨a,ha⟩ := (c.certificate.zero_iff x).mpr (hx c (by simp))
        obtain ⟨b,hb⟩ := (ih.zero_iff x).mpr
          (by intro d hd; exact hx d (by simp [hd]))
        exact ⟨joinAssignment a b,by rw [constraint_family_qubo_join,ha,hb]; rfl⟩

def reassociatePrimaryWires (n k m : Nat) : Fin ((n+k)+m) → Fin (n+(k+m)) :=
  fun i => ⟨i.val,by have hi := i.isLt; omega⟩

theorem reassociate_primary_assignment (n k m : Nat) (x : Assignment n)
    (r : Assignment k) (s : Assignment m) :
    (fun i => joinAssignment x (joinAssignment r s) (reassociatePrimaryWires n k m i)) =
      joinAssignment (joinAssignment x r) s := by
  funext i
  by_cases hn : i.val < n
  · have hnk : i.val < n+k := by omega
    simp [reassociatePrimaryWires,joinAssignment,hn,hnk]
  · by_cases hnk : i.val < n+k
    · have hk : i.val-n < k := by omega
      simp [reassociatePrimaryWires,joinAssignment,hn,hnk,hk]
    · have hk : ¬ i.val-n < k := by omega
      simp [reassociatePrimaryWires,joinAssignment,hn,hnk,hk]
      apply congrArg s
      apply Fin.ext
      change i.val-n-k = i.val-(n+k)
      omega

def existentialPrimaryQubo (n k m : Nat) (q : Quadratic ((n+k)+m)) :
    Quadratic (n+(k+m)) :=
  termsCompile (reindexTerms (reassociatePrimaryWires n k m) (quadraticTermList q))

theorem existential_primary_qubo_eval (n k m : Nat) (q : Quadratic ((n+k)+m))
    (x : Assignment n) (r : Assignment k) (s : Assignment m) :
    (existentialPrimaryQubo n k m q).eval
      (joinAssignment x (joinAssignment r s)) =
      q.eval (joinAssignment (joinAssignment x r) s) := by
  rw [existentialPrimaryQubo,termsCompile_correct,reindex_terms_eval,
    reassociate_primary_assignment,quadratic_term_list_eval]

theorem existential_primary_encodes (n k m : Nat)
    (q : Quadratic ((n+k)+m)) (relation : Assignment (n+k) → Prop)
    (he : Encodes
      (fun (z : Assignment (n+k)) (s : Assignment m) =>
        q.eval (joinAssignment z s)) relation) :
    Encodes
      (fun (x : Assignment n) (a : Assignment (k+m)) =>
        (existentialPrimaryQubo n k m q).eval (joinAssignment x a))
      (fun x => ∃ r : Assignment k, relation (joinAssignment x r)) := by
  refine ⟨?_,?_⟩
  · intro x a
    change 0 ≤ (existentialPrimaryQubo n k m q).eval (joinAssignment x a)
    let r : Assignment k := fun i => a (inputIndex k m i)
    let s : Assignment m := fun i => a (auxIndex k m i)
    have ha : joinAssignment r s = a := join_assignment_split _ _ a
    rw [← ha,existential_primary_qubo_eval]
    exact he.nonnegative (joinAssignment x r) s
  · intro x
    constructor
    · rintro ⟨a,ha⟩
      let r : Assignment k := fun i => a (inputIndex k m i)
      let s : Assignment m := fun i => a (auxIndex k m i)
      have heq : joinAssignment r s = a := join_assignment_split _ _ a
      rw [← heq,existential_primary_qubo_eval] at ha
      exact ⟨r,(he.zero_iff (joinAssignment x r)).mp ⟨s,ha⟩⟩
    · rintro ⟨r,hr⟩
      obtain ⟨s,hs⟩ := (he.zero_iff (joinAssignment x r)).mpr hr
      exact ⟨joinAssignment r s,by rw [existential_primary_qubo_eval]; exact hs⟩


end
end CryptoQUBO
