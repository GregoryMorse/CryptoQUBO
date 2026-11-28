module
public import Mathlib.Algebra.BigOperators.Fin
public import Mathlib.Algebra.BigOperators.Ring.List
public import Mathlib.Data.Finset.Image
public import Mathlib.Data.Finset.Range
public import Mathlib.Data.Fintype.Fin
public import Mathlib.Data.Fintype.Pi
public import Mathlib.Data.List.FinRange
public import Mathlib.Tactic.Abel
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring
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
def termCompile {n : Nat} : QTerm n → Quadratic n
  | .constant value => quadConstant n value
  | .linear value i => quadLinear value i
  | .product value i j =>
    if i = j then quadLinear value i
    else if i.val < j.val then quadPair value i j else quadPair value j i
def termsCompile {n : Nat} : List (QTerm n) → Quadratic n
  | [] => quadZero n
  | t :: ts => quadAdd (termCompile t) (termsCompile ts)
-- Evaluation of compiled quadratic terms
private theorem ofFn_sum {n : Nat} (f : Fin n → Int) :
    coreIntSum (List.ofFn f) = ∑ i, f i := by
  induction n with
  | zero => simp
  | succ n ih => rw [List.ofFn_succ, List.sum_cons, Fin.sum_univ_succ, ih]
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
    (quadConstant n value).eval x = value := by simp [quadConstant, Quadratic.eval]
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
-- Assignments and wire reindexing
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
    termEval x (reindexTerm index t) = termEval (fun i => x (index i)) t := by cases t <;> rfl
theorem reindex_terms_eval {n m : Nat} (index : Fin n → Fin m)
    (ts : List (QTerm n)) (x : Assignment m) :
    termsEval (reindexTerms index ts) x = termsEval ts (fun i => x (index i)) := by
  simp only [termsEval, reindexTerms, List.map_map, Function.comp_def, reindex_term_eval]
theorem termsEval_append {n : Nat} (a b : List (QTerm n)) (x : Assignment n) :
    termsEval (a ++ b) x = termsEval a x + termsEval b x := by simp [termsEval, List.sum_append]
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
    affineEval (a ++ b) x = affineEval a x + affineEval b x := by simp [affineEval, List.sum_append]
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
theorem natBit_cast (b : Bool) : (natBit b : Int) = bit b := by cases b <;> rfl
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
theorem population_bound (arity : Nat) (x : Assignment arity) : population arity x ≤ arity := by
  induction arity with
  | zero => simp [population]
  | succ arity ih =>
    have ht := ih (fun i => x i.succ)
    cases hb : x 0 <;> simp [population, natBit, hb] <;> omega
-- Encoding certificates
def Nonnegative {X A : Type} (energy : X → A → Int) : Prop := ∀ x a, 0 ≤ energy x a
structure Encodes {X A : Type} (energy : X → A → Int) (relation : X → Prop) : Prop where
  nonnegative : Nonnegative energy
  zero_iff : ∀ x, (∃ a, energy x a = 0) ↔ relation x
private theorem encodes_reindex {X Y A : Type} {E : X → A → Int} {R : X → Prop}
    (he : Encodes E R) (f : Y → X) {e : Y → A → Int} (h : ∀ y a, e y a = E (f y) a) :
    Encodes e (fun y => R (f y)) := by
  refine ⟨fun y a => ?_, fun y => ?_⟩
  · rw [h]; exact he.nonnegative (f y) a
  · simp only [h]; exact he.zero_iff (f y)
theorem flatmap_terms_eval {n : Nat} {C : Type} (terms : C → List (QTerm n)) (cs : List C) (x : Assignment n) : termsEval (cs.flatMap terms) x = (cs.map (fun c => termsEval (terms c) x)).sum := by
  induction cs with
  | nil => simp [termsEval]
  | cons c cs ih => rw [List.flatMap_cons,List.map_cons,List.sum_cons,termsEval_append,ih]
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
def conjunction : (arity : Nat) → Assignment arity → Bool
  | 0, _ => true
  | arity + 1, x => x 0 && conjunction arity (fun i => x i.succ)
def parity : (arity : Nat) → Assignment arity → Bool
  | 0, _ => false
  | arity + 1, x => Bool.xor (x 0) (parity arity (fun i => x i.succ))
private theorem encodes_no_auxiliary (q : Quadratic 3) (R : Assignment 3 → Prop)
    (h : ∀ (z : Assignment 3) (s : Assignment 0), 0 ≤ q.eval (joinAssignment z s) ∧ (q.eval (joinAssignment z s) = 0 ↔ R z)) :
    Encodes (fun (z : Assignment 3) (s : Assignment 0) => q.eval (joinAssignment z s)) R :=
  ⟨fun z s => (h z s).1, fun z =>
    ⟨fun ⟨s, hs⟩ => (h z s).2.mp hs, fun hz => ⟨Fin.elim0, (h z Fin.elim0).2.mpr hz⟩⟩⟩
def circuitBinaryAndQubo : Quadratic (3+0) :=
  termsCompile [.linear 3 0,.product 1 1 2,.product (-2) 0 1,.product (-2) 0 2]

def binaryValue : (width : Nat) → Assignment width → Nat
  | 0, _ => 0
  | width + 1, x => natBit (x 0) + 2 * binaryValue width (fun i => x i.succ)
theorem binaryValue_covers (width value : Nat) (hv : value < 2 ^ width) : ∃ x : Assignment width, binaryValue width x = value := by
  induction width generalizing value with
  | zero =>
    have h : value = 0 := by simpa using hv
    exact ⟨Fin.elim0, by simp [binaryValue, h]⟩
  | succ width ih =>
    have hq : value / 2 < 2 ^ width := by
      simp only [Nat.pow_succ] at hv
      omega
    obtain ⟨tail, ht⟩ := ih (value / 2) hq
    refine ⟨Fin.cases (decide (value%2=1)) tail, ?_⟩
    by_cases h : value%2=1 <;> simp [binaryValue,natBit,ht,h] <;> omega
-- A shared register witness
/-- Two shifted finite grids cover consecutive windows of width `stride`. -/
def orOutputFlags (k : Nat) : Assignment (k+1) := Fin.cases true (fun _ => false)
private theorem flip_output_port (k : Nat) (r : Bool) (x : Assignment k) :
    clauseLiteralAssignment (orOutputFlags k) (Fin.cases r x) = Fin.cases (!r) x := by
  funext i
  refine Fin.cases ?_ (fun j => ?_) i
  · cases r <;> rfl
  · simp [clauseLiteralAssignment, orOutputFlags]
theorem head_tail_assignment (k : Nat) (z : Assignment (k+1)) :
    Fin.cases (z 0) (fun i => z i.succ) = z := by
  funext i
  exact Fin.cases rfl (fun _ => rfl) i

def relaxedValue (lowerWidth cap : Nat) (x : Bool × Assignment lowerWidth) : Nat :=
  binaryValue lowerWidth x.2 + (cap + 1 - 2 ^ lowerWidth) * natBit x.1
theorem relaxedValue_covers (width cap value : Nat)
    (hlo : 2 ^ width ≤ cap + 1) (hhi : cap + 1 ≤ 2 ^ (width + 1))
    (hv : value ≤ cap) :
    ∃ x : Bool × Assignment width, relaxedValue width cap x = value := by
  by_cases h : value < 2 ^ width
  · obtain ⟨bits, hb⟩ := binaryValue_covers width value h
    exact ⟨(false,bits), by simp [relaxedValue,natBit,hb]⟩
  · simp only [Nat.pow_succ] at hhi
    obtain ⟨bits, hb⟩ := binaryValue_covers width (value-(cap+1-2^width)) (by omega)
    exact ⟨(true,bits), by simp [relaxedValue,natBit,hb]; omega⟩
abbrev registerWidth (cap : Nat) : Nat := if cap = 0 then 0 else cap.log2 + 1
def boundedValue : (cap : Nat) → Assignment (registerWidth cap) → Nat
  | 0, _ => 0
  | cap + 1, x => relaxedValue (cap + 1).log2 (cap + 1)
      (x ⟨0, by simp [registerWidth]⟩,
       fun i => x ⟨i.val + 1, by simp [registerWidth]⟩)
theorem boundedValue_covers (cap value : Nat) (hv : value ≤ cap) :
    ∃ x : Assignment (registerWidth cap), boundedValue cap x = value := by
  cases cap with
  | zero =>
    have hz : value = 0 := by omega
    exact ⟨Fin.elim0, by simp [boundedValue, hz]⟩
  | succ cap =>
    have hl := Nat.log2_self_le (by omega : cap+1 ≠ 0)
    have hu := Nat.lt_log2_self (n := cap+1)
    obtain ⟨⟨top, tail⟩, ht⟩ := relaxedValue_covers (cap + 1).log2
      (cap + 1) value (by omega) (by omega) hv
    refine ⟨Fin.cases top tail, ?_⟩
    change relaxedValue (cap + 1).log2 (cap + 1)
      (Fin.cases top tail 0, fun i => Fin.cases top tail i.succ) = value
    simpa only [Fin.cases_zero, Fin.cases_succ] using ht
theorem population_mod_two (arity : Nat) (x : Assignment arity) :
    population arity x % 2 = natBit (parity arity x) := by
  induction arity with
  | zero => rfl
  | succ arity ih =>
    have ht := ih (fun i => x i.succ)
    cases hb : x 0 <;> cases hp : parity arity (fun i => x i.succ) <;>
      simp [population, parity, natBit, hb, hp] at ht ⊢ <;> omega
-- The compiled parity square
def linearTermScale {n : Nat} (scale : Int) : LTerm n → LTerm n
  | .constant value => .constant (scale * value)
  | .linear value i => .linear (scale * value) i
def affineScale {n : Nat} (scale : Int) (a : Affine n) : Affine n :=
  a.map (linearTermScale scale)
theorem linearTermScale_eval {n : Nat} (scale : Int) (t : LTerm n) (x : Assignment n) :
    linearTermEval x (linearTermScale scale t) = scale * linearTermEval x t := by
  cases t <;> simp [linearTermScale, linearTermEval, Int.mul_assoc]
theorem affineScale_eval {n : Nat} (scale : Int) (a : Affine n) (x : Assignment n) :
    affineEval (affineScale scale a) x = scale * affineEval a x := by
  simp only [affineScale, affineEval, List.map_map, Function.comp_def, linearTermScale_eval,
    List.sum_map_mul_left]
def affineProductQubo {n : Nat} (a b : Affine n) : Quadratic n :=
  termsCompile (affineProduct a b)
theorem affineProductQubo_correct {n : Nat} (a b : Affine n) (x : Assignment n) :
    (affineProductQubo a b).eval x = affineEval a x * affineEval b x := by
  rw [affineProductQubo, termsCompile_correct, affineProduct_eval]
def affineDifference {n : Nat} (a b : Affine n) : Affine n := a ++ affineScale (-1) b
theorem affineDifference_eval {n : Nat} (a b : Affine n) (x : Assignment n) :
    affineEval (affineDifference a b) x = affineEval a x - affineEval b x := by
  simp [affineDifference, affineEval_append, affineScale_eval, Int.sub_eq_add_neg]
def squarePenalty (population target : Int) : Int := (population - target) ^ 2
def binaryAffine {total : Nat} : (width : Nat) → (Fin width → Fin total) → Affine total
  | 0, _ => []
  | width + 1, embed => .linear 1 (embed 0) ::
      affineScale 2 (binaryAffine width (fun i => embed i.succ))
theorem binaryAffine_correct {total : Nat} (width : Nat) (embed : Fin width → Fin total)
    (x : Assignment total) :
    affineEval (binaryAffine width embed) x = (binaryValue width (fun i => x (embed i)) : Int) := by
  induction width with
  | zero => rfl
  | succ width ih =>
    simp [binaryAffine, affineEval_cons, linearTermEval, affineScale_eval, ih, binaryValue, natBit_cast]
set_option linter.auxLemma false in
theorem boundedAffine._proof_3 (cap : Nat) (i : Fin (cap+1).log2) :
    i.val+1 < registerWidth (cap+1) := by simp [registerWidth]
set_option linter.auxLemma false in
theorem boundedAffine._proof_4 (cap : Nat) : 0 < registerWidth (cap+1) := by simp [registerWidth]
set_option linter.auxLemma false in
def boundedAffine {total : Nat} :
    (cap : Nat) → (Fin (registerWidth cap) → Fin total) → Affine total
  | 0, _ => []
  | cap + 1, embed =>
    binaryAffine (cap + 1).log2
      (fun i => embed ⟨i.val + 1, boundedAffine._proof_3 cap i⟩) ++
    [.linear ((cap + 2 - powTwo (cap + 1).log2 : Nat) : Int)
      (embed ⟨0, boundedAffine._proof_4 cap⟩)]
theorem boundedAffine_correct {total : Nat} (cap : Nat)
    (embed : Fin (registerWidth cap) → Fin total) (x : Assignment total) :
    affineEval (boundedAffine cap embed) x = (boundedValue cap (fun i => x (embed i)) : Int) := by
  cases cap with
  | zero => rfl
  | succ cap =>
    simp [boundedAffine, boundedValue, relaxedValue, affineEval_append, binaryAffine_correct,
      affineEval_cons, affineEval_nil, linearTermEval, natBit_cast]
def parityBitsQubo (arity cap : Nat) (offset : Int) :
    Quadratic (arity + registerWidth cap) :=
  let p := populationAffine arity (inputIndex arity (registerWidth cap))
  let t := [LTerm.constant offset] ++
    affineScale 2 (boundedAffine cap (auxIndex arity (registerWidth cap)))
  let d := affineDifference p t
  affineProductQubo d d
theorem parityBitsQubo_correct (arity cap : Nat) (offset : Int)
    (z : Assignment (arity + registerWidth cap)) :
    (parityBitsQubo arity cap offset).eval z =
      squarePenalty (population arity (fun i => z (inputIndex arity (registerWidth cap) i)) : Int)
        (offset + 2 * (boundedValue cap (fun i => z (auxIndex arity (registerWidth cap) i)) : Int)) := by
  simp only [parityBitsQubo, affineProductQubo_correct, affineDifference_eval,
    affineEval_append, affineEval_cons, affineEval_nil, linearTermEval, Int.add_zero,
    affineScale_eval, populationAffine_correct, boundedAffine_correct]
  simp [squarePenalty, Int.pow_succ]
-- XOR with an explicit output port
abbrev xorOutputAuxiliaryCount (k : Nat) := registerWidth (k/2)
def xorOutputQubo (k : Nat) : Quadratic ((k+1)+xorOutputAuxiliaryCount k) :=
  flipInputQubo (k+1) (xorOutputAuxiliaryCount k) (orOutputFlags k)
    (parityBitsQubo (k+1) (k/2) 1)
theorem xor_output_encodes_assignments (k : Nat) :
    Encodes (fun (z : Assignment (k+1)) (s : Assignment (xorOutputAuxiliaryCount k)) =>
      (xorOutputQubo k).eval (joinAssignment z s))
      (fun z => z 0 = parity k (fun i => z i.succ)) := by
  let neg (z : Assignment (k+1)) := clauseLiteralAssignment (orOutputFlags k) z
  have eval (z : Assignment (k+1)) (s : Assignment (xorOutputAuxiliaryCount k)) :
      (xorOutputQubo k).eval (joinAssignment z s) =
        squarePenalty (population (k+1) (neg z) : Int) (1+2*(boundedValue (k/2) s : Int)) := by
    simp only [xorOutputQubo,flip_input_qubo_eval,parityBitsQubo_correct,
      joinAssignment_input,joinAssignment_aux, neg]
  have selected (z : Assignment (k+1)) : parity (k+1) (neg z) = true ↔
      z 0 = parity k (fun i => z i.succ) := by
    dsimp only [neg]
    conv_lhs => rw [← head_tail_assignment k z, flip_output_port]
    change Bool.xor (!z 0) (parity k (fun i => z i.succ)) = true ↔ _
    cases z 0 <;> cases parity k (fun i => z i.succ) <;> decide
  refine ⟨fun z s => ?_, fun z => ?_⟩
  · rw [eval, squarePenalty]
    exact sq_nonneg _
  · rw [← selected]
    have hpar := population_mod_two (k+1) (neg z)
    constructor
    · rintro ⟨s,hs⟩
      rw [eval, squarePenalty, pow_eq_zero_iff (by decide : (2 : Nat) ≠ 0)] at hs
      cases hp : parity (k+1) (neg z) <;> simp [hp,natBit] at hpar ⊢
      omega
    · intro hp
      simp [hp,natBit] at hpar
      have hbound := population_bound (k+1) (neg z)
      obtain ⟨s,hs⟩ := boundedValue_covers (k/2) (population (k+1) (neg z) / 2) (by omega)
      refine ⟨s,?_⟩
      rw [eval, hs, squarePenalty]
      have h : (population (k+1) (neg z) : Int) - (1+2*(population (k+1) (neg z)/2 : Nat)) = 0 := by omega
      rw [h]
      decide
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
/-- The three data fields of a compiled constraint. The certificate is a
proof about these fields. The Solution proves that this compiler computes
exactly the canonical fields, for every gate and circuit. -/
structure CircuitConstraintData (n : Nat) where
  auxiliaryCount : Nat
  qubo : Quadratic (n+auxiliaryCount)
  relation : Assignment n → Prop
def pullbackCircuitData {n k : Nat} (w : Fin k → Fin n)
    (c : CircuitConstraintData k) : CircuitConstraintData n where
  auxiliaryCount := c.auxiliaryCount
  qubo := pullbackPrimaryQubo n k c.auxiliaryCount w c.qubo
  relation := fun x => c.relation (fun i => x (w i))
def flipCircuitData {n : Nat} (flags : Assignment n)
    (c : CircuitConstraintData n) : CircuitConstraintData n where
  auxiliaryCount := c.auxiliaryCount
  qubo := flipInputQubo n c.auxiliaryCount flags c.qubo
  relation := fun x => c.relation (clauseLiteralAssignment flags x)

def xagSupportParity {n : Nat} (support : List (Fin n)) (z : Assignment n) : Bool :=
  match support with
  | [] => false
  | i::is => Bool.xor (z i) (xagSupportParity is z)
theorem xag_support_fin_parity {n : Nat} (support : List (Fin n)) (z : Assignment n) :
    xagSupportParity support z =
      parity support.length (fun i => z (support.get i)) := by
  induction support with
  | nil => rfl
  | cons i is ih =>
    rw [xagSupportParity,ih]
    rfl
/-- A data constraint is checked when its energy is nonnegative and attains
zero exactly on its declared relation. -/
private abbrev DataChecked {n : Nat} (d : CircuitConstraintData n) :=
  Encodes (fun (x : Assignment n) (s : Assignment d.auxiliaryCount) =>
    d.qubo.eval (joinAssignment x s)) d.relation
private theorem pullback_data_checked {n k : Nat} (w : Fin k → Fin n)
    {c : CircuitConstraintData k} (h : DataChecked c) :
    DataChecked (pullbackCircuitData w c) :=
  encodes_reindex h (fun x i => x (w i)) (fun x s =>
    pullback_primary_qubo_eval n k c.auxiliaryCount w c.qubo x s)
private theorem flip_data_checked {n : Nat} (flags : Assignment n)
    {c : CircuitConstraintData n} (h : DataChecked c) :
    DataChecked (flipCircuitData flags c) :=
  encodes_reindex h (clauseLiteralAssignment flags) (fun x s =>
    flip_input_qubo_eval n c.auxiliaryCount flags x c.qubo s)
set_option linter.auxLemma false in
theorem xagXorData._proof_1 {n : Nat} :
    @NeZero Nat (@Zero.ofOfNat0 Nat (@instOfNatNat (nat_lit 0))) (n+1) :=
  instNeZeroNatHAdd_1
set_option linter.auxLemma false in
/-- The XOR branch with its canonical register width and sign on the output. -/
def xagXorData (k : Nat) : CircuitConstraintData (k+1) :=
  ⟨xorOutputAuxiliaryCount k, xorOutputQubo k,
    fun z => z (@OfNat.ofNat (Fin (k+1)) (nat_lit 0)
      (@Fin.instOfNat (k+1) (@xagXorData._proof_1 k) (nat_lit 0))) = parity k (fun i => z i.succ)⟩
/-- The binary AND branch uses the Rosenberg quadratic with no auxiliary bits. -/
def xagAndData : CircuitConstraintData 3 :=
  ⟨0, circuitBinaryAndQubo, fun z => z 0 = conjunction 2 (fun i => z i.succ)⟩
private theorem clauseLiteralAssignment_false (n : Nat) (x : Assignment n) :
    clauseLiteralAssignment (fun _ => false) x = x := by
  funext i
  simp [clauseLiteralAssignment]
/-- Specialization to the unnegated XOR gate wires used by XAG. The
complement compiler remains in the exact construction. -/
def xagXorPort {n k : Nat} (output : Fin n) (inputs : Fin k → Fin n) : CircuitConstraintData n :=
  pullbackCircuitData (Fin.cases output inputs)
    (flipCircuitData (Fin.cases false (fun _ => false)) (xagXorData k))
def xagAndPort {n : Nat} (output x y : Fin n) : CircuitConstraintData n :=
  pullbackCircuitData (Fin.cases output (Fin.cases x (fun _ => y)))
    (flipCircuitData (Fin.cases false (fun _ => false)) xagAndData)
private theorem false_port_flags (k : Nat) :
    (Fin.cases false (fun _ => false) : Assignment (k+1)) = fun _ => false := by
  funext i
  exact Fin.cases rfl (fun _ => rfl) i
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

private theorem xag_pack {X : Type} {k m : Nat} {F : X → Assignment (k+m) → Int}
    {G : X → Assignment k → Assignment m → Int} {R : X → Prop}
    (eval : ∀ x r s, F x (joinAssignment r s) = G x r s)
    (pos : ∀ x r s, 0 ≤ G x r s) (zero : ∀ x, (∃ r s, G x r s = 0) ↔ R x) :
    Encodes F R := by
  have split (a : Assignment (k+m)) := join_assignment_split k m a
  exact ⟨fun x a => by rw [← split a, eval]; exact pos _ _ _, fun x =>
    (Iff.intro (fun ⟨a, h⟩ => ⟨_, _, by rwa [← split a, eval] at h⟩)
      (fun ⟨r, s, h⟩ => ⟨joinAssignment r s, (eval x r s).trans h⟩)).trans (zero x)⟩
def xagDataFamily {n : Nat} (cs : List (CircuitConstraintData n)) :
    Σ a : Nat, List (QTerm (n+a)) :=
  cs.foldr (fun c tail =>
    ⟨c.auxiliaryCount + tail.1,
      reindexTerms (familyLeftWires n c.auxiliaryCount tail.1) (quadraticTermList c.qubo) ++
      reindexTerms (familyTailWires n c.auxiliaryCount tail.1) tail.2⟩) ⟨0, []⟩
private theorem xag_data_family_certified {n : Nat} (cs : List (CircuitConstraintData n))
    (hc : ∀ c ∈ cs, DataChecked c) :
    Encodes (fun (z : Assignment n) (s : Assignment (xagDataFamily cs).1) =>
      termsEval (xagDataFamily cs).2 (joinAssignment z s)) (fun z => ∀ c ∈ cs, c.relation z) := by
  induction cs with
  | nil => exact ⟨fun _ _ => Int.le_refl 0, fun z => by
      simp [xagDataFamily,termsEval]⟩
  | cons c cs ih =>
    have head := hc c List.mem_cons_self
    have tail := ih (fun d hd => hc d (List.mem_cons_of_mem _ hd))
    let A := xagDataFamily cs
    have eq (x : Assignment n) (r : Assignment c.auxiliaryCount) (s : Assignment A.1) :
        termsEval (xagDataFamily (c::cs)).2 (joinAssignment x (joinAssignment r s)) =
        c.qubo.eval (joinAssignment x r) + termsEval A.2 (joinAssignment x s) := by
      change termsEval (reindexTerms (familyLeftWires n c.auxiliaryCount A.1)
        (quadraticTermList c.qubo) ++ reindexTerms (familyTailWires n c.auxiliaryCount A.1) A.2)
        (joinAssignment x (joinAssignment r s)) = _
      rw [termsEval_append,reindex_terms_eval,reindex_terms_eval,
        family_left_wires_assignment,family_tail_wires_assignment,quadratic_term_list_eval]
    refine xag_pack eq (fun x r s => Int.add_nonneg (head.nonnegative x r) (tail.nonnegative x s)) ?_
    intro x
    rw [List.forall_mem_cons, ← head.zero_iff x, ← tail.zero_iff x]
    constructor
    · rintro ⟨r, s, h⟩
      have hr := head.nonnegative x r
      have hs : 0 ≤ termsEval A.2 (joinAssignment x s) := tail.nonnegative x s
      exact ⟨⟨r, by omega⟩, ⟨s, by
        change termsEval A.2 (joinAssignment x s) = 0
        omega⟩⟩
    · rintro ⟨⟨r,hr⟩,⟨s,hs⟩⟩
      exact ⟨r, s, by rw [hr,hs]; rfl⟩

def xagDataObserve (n internal observed primary : Nat)
    (reorder : Fin primary → Fin ((n+observed)+internal))
    (cs : List (CircuitConstraintData primary)) :
    Σ a : Nat, Quadratic ((n+observed)+a) :=
  let family := xagDataFamily cs
  ⟨internal + family.1, existentialPrimaryQubo (n+observed) internal family.1
    (pullbackPrimaryQubo ((n+observed)+internal) primary family.1 reorder (termsCompile family.2))⟩
private theorem xag_data_observe_certified {n k m p : Nat} (w : Fin p → Fin ((n+m)+k))
    (cs : List (CircuitConstraintData p)) (hc : ∀ c ∈ cs, DataChecked c) :
    Encodes (fun (z : Assignment (n+m)) (s : Assignment (xagDataObserve n k m p w cs).1) =>
      (xagDataObserve n k m p w cs).2.eval (joinAssignment z s))
      (fun z => ∃ r : Assignment k, ∀ c ∈ cs, c.relation (fun i => joinAssignment z r (w i))) := by
  let A := xagDataFamily cs
  have h := xag_data_family_certified cs hc
  have eq (z : Assignment (n+m)) (r : Assignment k) (s : Assignment A.1) :
      (xagDataObserve n k m p w cs).2.eval (joinAssignment z (joinAssignment r s)) =
        termsEval A.2 (joinAssignment (fun i => joinAssignment z r (w i)) s) := by
    change (existentialPrimaryQubo (n+m) k A.1
      (pullbackPrimaryQubo ((n+m)+k) p A.1 w (termsCompile A.2))).eval
      (joinAssignment z (joinAssignment r s)) = _
    rw [existential_primary_qubo_eval,pullback_primary_qubo_eval,termsCompile_correct]
  refine xag_pack eq (fun z r s => h.nonnegative _ s) ?_
  intro z
  exact exists_congr (fun r => h.zero_iff _)

def appendCircuitAssignment {n : Nat} (z : Assignment n) (b : Bool) : Assignment (n+1) :=
  fun i => if h : i.val<n then z ⟨i.val,h⟩ else b
def circuitPrefixAssignment {n : Nat} (z : Assignment (n+1)) : Assignment n :=
  fun i => z i.castSucc
theorem circuit_prefix_append {n : Nat} (z : Assignment n) (b : Bool) :
    circuitPrefixAssignment (appendCircuitAssignment z b) = z := by
  funext i
  simp [circuitPrefixAssignment,appendCircuitAssignment]
theorem circuit_last_append {n : Nat} (z : Assignment n) (b : Bool) :
    appendCircuitAssignment z b (Fin.last n) = b := by simp [appendCircuitAssignment]
theorem circuit_append_prefix_last {n : Nat} (z : Assignment (n+1)) :
    appendCircuitAssignment (circuitPrefixAssignment z) (z (Fin.last n)) = z := by
  funext i
  by_cases hi : i.val<n
  · simp [appendCircuitAssignment,circuitPrefixAssignment,hi]
  · have he : Fin.last n = i := by
      apply Fin.ext
      have h := i.isLt
      simp only [Fin.val_last]
      omega
    simp [appendCircuitAssignment,hi,he]
def circuitInitialAssignment (n k : Nat) (z : Assignment (n+k)) : Assignment n :=
  fun i => z (inputIndex n k i)
theorem circuit_initial_zero (n : Nat) (z : Assignment (n+0)) :
    circuitInitialAssignment n 0 z = z := rfl
theorem circuit_initial_prefix (n k : Nat) (z : Assignment (n+(k+1))) :
    circuitInitialAssignment n k (circuitPrefixAssignment z) =
      circuitInitialAssignment n (k+1) z := rfl

structure XagSupportGate (n : Nat) where
  leftSupport : List (Fin n)
  rightSupport : List (Fin n)
def xagSupportGateValue {n : Nat} (g : XagSupportGate n) (z : Assignment n) : Bool :=
  xagSupportParity g.leftSupport z && xagSupportParity g.rightSupport z
inductive XagSupportCircuit (n : Nat) : Nat → Type where
  | empty : XagSupportCircuit n 0
  | append {k : Nat} (prior : XagSupportCircuit n k) (gate : XagSupportGate (n+k)) :
      XagSupportCircuit n (k+1)
def xagEvaluation {n : Nat} :
    {k : Nat} → XagSupportCircuit n k → Assignment n → Assignment (n+k)
  | _,.empty,x => x
  | _,.append prior g,x =>
    appendCircuitAssignment (xagEvaluation prior x)
      (xagSupportGateValue g (xagEvaluation prior x))
theorem xag_evaluation_initial {n k : Nat} (c : XagSupportCircuit n k) (x : Assignment n) :
    circuitInitialAssignment n k (xagEvaluation c x) = x := by
  induction c with
  | empty => exact circuit_initial_zero n x
  | @append k prior g ih =>
    rw [← circuit_initial_prefix,xagEvaluation,circuit_prefix_append]
    exact ih

def tailCircuitReorderWires (n k m : Nat) :
    Fin (n+(k+m)) → Fin ((n+m)+k) :=
  fun i => if h1 : i.val<n then ⟨i.val,by omega⟩
    else if h2 : i.val<n+k then ⟨i.val+m,by omega⟩
    else ⟨i.val-k,by have hi := i.isLt; omega⟩
def reorderCircuitObservableWires (n k m : Nat) :
    Fin ((n+k)+m) → Fin ((n+m)+k) :=
  fun i => if h1 : i.val<n then ⟨i.val,by omega⟩
    else if h2 : i.val<n+k then ⟨i.val+m,by omega⟩
    else ⟨i.val-k,by have hi := i.isLt; omega⟩
theorem reorder_circuit_observable_assignment (n k m : Nat)
    (x : Assignment n) (r : Assignment k) (y : Assignment m) :
    (fun i => joinAssignment (joinAssignment x y) r
        (reorderCircuitObservableWires n k m i)) =
      joinAssignment (joinAssignment x r) y := by
  funext i
  by_cases h1 : i.val<n
  · have h2 : i.val<n+k := by omega
    have h3 : i.val<n+m := by omega
    simp [reorderCircuitObservableWires,joinAssignment,h1,h2,h3]
  · by_cases h2 : i.val<n+k
    · have h3 : ¬ i.val+m<n+m := by omega
      simp [reorderCircuitObservableWires,joinAssignment,h1,h2,h3]
      apply congrArg r
      apply Fin.ext
      change i.val+m-(n+m) = i.val-n
      omega
    · have h3 : i.val-k<n+m := by have hi := i.isLt; omega
      have h4 : ¬ i.val-k<n := by omega
      simp [reorderCircuitObservableWires,joinAssignment,h1,h2,h3,h4]
      apply congrArg y
      apply Fin.ext
      change i.val-k-n = i.val-(n+k)
      omega
private theorem xag_node_reorder_assignment (n : Nat) (x : Assignment n)
    (r : Assignment 2) (y : Assignment 1) :
    (fun i => joinAssignment (joinAssignment x y) r (tailCircuitReorderWires n 2 1 i)) =
      joinAssignment x (joinAssignment r y) :=
  (reorder_circuit_observable_assignment n 2 1 x r y).trans
    (reassociate_primary_assignment n 2 1 x r y).symm
private theorem xag_xor_port_relation {n k : Nat} (o : Fin n) (w : Fin k → Fin n) (z : Assignment n) :
    (xagXorPort o w).relation z ↔ z o = parity k (fun i => z (w i)) := by
  change _ = _ ↔ _
  simp only [false_port_flags,clauseLiteralAssignment_false,Fin.cases_zero,Fin.cases_succ]
private theorem xag_and_port_relation {n : Nat} (o a b : Fin n) (z : Assignment n) :
    (xagAndPort o a b).relation z ↔ z o = (z a && z b) := by
  change _ = _ ↔ _
  simp only [false_port_flags,clauseLiteralAssignment_false,Fin.cases_zero,Fin.cases_succ]
  have h : Fin.cases a (fun _ : Fin 1 => b) (1 : Fin 2) = b := rfl
  simp [conjunction,h]
private theorem xag_xor_port_certified {n k : Nat} (o : Fin n) (w : Fin k → Fin n) :
    DataChecked (xagXorPort o w) := by
  have h := pullback_data_checked (Fin.cases o w)
    (flip_data_checked (Fin.cases false (fun _ => false))
      (show DataChecked (xagXorData k) from xor_output_encodes_assignments k))
  exact ⟨h.nonnegative,h.zero_iff⟩
private theorem xag_and_port_certified {n : Nat} (o a b : Fin n) : DataChecked (xagAndPort o a b) := by
  have base : DataChecked xagAndData := encodes_no_auxiliary circuitBinaryAndQubo
    (fun z => z 0 = conjunction 2 (fun i => z i.succ)) (by decide +kernel)
  have h := pullback_data_checked (Fin.cases o (Fin.cases a (fun _ => b)))
    (flip_data_checked (Fin.cases false (fun _ => false)) base)
  exact ⟨h.nonnegative,h.zero_iff⟩
def xagNodeRows {n : Nat} (g : XagSupportGate n) : List (CircuitConstraintData (n+(2+1))) :=
  [xagAndPort (Fin.last (n+2)) (Fin.last n).castSucc.castSucc (Fin.last (n+1)).castSucc,
   pullbackCircuitData Fin.castSucc (xagXorPort (Fin.last (n+1))
     (fun i => (g.rightSupport.get i).castSucc.castSucc)),
   pullbackCircuitData Fin.castSucc (pullbackCircuitData Fin.castSucc
     (xagXorPort (Fin.last n) (fun i => (g.leftSupport.get i).castSucc)))]
private theorem xag_node_rows_certified {n : Nat} (g : XagSupportGate n) :
    ∀ c ∈ xagNodeRows g, DataChecked c := by
  intro c hc
  simp only [xagNodeRows,List.mem_cons,List.not_mem_nil,or_false] at hc
  rcases hc with rfl | rfl | rfl
  · exact xag_and_port_certified _ _ _
  · exact pullback_data_checked _ (xag_xor_port_certified _ _)
  · exact pullback_data_checked _ (pullback_data_checked _ (xag_xor_port_certified _ _))
def xagLocalNodeData {n : Nat} (g : XagSupportGate n) : CircuitConstraintData (n+1) :=
  let packed := xagDataObserve n 2 1 (n+(2+1)) (tailCircuitReorderWires n 2 1) (xagNodeRows g)
  ⟨packed.1, packed.2, fun z => z (Fin.last n) = xagSupportGateValue g (circuitPrefixAssignment z)⟩
private theorem xag_node_rows_eval {n : Nat} (g : XagSupportGate n)
    (x : Assignment n) (r : Assignment 2) (y : Assignment 1) :
    (∀ c ∈ xagNodeRows g, c.relation (joinAssignment x (joinAssignment r y))) ↔
      y 0 = (r 0 && r 1) ∧ r 1 = xagSupportParity g.rightSupport x ∧
        r 0 = xagSupportParity g.leftSupport x := by
  let z := joinAssignment x (joinAssignment r y)
  have hi (i : Fin n) : z i.castSucc.castSucc.castSucc = x i :=
    joinAssignment_input x (joinAssignment r y) i
  have hl : z (Fin.last n).castSucc.castSucc = r 0 := by
    change z (auxIndex n (2+1) (inputIndex 2 1 0)) = _
    simp only [z,joinAssignment_aux,joinAssignment_input]
  have hr : z (Fin.last (n+1)).castSucc = r 1 := by
    change z (auxIndex n (2+1) (inputIndex 2 1 1)) = _
    simp only [z,joinAssignment_aux,joinAssignment_input]
  have ho : z (Fin.last (n+2)) = y 0 := by
    change z (auxIndex n (2+1) (auxIndex 2 1 0)) = _
    simp only [z,joinAssignment_aux]
  change (∀ c ∈ xagNodeRows g, c.relation z) ↔ _
  simp only [xagNodeRows,List.forall_mem_cons,pullbackCircuitData,
    xag_and_port_relation,xag_xor_port_relation,hi,hl,hr,ho,xag_support_fin_parity]
  simp
private theorem xag_node_certified {n : Nat} (g : XagSupportGate n) : DataChecked (xagLocalNodeData g) := by
  have h := xag_data_observe_certified (tailCircuitReorderWires n 2 1)
    (xagNodeRows g) (xag_node_rows_certified g)
  refine ⟨h.nonnegative, fun z => (h.zero_iff z).trans ?_⟩
  rw [← join_assignment_split n 1 z]
  let x : Assignment n := fun i => z (inputIndex n 1 i)
  let y : Assignment 1 := fun i => z (auxIndex n 1 i)
  change (∃ r : Assignment 2, ∀ c ∈ xagNodeRows g,
    c.relation (fun i => joinAssignment (joinAssignment x y) r (tailCircuitReorderWires n 2 1 i))) ↔
    joinAssignment x y (Fin.last n) = xagSupportGateValue g (circuitPrefixAssignment (joinAssignment x y))
  have hp : circuitPrefixAssignment (joinAssignment x y) = x := by
    funext i
    exact joinAssignment_input x y i
  have ho : joinAssignment x y (Fin.last n) = y 0 := joinAssignment_aux x y 0
  simp only [xag_node_reorder_assignment,xag_node_rows_eval,hp,ho,xagSupportGateValue]
  constructor
  · rintro ⟨r,ho,hr,hl⟩
    rwa [hl,hr] at ho
  · intro hh
    let r : Assignment 2 := Fin.cases (xagSupportParity g.leftSupport x)
      (fun _ => xagSupportParity g.rightSupport x)
    exact ⟨r,hh,rfl,rfl⟩

def xagLocalStateData {n : Nat} : {k : Nat} → XagSupportCircuit n k → List (CircuitConstraintData (n+k))
  | _, .empty => []
  | _, .append prior g => xagLocalNodeData g ::
      (xagLocalStateData prior).map (pullbackCircuitData Fin.castSucc)
def xagLocalObservableData (n k m : Nat) (i : Fin m) (support : List (Fin (n+k))) :
    CircuitConstraintData ((n+k)+m) :=
  xagXorPort (auxIndex (n+k) m i) (fun j => inputIndex (n+k) m (support.get j))
def xagLocalOutputDataConstraints {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) : List (CircuitConstraintData ((n+k)+m)) :=
  (xagLocalStateData c).map (pullbackCircuitData (inputIndex (n+k) m)) ++
    List.ofFn (fun i => xagLocalObservableData n k m i (outputs i))
def xagLocalOutputData {n k m : Nat} (c : XagSupportCircuit n k) (outputs : Fin m → List (Fin (n+k))) :
    Σ a : Nat, Quadratic ((n+m)+a) :=
  xagDataObserve n k m ((n+k)+m) (reorderCircuitObservableWires n k m) (xagLocalOutputDataConstraints c outputs)
private theorem xag_state_data_certified {n k : Nat} (c : XagSupportCircuit n k) :
    ∀ q ∈ xagLocalStateData c, DataChecked q := by
  induction c with
  | empty => exact List.forall_mem_nil _
  | append prior g ih =>
    rw [xagLocalStateData,List.forall_mem_cons,List.forall_mem_map]
    exact ⟨xag_node_certified g, fun q h => pullback_data_checked Fin.castSucc (ih q h)⟩
private theorem xag_output_data_certified {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) :
    ∀ q ∈ xagLocalOutputDataConstraints c outputs, DataChecked q := by
  rw [xagLocalOutputDataConstraints,List.forall_mem_append,List.forall_mem_map,List.forall_mem_ofFn_iff]
  exact ⟨fun q h => pullback_data_checked _ (xag_state_data_certified c q h), fun i => xag_xor_port_certified _ _⟩
private theorem xag_state_trace {n k : Nat} (c : XagSupportCircuit n k) (z : Assignment (n+k)) :
    (∀ q ∈ xagLocalStateData c, q.relation z) ↔
      z = xagEvaluation c (circuitInitialAssignment n k z) := by
  induction c with
  | empty => simp [xagLocalStateData,xagEvaluation,circuit_initial_zero]
  | @append k prior g ih =>
    simp only [xagLocalStateData,List.forall_mem_cons,List.forall_mem_map]
    change (z (Fin.last _) = xagSupportGateValue g (circuitPrefixAssignment z) ∧
      ∀ q ∈ xagLocalStateData prior, q.relation (circuitPrefixAssignment z)) ↔ _
    rw [ih,circuit_initial_prefix,xagEvaluation]
    constructor
    · rintro ⟨ho,hp⟩
      rw [← hp,← ho]
      exact (circuit_append_prefix_last z).symm
    · intro h
      have hp := congrArg circuitPrefixAssignment h
      have ho : z (Fin.last (n+k)) =
          xagSupportGateValue g (xagEvaluation prior (circuitInitialAssignment n (k+1) z)) :=
        (congrFun h (Fin.last (n+k))).trans (circuit_last_append _ _)
      rw [circuit_prefix_append] at hp
      exact ⟨ho.trans (congrArg (xagSupportGateValue g) hp.symm),hp⟩
private theorem xag_output_trace {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) (x : Assignment n) (z : Assignment k) (y : Assignment m) :
    (∀ q ∈ xagLocalOutputDataConstraints c outputs,
      q.relation (joinAssignment (joinAssignment x z) y)) ↔
      joinAssignment x z = xagEvaluation c x ∧ ∀ i, y i = xagSupportParity (outputs i) (xagEvaluation c x) := by
  have hin : circuitInitialAssignment n k (joinAssignment x z) = x := by
    funext i
    exact joinAssignment_input x z i
  simp only [xagLocalOutputDataConstraints,List.forall_mem_append,List.forall_mem_map,
    List.forall_mem_ofFn_iff,pullbackCircuitData,joinAssignment_input,xagLocalObservableData,
    xag_xor_port_relation,joinAssignment_aux,← xag_support_fin_parity,xag_state_trace,hin]
  exact and_congr_right (fun h => by
    change joinAssignment x z = _ at h
    rw [h])

theorem xag_local_output_data_encodes {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) :
    Encodes (fun (xy : Assignment n × Assignment m) (s : Assignment (xagLocalOutputData c outputs).1) =>
      (xagLocalOutputData c outputs).2.eval (joinAssignment (joinAssignment xy.1 xy.2) s))
      (fun xy => ∀ i, xy.2 i = xagSupportParity (outputs i) (xagEvaluation c xy.1)) := by
  have h := xag_data_observe_certified (reorderCircuitObservableWires n k m)
    (xagLocalOutputDataConstraints c outputs) (xag_output_data_certified c outputs)
  refine ⟨fun xy => h.nonnegative (joinAssignment xy.1 xy.2),
    fun xy => (h.zero_iff (joinAssignment xy.1 xy.2)).trans ?_⟩
  simp only [reorder_circuit_observable_assignment,xag_output_trace]
  constructor
  · exact fun ⟨_, _,hy⟩ => hy
  · intro hy
    let z := xagEvaluation c xy.1
    let r : Assignment k := fun i => z (auxIndex n k i)
    have hz : (fun i => z (inputIndex n k i)) = xy.1 := xag_evaluation_initial c xy.1
    have he := join_assignment_split n k z
    rw [hz] at he
    exact ⟨r,he,hy⟩
end
end CryptoQUBO
