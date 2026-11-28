module
public import Mathlib.Algebra.BigOperators.Fin
public import Mathlib.Data.Finset.Image
public import Mathlib.Data.Finset.Range
public import Mathlib.Data.Fintype.Fin
public import Mathlib.Data.List.FinRange
public import Mathlib.Tactic.Abel
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring
/-! The exact unbounded-arity OR and AND output certificates.
The two binary shortcuts used by the circuit compiler are checked with its count packet. -/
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
  induction b with
  | nil => simp [termsEval, affineEval]
  | cons t ts ih =>
    change termEval x (multiplyLinearTerms a t) +
      termsEval (ts.map (multiplyLinearTerms a)) x =
      linearTermEval x a * (linearTermEval x t + affineEval ts x)
    rw [multiplyLinearTerms_correct, ih, Int.mul_add]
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
set_option bootstrap.genMatcherCode false in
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

def parity : (arity : Nat) → Assignment arity → Bool
  | 0, _ => false
  | arity + 1, x => Bool.xor (x 0) (parity arity (fun i => x i.succ))

inductive BooleanGateKind where
  | orGate | andGate | xorGate
  deriving DecidableEq

def booleanGateValue (g : BooleanGateKind) (k : Nat) (x : Assignment k) : Bool :=
  match g with
  | .orGate => disjunction k x
  | .andGate => conjunction k x
  | .xorGate => parity k x

def weightedPairTerms {total : Nat} :
    (m : Nat) → (Fin m → Int) → (Fin m → Fin total) → List (QTerm total)
  | 0,_,_ => []
  | m+1,w,embed =>
    affineProduct [.linear (w 0) (embed 0)]
      (weightedAffine m (fun i => w i.succ) (fun i => embed i.succ)) ++
    weightedPairTerms m (fun i => w i.succ) (fun i => embed i.succ)

def olderAuxiliaryLinear {total : Nat} (n : Int) :
    (m : Nat) → (Fin m → Int) → (Fin m → Fin total) → List (QTerm total)
  | 0,_,_ => []
  | m+1,w,embed => .linear (w 0*(w 0-(2*n-1))/2) (embed 0) ::
    olderAuxiliaryLinear n m (fun i => w i.succ) (fun i => embed i.succ)

def olderAuxiliaryTerms (n : Nat) (m : Nat) (w : Fin m → Int) : List (QTerm m) :=
  olderAuxiliaryLinear (n : Int) m w id ++ weightedPairTerms m w id

def binaryWeights : (m : Nat) → Fin m → Int
  | 0 => Fin.elim0
  | m+1 => Fin.cases 1 (fun i => 2*binaryWeights m i)

def olderRangeWeights (span : Nat) : (m : Nat) → Fin m → Int
  | 0 => Fin.elim0
  | m+1 => Fin.cases ((span+1-powTwo (m+1) : Nat) : Int)
      (fun i => 2*binaryWeights m i)

def olderGeneralClauseQubo (n : Nat) : Quadratic (n+(n-1).log2) :=
  olderKSatQubo n (n-1).log2 (olderRangeWeights (n-1) (n-1).log2)
    (olderAuxiliaryTerms n (n-1).log2 (olderRangeWeights (n-1) (n-1).log2))
    ((n : Int)*((n : Int)-1)/2)

def smallDisjunctionQubo (n : Nat) : Quadratic (n+(n-1).log2) :=
  { constant := 1, linear := fun _ => -1, pair := fun _ _ => 1 }

def optimalDisjunctionQubo (n : Nat) : Quadratic (n+(n-1).log2) :=
  if 3 ≤ n then olderGeneralClauseQubo n else smallDisjunctionQubo n

def optimalSignedClauseQubo (n : Nat) (flags : Assignment n) : Quadratic (n+(n-1).log2) :=
  flipInputQubo n (n-1).log2 flags (optimalDisjunctionQubo n)

def binaryValue : (width : Nat) → Assignment width → Nat
  | 0, _ => 0
  | width + 1, x => natBit (x 0) + 2 * binaryValue width (fun i => x i.succ)

theorem binaryValue_bound (width : Nat) (x : Assignment width) : binaryValue width x < 2 ^ width := by
  induction width with
  | zero => simp [binaryValue]
  | succ width ih =>
    have ht := ih (fun i => x i.succ)
    cases hb : x 0 <;> simp only [binaryValue, hb, natBit, Bool.false_eq_true,
      ↓reduceIte, Nat.pow_succ] <;> omega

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

def weightedSum (m : Nat) (w : Fin m → Int) (s : Assignment m) : Int :=
  sumFn m (fun i => w i * bit (s i))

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

def adjacentPenalty (population target : Int) : Int :=
  (population - target) * (population - target - 1)
theorem adjacentPenalty_zero_iff (p t : Int) :
    adjacentPenalty p t = 0 ↔ p = t ∨ p = t + 1 := by
  simp only [adjacentPenalty, Int.mul_eq_zero]
  omega

theorem adjacent_penalty_nonnegative (p t : Int) : 0 ≤ adjacentPenalty p t := by
  unfold adjacentPenalty
  by_cases h : p ≤ t
  · exact mul_nonneg_of_nonpos_of_nonpos (by omega) (by omega)
  · exact mul_nonneg (by omega) (by omega)
theorem adjacent_penalty_zero_population (t : Int) (h : 1 ≤ t) : 2 ≤ adjacentPenalty 0 t := by
  unfold adjacentPenalty
  nlinarith [show 0 ≤ (t-1)*(t+2) from mul_nonneg (by omega) (by omega)]

theorem weighted_sum_succ (m : Nat) (w : Fin (m+1) → Int) (s : Assignment (m+1)) :
    weightedSum (m+1) w s = w 0 * bit (s 0) + weightedSum m (fun i => w i.succ) (fun i => s i.succ) := by
  simp [weightedSum,sumFn,List.ofFn_succ]

theorem binary_weights_sum (m : Nat) (s : Assignment m) : weightedSum m (binaryWeights m) s = (binaryValue m s : Int) := by
  induction m with
  | zero => rfl
  | succ m ih =>
    rw [weighted_sum_succ]
    simp only [binaryWeights,Fin.cases_zero,Fin.cases_succ,Int.one_mul]
    have ht := ih (fun i => s i.succ)
    change bit (s 0) +
      sumFn m (fun i => 2*binaryWeights m i*bit (s i.succ)) =
      (binaryValue (m+1) s : Int)
    simp only [Int.mul_assoc]
    rw [sumFn_left_mul]
    change bit (s 0) + 2*weightedSum m (binaryWeights m) (fun i => s i.succ) = _
    rw [ht]
    simp [binaryValue,natBit_cast]

theorem auxiliary_energy_twice {total : Nat} (n : Int) (m : Nat)
    (w : Fin m → Int) (f : Fin m → Fin total) (s : Assignment total) :
    let u := weightedSum m w (fun i => s (f i))
    2*(termsEval (olderAuxiliaryLinear n m w f) s + termsEval (weightedPairTerms m w f) s) =
      u*u-(2*n-1)*u := by
  induction m with
  | zero => simp [weightedSum,sumFn,olderAuxiliaryLinear,weightedPairTerms,termsEval]
  | succ m ih =>
    have tail := ih (fun i => w i.succ) (fun i => f i.succ)
    have head := integer_adjacent_coefficient_even (w 0) n
    simp only [weightedPairTerms,termsEval_append,affineProduct_eval,weighted_affine_eval,
      affineEval_cons,affineEval_nil,linearTermEval,Int.add_zero,olderAuxiliaryLinear,
      weighted_sum_succ] at ⊢
    change 2*((w 0*(w 0-(2*n-1))/2)*bit (s (f 0)) +
      termsEval (olderAuxiliaryLinear n m (fun i => w i.succ) (fun i => f i.succ)) s +
      (_ + termsEval (weightedPairTerms m (fun i => w i.succ) (fun i => f i.succ)) s)) = _
    dsimp only at tail ⊢
    cases s (f 0) <;>
      simp [bit,weightedSum,Int.two_mul,Int.sub_mul,Int.mul_add,Int.mul_sub,
        Int.mul_assoc,Int.mul_comm] at tail head ⊢ <;> omega
theorem older_general_qubo_twice (n m : Nat) (w : Fin m → Int)
    (x : Assignment n) (s : Assignment m) :
    2*(olderKSatQubo n m w (olderAuxiliaryTerms n m w) ((n : Int)*((n : Int)-1)/2)).eval
        (joinAssignment x s) =
      adjacentPenalty (population n x : Int) ((n : Int)-1-weightedSum m w s) := by
  have hl := auxiliary_energy_twice (n : Int) m w id s
  have hp := integer_choose_two_twice (population n x : Int)
  have hn := integer_choose_two_twice (n : Int)
  simp only [older_k_sat_qubo_population,olderKSatPopulationEnergy,olderAuxiliaryTerms,
    termsEval_append,weightedSum,adjacentPenalty,id_eq,Int.two_mul,Int.add_mul,Int.mul_add,
    Int.sub_mul,Int.mul_sub,Int.mul_one,Int.one_mul] at hl hp hn ⊢
  simp only [Int.mul_comm] at hl hp hn ⊢
  omega
theorem range_weight_interval (m n : Nat) (hl : 2^(m+1) ≤ n) (hu : n ≤ 2^(m+2)) :
    (∀ s, weightedSum (m+1) (olderRangeWeights (n-1) (m+1)) s ≤ (n : Int)-2) ∧
      ∀ v < n, ∃ s, (weightedSum (m+1) (olderRangeWeights (n-1) (m+1)) s : Int) ≤ v ∧
        (v : Int) < weightedSum (m+1) (olderRangeWeights (n-1) (m+1)) s + 2 := by
  have he (s : Assignment (m+1)) :
      weightedSum (m+1) (olderRangeWeights (n-1) (m+1)) s =
        (↑(n-2^(m+1) : Nat) : Int)*bit (s 0) + 2*(binaryValue m (fun i => s i.succ) : Int) := by
    rw [weighted_sum_succ]
    simp only [olderRangeWeights,Fin.cases_zero,Fin.cases_succ]
    have hn : n-1+1=n := by have := Nat.two_pow_pos (m+1); omega
    simp only [hn,Int.mul_assoc,weightedSum,sumFn_left_mul]
    rw [← binary_weights_sum]
    rfl
  have hl' := hl
  simp only [Nat.pow_succ] at hl hu
  constructor
  · intro s
    have cap := binaryValue_bound m (fun i => s i.succ)
    rw [he]
    cases s 0 <;> simp [bit,Nat.pow_succ] <;> omega
  · intro v hv
    simp only [Nat.pow_succ] at he
    by_cases h : v < 2^m*2
    · obtain ⟨tail,ht⟩ := binaryValue_covers m (v/2) (by omega)
      exact ⟨Fin.cases false tail,by simp [he,ht,bit]; omega⟩
    · let a := n-2^m*2
      have hq : (v-a)/2 < 2^m := by dsimp [a]; omega
      obtain ⟨tail,ht⟩ := binaryValue_covers m ((v-a)/2) hq
      exact ⟨Fin.cases true tail,by simp [he,ht,bit,a]; omega⟩

theorem older_range_general_realizes_cost (n m : Nat) (hn : 3 ≤ n) (hw : (n-1).log2 = m+1) :
    RealizesCost
      (fun (x : Assignment n) (s : Assignment (m+1)) =>
        (olderKSatQubo n (m+1) (olderRangeWeights (n-1) (m+1))
          (olderAuxiliaryTerms n (m+1) (olderRangeWeights (n-1) (m+1)))
          ((n : Int)*((n : Int)-1)/2)).eval (joinAssignment x s))
      (fun x => if disjunction n x then 0 else 1) := by
  let w := olderRangeWeights (n-1) (m+1)
  have hp := Nat.log2_self_le (show n-1 ≠ 0 by omega)
  have hq := Nat.lt_log2_self (n := n-1)
  rw [hw] at hp hq
  change RealizesCost
    (fun (x : Assignment n) (s : Assignment (m+1)) =>
      (olderKSatQubo n (m+1) w (olderAuxiliaryTerms n (m+1) w)
        ((n : Int)*((n : Int)-1)/2)).eval (joinAssignment x s)) _
  have hi : n ≤ 2^(m+2) := by simp only [Nat.pow_succ] at hq ⊢; omega
  obtain ⟨bound,cover⟩ := range_weight_interval m n (by omega) hi
  have energy := older_general_qubo_twice n (m+1) w
  constructor
  · intro x s
    have he := energy x s
    by_cases b : disjunction n x = true
    · rw [ite_eq_left b]
      have h := adjacent_penalty_nonnegative (population n x : Int) ((n : Int)-1-weightedSum _ w s)
      omega
    · have hz := Nat.eq_zero_of_not_pos (fun h => b ((population_positive_iff n x).mp h))
      rw [hz,Int.natCast_zero] at he
      have hb := bound s
      change weightedSum _ w s ≤ _ at hb
      have h := adjacent_penalty_zero_population ((n : Int)-1-weightedSum _ w s) (by omega)
      rw [ite_eq_right b]
      omega
  · intro x
    let p := population n x
    have hp := population_bound n x
    by_cases b : disjunction n x = true
    · have pos := (population_positive_iff n x).mpr b
      obtain ⟨s,low,high⟩ := cover (n-p) (by dsimp [p]; omega)
      have he := energy x s
      have hz : adjacentPenalty (p : Int) ((n : Int)-1-weightedSum _ w s) = 0 := by
        apply (adjacentPenalty_zero_iff _ _).mpr
        change (weightedSum _ w s : Int) ≤ (n-p : Nat) at low
        change ((n-p : Nat) : Int) < weightedSum _ w s + 2 at high
        change p ≤ n at hp
        omega
      change 2*_ = adjacentPenalty (p : Int) ((n : Int)-1-weightedSum _ w s) at he
      rw [hz] at he
      exact ⟨s,by rw [ite_eq_left b]; omega⟩
    · obtain ⟨s,low,high⟩ := cover (n-1) (by omega)
      have hb := bound s
      have hm : weightedSum _ w s = (n : Int)-2 := by
        change weightedSum _ w s ≤ _ at hb
        change ((n-1 : Nat) : Int) < weightedSum _ w s + 2 at high
        omega
      have hz := Nat.eq_zero_of_not_pos (fun h => b ((population_positive_iff n x).mp h))
      have he := energy x s
      rw [hm,hz,Int.natCast_zero,show (n : Int)-1-((n : Int)-2)=1 by omega] at he
      exact ⟨s,by rw [ite_eq_right b]; simp [adjacentPenalty] at he; omega⟩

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
      simp [smallDisjunctionQubo,Quadratic.eval,joinAssignment,disjunction,
        List.ofFn_succ,bit,hx,hy]

theorem small_disjunction_unit_cost (n : Nat) (hn : n ≤ 2) : RealizesCost (fun (x : Assignment n) (s : Assignment (n-1).log2) => (smallDisjunctionQubo n).eval (joinAssignment x s)) (fun x => if disjunction n x then 0 else 1) := by
  refine ⟨?_,?_⟩
  · intro x s
    simpa only [small_disjunction_eval n hn] using (Int.le_refl (if disjunction n x then 0 else 1))
  · intro x; exact ⟨(fun _ => false),small_disjunction_eval n hn x _⟩

theorem optimal_disjunction_unit_cost (n : Nat) : RealizesCost (fun (x : Assignment n) (s : Assignment (n-1).log2) => (optimalDisjunctionQubo n).eval (joinAssignment x s)) (fun x => if disjunction n x then 0 else 1) := by
  by_cases hn : 3 ≤ n
  · simpa only [optimalDisjunctionQubo,hn,ite_true] using older_general_clause_realizes_cost n hn
  · simpa only [optimalDisjunctionQubo,hn,ite_false] using small_disjunction_unit_cost n (by omega)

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

theorem optimal_signed_clause_unit_cost (n : Nat) (flags : Assignment n) : RealizesCost (fun (x : Assignment n) (s : Assignment (n-1).log2) => (optimalSignedClauseQubo n flags).eval (joinAssignment x s)) (fun x => if disjunction n (clauseLiteralAssignment flags x) then 0 else 1) := by
  exact flip_input_realizes_cost n (n-1).log2 flags (optimalDisjunctionQubo n)
    (fun x => if disjunction n x then 0 else 1) (optimal_disjunction_unit_cost n)

abbrev orOutputAuxiliaryCount (k : Nat) := (k+1-1).log2

def orOutputFlags (k : Nat) : Assignment (k+1) := Fin.cases true (fun _ => false)

theorem or_output_clause_predicate (k : Nat) (r : Bool) (x : Assignment k) :
    disjunction (k+1)
      (clauseLiteralAssignment (orOutputFlags k) (Fin.cases r x)) =
      (!r || disjunction k x) := by
  have he : clauseLiteralAssignment (orOutputFlags k) (Fin.cases r x) =
      Fin.cases (!r) x := by
    funext i
    refine Fin.cases ?_ (fun j => ?_) i
    · cases r <;> rfl
    · simp [clauseLiteralAssignment,orOutputFlags]
  rw [he]
  rfl

set_option linter.auxLemma false in
theorem orOutputQubo._proof_1 {k : Nat} :
    @NeZero Nat (@Zero.ofOfNat0 Nat (@instOfNatNat (nat_lit 0))) (k+1) := instNeZeroNatHAdd_1
set_option linter.auxLemma false in
def orOutputQubo (k : Nat) : Quadratic ((k+1)+(orOutputAuxiliaryCount k)) :=
  termsCompile
    (quadraticTermList (optimalSignedClauseQubo (k+1) (orOutputFlags k)) ++
     affineProduct [.constant 1,.linear (-1) (inputIndex (k+1) (orOutputAuxiliaryCount k) (@OfNat.ofNat (Fin (k+1)) (nat_lit 0) (@Fin.instOfNat (k+1) (@orOutputQubo._proof_1 k) (nat_lit 0))))]
       (populationAffine k (fun i => inputIndex (k+1) (orOutputAuxiliaryCount k) i.succ)))

theorem or_output_qubo_eval (k : Nat) (r : Bool) (x : Assignment k)
    (s : Assignment (orOutputAuxiliaryCount k)) :
    (orOutputQubo k).eval (joinAssignment (Fin.cases r x) s) =
      (optimalSignedClauseQubo (k+1) (orOutputFlags k)).eval
        (joinAssignment (Fin.cases r x) s) +
      (1-bit r)*(population k x : Int) := by
  rw [orOutputQubo,termsCompile_correct,termsEval_append,quadratic_term_list_eval,
    affineProduct_eval,populationAffine_correct]
  simp [affineEval,linearTermEval,joinAssignment_input,Int.sub_eq_add_neg]

def orOutputCost (k : Nat) (r : Bool) (x : Assignment k) : Int :=
  (if !r || disjunction k x then 0 else 1) + (1-bit r)*(population k x : Int)

theorem or_output_cost_nonnegative (k : Nat) (r : Bool) (x : Assignment k) :
    0 ≤ orOutputCost k r x := by
  cases r <;> cases h : disjunction k x <;> simp [orOutputCost,bit,h]

theorem or_output_cost_zero_iff (k : Nat) (r : Bool) (x : Assignment k) :
    orOutputCost k r x = 0 ↔ r = disjunction k x := by
  have hp := population_positive_iff k x
  cases r <;> cases h : disjunction k x <;>
    simp [orOutputCost,bit,h] at hp ⊢ <;> omega

theorem head_tail_assignment (k : Nat) (z : Assignment (k+1)) :
    Fin.cases (z 0) (fun i => z i.succ) = z := by
  funext i
  exact Fin.cases rfl (fun _ => rfl) i

theorem conjunction_de_morgan (k : Nat) (x : Assignment k) :
    conjunction k (fun i => !(x i)) = !(disjunction k x) := by
  induction k with
  | zero => rfl
  | succ k ih =>
    change (!(x 0) && conjunction k (fun i => !(x i.succ))) =
      !(x 0 || disjunction k (fun i => x i.succ))
    rw [ih]
    cases x 0 <;> cases disjunction k (fun i => x i.succ) <;> rfl

theorem conjunction_de_morgan_other (k : Nat) (x : Assignment k) :
    conjunction k x = !(disjunction k (fun i => !(x i))) := by
  simpa using conjunction_de_morgan k (fun i => !(x i))

def andOutputQubo (k : Nat) : Quadratic ((k+1)+orOutputAuxiliaryCount k) :=
  flipInputQubo (k+1) (orOutputAuxiliaryCount k) (fun _ => true) (orOutputQubo k)

theorem complement_or_and_relation (k : Nat) (r : Bool) (x : Assignment k) :
    ((!r) = disjunction k (fun i => !(x i))) ↔ r = conjunction k x := by
  have hd := conjunction_de_morgan_other k x
  constructor
  · intro h
    have he := congrArg Bool.not h
    simpa only [Bool.not_not,← hd] using he
  · intro h
    rw [h,hd]
    simp

theorem or_output_encodes_assignments (k : Nat) :
    Encodes (fun (z : Assignment (k+1)) (s : Assignment (orOutputAuxiliaryCount k)) =>
      (orOutputQubo k).eval (joinAssignment z s))
      (fun z => z 0 = disjunction k (fun i => z i.succ)) := by
  have h (z : Assignment (k+1)) (s : Assignment (orOutputAuxiliaryCount k)) :=
    or_output_qubo_eval k (z 0) (fun i => z i.succ) s
  have hc := optimal_signed_clause_unit_cost (k+1) (orOutputFlags k)
  let cost (z : Assignment (k+1)) := orOutputCost k (z 0) (fun i => z i.succ)
  have energy (z : Assignment (k+1)) (s : Assignment (orOutputAuxiliaryCount k)) :
      (orOutputQubo k).eval (joinAssignment z s) =
        (optimalSignedClauseQubo (k+1) (orOutputFlags k)).eval (joinAssignment z s) +
          (1-bit (z 0)) * (population k (fun i => z i.succ) : Int) := by
    simpa only [head_tail_assignment] using h z s
  have clause (z : Assignment (k+1)) :
      disjunction (k+1) (clauseLiteralAssignment (orOutputFlags k) z) =
        (!z 0 || disjunction k (fun i => z i.succ)) := by
    simpa only [head_tail_assignment] using or_output_clause_predicate k (z 0) (fun i => z i.succ)
  have bound (z : Assignment (k+1)) (s : Assignment (orOutputAuxiliaryCount k)) :
      cost z ≤ (orOutputQubo k).eval (joinAssignment z s) := by
    have h := hc.lower_bound z s
    rw [clause] at h
    rw [energy]
    exact Int.add_le_add_right h _
  refine ⟨fun z s => le_trans (or_output_cost_nonnegative k _ _) (bound z s), fun z => ?_⟩
  rw [← or_output_cost_zero_iff k (z 0) (fun i => z i.succ)]
  constructor
  · rintro ⟨s,zero⟩
    exact le_antisymm (zero ▸ bound z s) (or_output_cost_nonnegative k _ _)
  · intro zero
    obtain ⟨s,hs⟩ := hc.attained z
    refine ⟨s,?_⟩
    rw [energy,hs,clause]
    exact zero

theorem and_output_encodes_assignments (k : Nat) :
    Encodes (fun (z : Assignment (k+1)) (s : Assignment (orOutputAuxiliaryCount k)) =>
      (andOutputQubo k).eval (joinAssignment z s))
      (fun z => z 0 = conjunction k (fun i => z i.succ)) := by
  have h := flip_input_encodes (k+1) (orOutputAuxiliaryCount k) (fun _ => true)
    (orOutputQubo k) _ (or_output_encodes_assignments k)
  refine ⟨h.nonnegative, fun z => (h.zero_iff z).trans ?_⟩
  simpa only [clauseLiteralAssignment, Bool.xor_true] using
    complement_or_and_relation k (z 0) (fun i => z i.succ)

end
end CryptoQUBO
