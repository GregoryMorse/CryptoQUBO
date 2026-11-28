module
public import Std

/-! Reindexing and compiling the shared clause family preserve the sum of
its energies. The complemented witness attains each rotated clause's
unit cost simultaneously, so nonnegative weights preserve the exact
MaxSAT objective with a single shared auxiliary. -/

@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

abbrev Assignment (n : Nat) := Fin n → Bool

def bit (b : Bool) : Int := if b then 1 else 0

structure Quadratic (n : Nat) where
  constant : Int
  linear : Fin n → Int
  pair : Fin n → Fin n → Int

def Quadratic.eval {n : Nat} (q : Quadratic n) (x : Assignment n) : Int :=
  q.constant + (List.ofFn fun i => q.linear i * bit (x i)).sum +
    (List.ofFn fun i => (List.ofFn fun j =>
      if i.val < j.val then q.pair i j * bit (x i) * bit (x j) else 0).sum).sum

structure RealizesCost {X A : Type} (energy : X → A → Int) (cost : X → Int) : Prop where
  lower_bound : ∀ x a, cost x ≤ energy x a
  attained : ∀ x, ∃ a, energy x a = cost x

def quadZero (n : Nat) : Quadratic n := ⟨0, fun _ => 0, fun _ _ => 0⟩

def quadAdd {n : Nat} (a b : Quadratic n) : Quadratic n :=
  ⟨a.constant + b.constant, fun i => a.linear i + b.linear i,
    fun i j => a.pair i j + b.pair i j⟩

inductive QTerm (n : Nat) where
  | constant (value : Int)
  | linear (value : Int) (i : Fin n)
  | product (value : Int) (i j : Fin n)
deriving Repr

def quadConstant (n : Nat) (value : Int) : Quadratic n :=
  ⟨value, fun _ => 0, fun _ _ => 0⟩

def quadLinear {n : Nat} (value : Int) (i : Fin n) : Quadratic n :=
  ⟨0, fun j => if j = i then value else 0, fun _ _ => 0⟩

def quadPair {n : Nat} (value : Int) (i j : Fin n) : Quadratic n :=
  ⟨0, fun _ => 0, fun u v => if u = i ∧ v = j then value else 0⟩

def termEval {n : Nat} (x : Assignment n) : QTerm n → Int
  | .constant value => value
  | .linear value i => value * bit (x i)
  | .product value i j => value * bit (x i) * bit (x j)

def termCompile {n : Nat} : QTerm n → Quadratic n
  | .constant value => quadConstant n value
  | .linear value i => quadLinear value i
  | .product value i j =>
    if i = j then quadLinear value i
    else if i.val < j.val then quadPair value i j else quadPair value j i

def termsCompile {n : Nat} : List (QTerm n) → Quadratic n
  | [] => quadZero n
  | t :: ts => quadAdd (termCompile t) (termsCompile ts)

def termsEval {n : Nat} (ts : List (QTerm n)) (x : Assignment n) : Int :=
  (ts.map (termEval x)).sum

def sumFn (n : Nat) (f : Fin n → Int) : Int := (List.ofFn f).sum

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

theorem append_terms_eval {n : Nat} (ts us : List (QTerm n)) (x : Assignment n) : termsEval (ts ++ us) x = termsEval ts x + termsEval us x := by
  simp [termsEval,List.map_append,List.sum_append]

theorem flatmap_terms_eval {n : Nat} {C : Type} (terms : C → List (QTerm n)) (cs : List C) (x : Assignment n) : termsEval (cs.flatMap terms) x = (cs.map (fun c => termsEval (terms c) x)).sum := by
  induction cs with
  | nil => simp [termsEval]
  | cons c cs ih =>
    simp only [List.flatMap_cons,List.map_cons,List.sum_cons]
    rw [append_terms_eval,ih]

-- Keep the matcher name from the separate complement module.
abbrev complementTerm.match_1.{u_1} {n : Nat}
    (motive : QTerm n → Sort u_1) (term : QTerm n)
    (constant : (v : Int) → motive (.constant v))
    (linear : (v : Int) → (i : Fin n) → motive (.linear v i))
    (product : (v : Int) → (i j : Fin n) → motive (.product v i j)) : motive term :=
  QTerm.casesOn term (fun v => constant v) (fun v i => linear v i) (fun v i j => product v i j)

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

theorem complement_term_eval {n : Nat} (flip : Fin n → Bool) (t : QTerm n) (x : Assignment n) : termsEval (complementTerm flip t) x = termEval (fun i => Bool.xor (x i) (flip i)) t := by
  cases t with
  | constant v => simp [complementTerm, complementTerm.match_1,termsEval,termEval]
  | linear v i =>
    cases hf : flip i <;> cases hx : x i <;>
      simp [complementTerm, complementTerm.match_1,termsEval,termEval,hf,hx,bit,Int.add_right_neg]
  | product v i j =>
    cases hi : flip i <;> cases hj : flip j <;>
      cases hx : x i <;> cases hy : x j <;>
      simp [complementTerm, complementTerm.match_1,termsEval,termEval,hi,hj,hx,hy,bit] <;> omega

theorem complement_terms_eval {n : Nat} (flip : Fin n → Bool) (ts : List (QTerm n)) (x : Assignment n) : termsEval (complementTerms flip ts) x = termsEval ts (fun i => Bool.xor (x i) (flip i)) := by
  unfold complementTerms
  rw [flatmap_terms_eval]
  simp only [complement_term_eval]
  rfl

-- Use the transport module's separate matcher.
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

set_option bootstrap.genMatcherCode false in
def scaleTerm {n : Nat} (weight : Int) : QTerm n → QTerm n
  | .constant v => .constant (weight * v)
  | .linear v i => .linear (weight * v) i
  | .product v i j => .product (weight * v) i j

def scaleTerms {n : Nat} (weight : Int) (ts : List (QTerm n)) : List (QTerm n) :=
  ts.map (scaleTerm weight)

theorem scale_term_eval {n : Nat} (weight : Int) (t : QTerm n) (x : Assignment n) :
    termEval x (scaleTerm weight t) = weight * termEval x t := by
  cases t <;> simp [scaleTerm,termEval,Int.mul_assoc]

theorem scale_terms_eval {n : Nat} (weight : Int) (ts : List (QTerm n))
    (x : Assignment n) :
    termsEval (scaleTerms weight ts) x = weight * termsEval ts x := by
  induction ts with
  | nil => simp [scaleTerms,termsEval]
  | cons t ts ih =>
    simp only [scaleTerms,termsEval,List.map_cons,List.sum_cons] at *
    rw [scale_term_eval,ih,Int.mul_add]

def ternaryAuxiliaryAssignment (a b c s : Bool) : Assignment 4 :=
  fun i => if i.val = 0 then a else if i.val = 1 then b else if i.val = 2 then c else s

def ternaryFlipCoordinates (fa fb fs : Bool) : Fin 4 → Bool :=
  fun i => if i.val = 0 then fa else if i.val = 1 then fb else if i.val = 2 then false else fs

theorem ternary_complement_assignment (fa fb fs a b c s : Bool) :
    (fun i => Bool.xor (ternaryAuxiliaryAssignment a b c s i) (ternaryFlipCoordinates fa fb fs i)) =
      ternaryAuxiliaryAssignment (Bool.xor a fa) (Bool.xor b fb) c (Bool.xor s fs) := by
  funext i
  have hi : i.val = 0 ∨ i.val = 1 ∨ i.val = 2 ∨ i.val = 3 := by omega
  rcases hi with h | h | h | h <;>
    simp [ternaryAuxiliaryAssignment,ternaryFlipCoordinates,h]

theorem xor_complement_involution (x flag : Bool) :
    Bool.xor (Bool.xor x flag) flag = x := by
  cases x <;> cases flag <;> decide

def olderSharedClause01Predicate (a b c : Bool) : Bool := ((a || b) || c)

def olderSharedClause01Terms : List (QTerm 4) :=
  [QTerm.linear (-1) 1, QTerm.linear (-1) 2, QTerm.product 1 1 2,
   QTerm.product (-1) 0 3, QTerm.product 1 1 3, QTerm.product 1 2 3,
   QTerm.constant 1]

def olderSharedClause02Predicate (a b c : Bool) : Bool := ((a || b) || (!c))

def olderSharedClause02Terms : List (QTerm 4) :=
  [QTerm.linear 1 2, QTerm.product (-1) 1 2, QTerm.product (-1) 0 3,
   QTerm.product 1 1 3, QTerm.product (-1) 2 3, QTerm.linear 1 3]

def olderSharedClause03Predicate (a b c : Bool) : Bool := ((a || (!b)) || c)

def olderSharedClause03Terms : List (QTerm 4) :=
  [QTerm.linear 1 1, QTerm.product (-1) 0 1, QTerm.product 1 0 2,
   QTerm.product (-1) 1 2, QTerm.product (-1) 0 3, QTerm.product 1 1 3,
   QTerm.product (-1) 2 3, QTerm.linear 1 3]

def olderSharedClause04Predicate (a b c : Bool) : Bool := (((!a) || b) || c)

def olderSharedClause04Terms : List (QTerm 4) :=
  [QTerm.linear 1 0, QTerm.product (-1) 0 1, QTerm.product (-1) 0 3,
   QTerm.product 1 1 3, QTerm.product (-1) 2 3, QTerm.linear 1 3]

def olderSharedClause05Predicate (a b c : Bool) : Bool := ((a || (!b)) || (!c))

def olderSharedClause05Terms : List (QTerm 4) :=
  [QTerm.linear 1 0, QTerm.product (-1) 0 1, QTerm.product (-1) 0 2,
   QTerm.product 1 1 2, QTerm.product (-1) 0 3, QTerm.product 1 1 3,
   QTerm.product 1 2 3]

def olderSharedClause06Predicate (a b c : Bool) : Bool := (((!a) || b) || (!c))

def olderSharedClause06Terms : List (QTerm 4) :=
  [QTerm.linear 1 0, QTerm.product (-1) 0 1, QTerm.product (-1) 0 3,
   QTerm.product 1 1 3, QTerm.product 1 2 3]

def olderSharedClause07Predicate (a b c : Bool) : Bool := (((!a) || (!b)) || c)

def olderSharedClause07Terms : List (QTerm 4) :=
  [QTerm.linear 1 0, QTerm.product (-1) 0 2, QTerm.product (-1) 0 3,
   QTerm.product 1 1 3, QTerm.product 1 2 3]

def olderSharedClause08Predicate (a b c : Bool) : Bool := (((!a) || (!b)) || (!c))

def olderSharedClause08Terms : List (QTerm 4) :=
  [QTerm.product 1 0 2, QTerm.product (-1) 0 3, QTerm.product 1 1 3,
   QTerm.product (-1) 2 3, QTerm.linear 1 3]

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

def olderSharedSelectedQubo (tag : Fin 8) : Quadratic 4 :=
  termsCompile (olderSharedSelectedTerms tag)

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 8000 in
theorem older_shared_selected_cost (tag : Fin 8) (a b c s : Bool) :
    (if olderSharedSelectedPredicate tag a b c then 0 else 1) ≤
        (olderSharedSelectedQubo tag).eval (ternaryAuxiliaryAssignment a b c s) ∧
    (olderSharedSelectedQubo tag).eval (ternaryAuxiliaryAssignment a b c (a && !b)) =
      (if olderSharedSelectedPredicate tag a b c then 0 else 1) := by
  have h : ∀ tag : Fin 8, ∀ a b c s : Bool,
    (if olderSharedSelectedPredicate tag a b c then 0 else 1) ≤
        (olderSharedSelectedQubo tag).eval (ternaryAuxiliaryAssignment a b c s) ∧
    (olderSharedSelectedQubo tag).eval (ternaryAuxiliaryAssignment a b c (a && !b)) =
      (if olderSharedSelectedPredicate tag a b c then 0 else 1) := by decide
  exact h tag a b c s

def sharedWeightedEnergy {X A C : Type} (weight : C → Int)
    (energy : X → C → A → Int) (clauses : List C) (x : X) (a : A) : Int :=
  (clauses.map (fun c => weight c * energy x c a)).sum

def sharedWeightedCost {X C : Type} (weight : C → Int)
    (cost : X → C → Int) (clauses : List C) (x : X) : Int :=
  (clauses.map (fun c => weight c * cost x c)).sum

theorem shared_weighted_realizes_cost {X A C : Type}
    (weight : C → Int) (energy : X → C → A → Int)
    (cost : X → C → Int) (witness : X → A) (clauses : List C)
    (hw : ∀ c ∈ clauses, 0 ≤ weight c)
    (hl : ∀ c ∈ clauses, ∀ x a, cost x c ≤ energy x c a)
    (ha : ∀ c ∈ clauses, ∀ x, energy x c (witness x) = cost x c) :
    RealizesCost (sharedWeightedEnergy weight energy clauses)
      (sharedWeightedCost weight cost clauses) := by
  refine ⟨?_,?_⟩
  · intro x a
    induction clauses with
    | nil => simp [sharedWeightedEnergy,sharedWeightedCost]
    | cons c cs ih =>
      have hwc := hw c (by simp)
      have hlc := hl c (by simp) x a
      have hc := Int.mul_le_mul_of_nonneg_left hlc hwc
      have ht := ih
        (fun d hd => hw d (by simp [hd]))
        (fun d hd => hl d (by simp [hd]))
        (fun d hd => ha d (by simp [hd]))
      simp only [sharedWeightedEnergy,sharedWeightedCost,List.map_cons,List.sum_cons] at *
      omega
  · intro x
    refine ⟨witness x,?_⟩
    unfold sharedWeightedEnergy sharedWeightedCost
    congr 1
    apply List.map_congr_left
    intro c hc
    rw [ha c hc x]

structure SharedTernaryClause (n : Nat) where
  tag : Fin 8
  third : Fin n
  weight : Int

def extendSharedAssignment {n : Nat} (x : Assignment n) (s : Bool) : Assignment (n+1) :=
  fun i => if h : i.val < n then x ⟨i.val,h⟩ else s

def sharedClauseIndex {n : Nat} (a b c : Fin n) : Fin 4 → Fin (n+1) :=
  fun i => if i.val = 0 then a.castSucc else if i.val = 1 then b.castSucc
    else if i.val = 2 then c.castSucc else Fin.last n

theorem shared_clause_assignment {n : Nat} (a b c : Fin n)
    (x : Assignment n) (s : Bool) :
    (fun i => extendSharedAssignment x s (sharedClauseIndex a b c i)) =
      ternaryAuxiliaryAssignment (x a) (x b) (x c) s := by
  funext i
  have hi : i.val = 0 ∨ i.val = 1 ∨ i.val = 2 ∨ i.val = 3 := by omega
  rcases hi with h | h | h | h <;>
    simp [sharedClauseIndex,extendSharedAssignment,ternaryAuxiliaryAssignment,h]

def olderSparsityOrbitTerms (tag : Fin 8) (fa fb fs : Bool) : List (QTerm 4) :=
  complementTerms (ternaryFlipCoordinates fa fb fs) (olderSharedSelectedTerms tag)

def olderSparsityOrbitQubo (tag : Fin 8) (fa fb fs : Bool) : Quadratic 4 :=
  termsCompile (olderSparsityOrbitTerms tag fa fb fs)

def olderSparsityOrbitWitness (fa fb fs a b : Bool) : Bool :=
  Bool.xor ((Bool.xor a fa) && !(Bool.xor b fb)) fs

def olderSparsityOrbitPredicate (tag : Fin 8) (fa fb a b c : Bool) : Bool :=
  olderSharedSelectedPredicate tag (Bool.xor a fa) (Bool.xor b fb) c

theorem older_sparsity_orbit_eval (tag : Fin 8) (fa fb fs a b c s : Bool) :
    (olderSparsityOrbitQubo tag fa fb fs).eval (ternaryAuxiliaryAssignment a b c s) =
      (olderSharedSelectedQubo tag).eval
        (ternaryAuxiliaryAssignment (Bool.xor a fa) (Bool.xor b fb) c (Bool.xor s fs)) := by
  simp only [olderSparsityOrbitQubo, olderSparsityOrbitTerms, termsCompile_correct,
    complement_terms_eval, ternary_complement_assignment, olderSharedSelectedQubo]

theorem older_sparsity_orbit_cost (tag : Fin 8) (fa fb fs a b c s : Bool) :
    (if olderSparsityOrbitPredicate tag fa fb a b c then 0 else 1) ≤
      (olderSparsityOrbitQubo tag fa fb fs).eval (ternaryAuxiliaryAssignment a b c s) ∧
    (olderSparsityOrbitQubo tag fa fb fs).eval
      (ternaryAuxiliaryAssignment a b c (olderSparsityOrbitWitness fa fb fs a b)) =
        (if olderSparsityOrbitPredicate tag fa fb a b c then 0 else 1) := by
  constructor
  · rw [older_sparsity_orbit_eval]
    exact (older_shared_selected_cost tag (Bool.xor a fa) (Bool.xor b fb) c (Bool.xor s fs)).1
  · rw [older_sparsity_orbit_eval]
    simp only [olderSparsityOrbitWitness, xor_complement_involution]
    exact (older_shared_selected_cost tag (Bool.xor a fa) (Bool.xor b fb) c false).2

def olderSparsityFamilyTerms {n : Nat} (fa fb fs : Bool) (a b : Fin n)
    (cs : List (SharedTernaryClause n)) : List (QTerm (n+1)) :=
  cs.flatMap (fun c => scaleTerms c.weight (reindexTerms (sharedClauseIndex a b c.third)
    (olderSparsityOrbitTerms c.tag fa fb fs)))

theorem older_sparsity_family_eval {n : Nat} (fa fb fs : Bool) (a b : Fin n)
    (cs : List (SharedTernaryClause n)) (x : Assignment n) (s : Bool) :
    (termsCompile (olderSparsityFamilyTerms fa fb fs a b cs)).eval (extendSharedAssignment x s) =
      sharedWeightedEnergy SharedTernaryClause.weight
        (fun x c s => (olderSparsityOrbitQubo c.tag fa fb fs).eval
          (ternaryAuxiliaryAssignment (x a) (x b) (x c.third) s)) cs x s := by
  simp only [olderSparsityFamilyTerms, termsCompile_correct, flatmap_terms_eval,
    scale_terms_eval, reindex_terms_eval, shared_clause_assignment,
    olderSparsityOrbitQubo, sharedWeightedEnergy]

set_option maxHeartbeats 1000000 in
theorem older_sparsity_shared_weighted_maxsat {n : Nat} (fa fb fs : Bool) (a b : Fin n)
    (cs : List (SharedTernaryClause n)) (hw : ∀ c ∈ cs, 0 ≤ c.weight) :
    RealizesCost
      (fun x s => (termsCompile (olderSparsityFamilyTerms fa fb fs a b cs)).eval
        (extendSharedAssignment x s))
      (sharedWeightedCost SharedTernaryClause.weight
        (fun x c => if olderSparsityOrbitPredicate c.tag fa fb (x a) (x b) (x c.third)
          then 0 else 1) cs) := by
  have h := @shared_weighted_realizes_cost (Assignment n) Bool (SharedTernaryClause n) SharedTernaryClause.weight
    (fun x c s => (olderSparsityOrbitQubo c.tag fa fb fs).eval
      (ternaryAuxiliaryAssignment (x a) (x b) (x c.third) s))
    (fun x c => if olderSparsityOrbitPredicate c.tag fa fb (x a) (x b) (x c.third) then 0 else 1)
    (fun x => olderSparsityOrbitWitness fa fb fs (x a) (x b)) cs hw
    (fun c _ x s => (older_sparsity_orbit_cost c.tag fa fb fs (x a) (x b) (x c.third) s).1)
    (fun c _ x => (older_sparsity_orbit_cost c.tag fa fb fs (x a) (x b) (x c.third) false).2)
  constructor
  · intro x s
    rw [older_sparsity_family_eval]
    exact h.lower_bound x s
  · intro x
    obtain ⟨s, hs⟩ := h.attained x
    exact ⟨s, by rw [older_sparsity_family_eval]; exact hs⟩

end CryptoQUBO
