module
public import Mathlib.Data.Finset.Image
public import Mathlib.Data.Finset.Range
public import Mathlib.Data.Fintype.Fin
public import Mathlib.Data.List.FinRange
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring

/-! The sets returned by the covering construction select a zero-energy
witness exactly on satisfying inputs for any orientation of the literals.
The coefficient lists, signed QUBO and source selector are fixed. -/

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
def weightedSum (m : Nat) (w : Fin m → Int) (s : Assignment m) : Int :=
  sumFn m (fun i => w i * bit (s i))
def coveringSourceBits (m j : Nat) : Assignment m := fun i => Nat.testBit j i.val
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
def olderCoveringSourceQubo (n : Nat) : Quadratic (n+(olderCoveringSourceWeights n).length) :=
  olderKSatQubo n (olderCoveringSourceWeights n).length
    (fun i => ((olderCoveringSourceWeights n).get i : Int))
    (olderCoveringSourceAux n (olderCoveringSourceWeights n))
    ((olderCoveringSourceB n).getD 2 0)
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
theorem covering_sum_eval (m : Nat) (w : Fin m → Int) (s : Assignment m) :
    sumFn m (fun i => w i * bit (s i)) = weightedSum m w s := rfl
theorem covering_source_qubo_diagnostic (n j : Nat) (x : Assignment n) :
    (olderCoveringSourceQubo n).eval
        (joinAssignment x (coveringSourceBits (olderCoveringSourceWeights n).length j)) =
      -olderCoveringSourceDiagnostic n (population n x) j := by
  rw [olderCoveringSourceQubo,older_k_sat_qubo_population]
  simp only [olderKSatPopulationEnergy,olderCoveringSourceDiagnostic,List.getD_cons_zero,
    List.getD_cons_succ,olderCoveringSourceB,Int.neg_neg,covering_sum_eval]
  rw [Int.add_mul]
  simp [Int.mul_comm]
  omega

private theorem covering_source_diagnostic_at_zero (n : Nat) :
    olderCoveringSourceDiagnostic n 0 0 = -((n : Int) * ((n : Int) - 1) / 2) := by
  have zero_pairs {m : Nat} (pairs : List (Fin m × Fin m)) (coeffs : List Int) :
      termsEval (List.zipWith (fun ij c => QTerm.product c ij.1 ij.2) pairs coeffs)
        (fun _ => false) = 0 := by
    induction pairs generalizing coeffs with
    | nil => simp [termsEval]
    | cons pair pairs ih =>
      cases coeffs <;> simp_all [termsEval, termEval, bit]
  have zero_linears (m : Nat) (coeffs : List Int) :
      termsEval (olderCoveringSourceLinearTerms m coeffs) (fun _ => false) = 0 := by
    simp [olderCoveringSourceLinearTerms, termsEval, List.map_ofFn, Function.comp_def,
      termEval, bit]
  have bits_zero (m : Nat) : coveringSourceBits m 0 = (fun _ => false) := by
    funext k
    simp [coveringSourceBits]
  simp [olderCoveringSourceDiagnostic, olderCoveringSourceB, bits_zero, olderCoveringSourceAux,
    termsEval_append, zero_linears, olderCoveringSourcePairTerms, zero_pairs]

theorem older_covering_source_chosen_zero_iff (n : Nat) (hn : 3 ≤ n)
    (choose : Fin n → Nat) (hc : OlderCoveringSourceSelector n choose) (x : Assignment n) :
    (olderCoveringSourceQubo n).eval
      (joinAssignment x (olderCoveringSourceAssignment n choose (population n x))) = 0 ↔
      disjunction n x = true := by
  constructor
  · intro zero
    apply (population_positive_iff n x).mp
    by_contra! nonpositive
    have population_zero : population n x = 0 := by omega
    have aux_zero : olderCoveringSourceAssignment n choose (population n x) =
        coveringSourceBits (olderCoveringSourceWeights n).length 0 := by
      rw [population_zero]
      funext k
      have absent : 0 ∉ olderCoveringSourceSet n choose k := by
        simp [olderCoveringSourceSet, Finset.mem_image]
      simp [olderCoveringSourceAssignment, absent, coveringSourceBits]
    rw [aux_zero, covering_source_qubo_diagnostic, population_zero,
      covering_source_diagnostic_at_zero] at zero
    have product_ge_two : (2 : Int) ≤ (n : Int) * ((n : Int) - 1) := by
      have n_ge_three : (3 : Int) ≤ n := by exact_mod_cast hn
      nlinarith [mul_nonneg (show (0 : Int) ≤ n - 3 by omega)
        (show (0 : Int) ≤ n - 1 by omega)]
    omega
  · intro hx
    have pos := (population_positive_iff n x).mpr hx
    have bound := population_bound n x
    let i : Fin n := ⟨population n x-1, by omega⟩
    have hi : i.val+1 = population n x := by dsimp [i]; omega
    have hz := (hc i).2
    rw [hi] at hz
    have mask : olderCoveringSourceAssignment n choose (population n x) =
        coveringSourceBits (olderCoveringSourceWeights n).length (choose i) := by
      rw [← hi,older_covering_source_assignment_at]
    rw [mask,covering_source_qubo_diagnostic,hz,Int.neg_zero]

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

/-- For any permitted selector, the selected auxiliary assignment has zero
energy exactly when the signed disjunction holds. -/
theorem older_covering_source_signed_chosen_zero
    (n : Nat) (hn : 3 ≤ n) (flags : Assignment n) :
    ∀ choose : Fin n → Nat, OlderCoveringSourceSelector n choose → ∀ x : Assignment n,
      (flipInputQubo n (olderCoveringSourceWeights n).length flags
        (olderCoveringSourceQubo n)).eval
        (joinAssignment x (olderCoveringSourceAssignment n choose
          (population n (clauseLiteralAssignment flags x)))) = 0 ↔
      disjunction n (clauseLiteralAssignment flags x) = true := by
  intro choose hc x
  rw [flip_input_qubo_eval]
  exact older_covering_source_chosen_zero_iff n hn choose hc _

end CryptoQUBO
