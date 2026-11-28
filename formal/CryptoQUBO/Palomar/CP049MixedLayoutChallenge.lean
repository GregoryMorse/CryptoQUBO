module
public import Std

@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO

def hashTotalWidth : (n : Nat) → (Fin n → Nat) → Nat
  | 0, _ => 0
  | n+1, w => w 0 + hashTotalWidth n (fun i => w i.succ)

def bit (b : Bool) : Int := if b then 1 else 0

abbrev Assignment (n : Nat) := Fin n → Bool

structure Quadratic (n : Nat) where
  constant : Int
  linear : Fin n → Int
  pair : Fin n → Fin n → Int

def Quadratic.eval {n : Nat} (q : Quadratic n) (x : Assignment n) : Int :=
  q.constant + (List.ofFn fun i => q.linear i * bit (x i)).sum +
    (List.ofFn fun i => (List.ofFn fun j =>
      if i.val < j.val then q.pair i j * bit (x i) * bit (x j) else 0).sum).sum

theorem bit_idempotent (b : Bool) : bit b * bit b = bit b := by cases b <;> decide

def natBit (b : Bool) : Nat := if b then 1 else 0

def binaryValue : (width : Nat) → Assignment width → Nat
  | 0, _ => 0
  | width + 1, x => natBit (x 0) + 2 * binaryValue width (fun i => x i.succ)

theorem power_two_monotone (a b : Nat) (h : a ≤ b) : 2 ^ a ≤ 2 ^ b := by
  induction b with
  | zero =>
    have ha : a = 0 := by omega
    subst a
    decide
  | succ b ih =>
    by_cases he : a = b + 1
    · subst a; exact Nat.le_refl _
    · have hab : a ≤ b := by omega
      have hp := ih hab
      simp only [Nat.pow_succ]
      omega

def sumFn (n : Nat) (f : Fin n → Int) : Int := (List.ofFn f).sum

theorem sumFn_zero (n : Nat) : sumFn n (fun _ => 0) = 0 := by
  induction n with
  | zero => rfl
  | succ n ih => simp [sumFn, List.ofFn_succ, sumFn] at ih ⊢; exact ih

theorem sumFn_add (n : Nat) (f g : Fin n → Int) :
    sumFn n (fun i => f i + g i) = sumFn n f + sumFn n g := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [sumFn, List.ofFn_succ, List.sum_cons]
    have ht := ih (fun i => f i.succ) (fun i => g i.succ)
    unfold sumFn at ht
    rw [ht]
    omega

theorem sumFn_single (n : Nat) (i : Fin n) (value : Int) :
    sumFn n (fun j => if j = i then value else 0) = value := by
  induction n with
  | zero => exact Fin.elim0 i
  | succ n ih =>
    refine Fin.cases ?_ ?_ i
    · simp [sumFn, List.ofFn_succ, Fin.succ_ne_zero]
      have hz := sumFn_zero n
      unfold sumFn at hz
      omega
    · intro j
      have hz : (0 : Fin (n + 1)) ≠ j.succ := fun h => Fin.succ_ne_zero j h.symm
      simp only [sumFn, List.ofFn_succ, List.sum_cons, hz,
        Fin.succ_inj, ↓reduceIte, Int.zero_add]
      exact ih j

def quadZero (n : Nat) : Quadratic n := ⟨0, fun _ => 0, fun _ _ => 0⟩

def quadAdd {n : Nat} (a b : Quadratic n) : Quadratic n :=
  ⟨a.constant + b.constant, fun i => a.linear i + b.linear i,
    fun i j => a.pair i j + b.pair i j⟩

theorem quadZero_eval (n : Nat) (x : Assignment n) : (quadZero n).eval x = 0 := by
  change 0 + sumFn n (fun i => 0 * bit (x i)) +
    sumFn n (fun i => sumFn n (fun j =>
      if i.val < j.val then 0 * bit (x i) * bit (x j) else 0)) = 0
  simp [sumFn_zero]

theorem quadAdd_eval {n : Nat} (a b : Quadratic n) (x : Assignment n) :
    (quadAdd a b).eval x = a.eval x + b.eval x := by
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

def quadConstant (n : Nat) (value : Int) : Quadratic n :=
  ⟨value, fun _ => 0, fun _ _ => 0⟩

theorem quadConstant_eval (n : Nat) (value : Int) (x : Assignment n) :
    (quadConstant n value).eval x = value := by
  change value + sumFn n (fun i => 0 * bit (x i)) +
    sumFn n (fun i => sumFn n (fun j =>
      if i.val < j.val then 0 * bit (x i) * bit (x j) else 0)) = value
  simp [sumFn_zero]

def quadLinear {n : Nat} (value : Int) (i : Fin n) : Quadratic n :=
  ⟨0, fun j => if j = i then value else 0, fun _ _ => 0⟩

theorem quadLinear_eval {n : Nat} (value : Int) (i : Fin n) (x : Assignment n) :
    (quadLinear value i).eval x = value * bit (x i) := by
  have hl : (fun j => (if j = i then value else 0) * bit (x j)) =
      (fun j => if j = i then value * bit (x i) else 0) := by
    funext j
    by_cases h : j = i <;> simp [h]
  change 0 + sumFn n (fun j => (if j = i then value else 0) * bit (x j)) +
    sumFn n (fun u => sumFn n (fun v =>
      if u.val < v.val then 0 * bit (x u) * bit (x v) else 0)) = _
  rw [hl, sumFn_single]
  simp [sumFn_zero]

def quadPair {n : Nat} (value : Int) (i j : Fin n) : Quadratic n :=
  ⟨0, fun _ => 0, fun u v => if u = i ∧ v = j then value else 0⟩

theorem quadPair_eval {n : Nat} (value : Int) (i j : Fin n)
    (hij : i.val < j.val) (x : Assignment n) :
    (quadPair value i j).eval x = value * bit (x i) * bit (x j) := by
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

inductive QTerm (n : Nat) where
  | constant (value : Int)
  | linear (value : Int) (i : Fin n)
  | product (value : Int) (i j : Fin n)
deriving Repr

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

theorem termCompile_correct {n : Nat} (t : QTerm n) (x : Assignment n) :
    (termCompile t).eval x = termEval x t := by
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

def termsEval {n : Nat} (ts : List (QTerm n)) (x : Assignment n) : Int :=
  (ts.map (termEval x)).sum

def termsCompile {n : Nat} : List (QTerm n) → Quadratic n
  | [] => quadZero n
  | t :: ts => quadAdd (termCompile t) (termsCompile ts)

theorem termsCompile_correct {n : Nat} (ts : List (QTerm n)) (x : Assignment n) :
    (termsCompile ts).eval x = termsEval ts x := by
  induction ts with
  | nil => simp [termsCompile, termsEval, quadZero_eval]
  | cons t ts ih =>
    simp [termsCompile, termsEval, quadAdd_eval, termCompile_correct, ih]

inductive LTerm (n : Nat) where
  | constant (value : Int)
  | linear (value : Int) (i : Fin n)
deriving Repr

abbrev Affine (n : Nat) := List (LTerm n)

def linearTermEval {n : Nat} (x : Assignment n) : LTerm n → Int
  | .constant value => value
  | .linear value i => value * bit (x i)

def affineEval {n : Nat} (a : Affine n) (x : Assignment n) : Int :=
  (a.map (linearTermEval x)).sum

theorem affineEval_append {n : Nat} (a b : Affine n) (x : Assignment n) :
    affineEval (a ++ b) x = affineEval a x + affineEval b x := by
  simp [affineEval, List.sum_append]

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
  induction a with
  | nil => simp [affineScale, affineEval]
  | cons t ts ih =>
    change linearTermEval x (linearTermScale scale t) +
      affineEval (affineScale scale ts) x =
      scale * (linearTermEval x t + affineEval ts x)
    rw [linearTermScale_eval, ih, Int.mul_add]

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

theorem termsEval_append {n : Nat} (a b : List (QTerm n)) (x : Assignment n) :
    termsEval (a ++ b) x = termsEval a x + termsEval b x := by
  simp [termsEval, List.sum_append]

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

def affineProductQubo {n : Nat} (a b : Affine n) : Quadratic n :=
  termsCompile (affineProduct a b)

theorem affineProductQubo_correct {n : Nat} (a b : Affine n) (x : Assignment n) :
    (affineProductQubo a b).eval x = affineEval a x * affineEval b x := by
  rw [affineProductQubo, termsCompile_correct, affineProduct_eval]

def hashMixedCarryEnergy : (n : Nat) → (Fin n → Nat) → (Fin n → Nat) →
    (Fin n → Nat) → Nat → (Fin n → Nat) → Int
  | 0, _, _, _, _, _ => 0
  | n+1, q, a, out, cin, carry =>
      (((a 0 + cin : Nat) : Int) - ((out 0 + q 0 * carry 0 : Nat) : Int))^2 +
      hashMixedCarryEnergy n (fun i => q i.succ) (fun i => a i.succ)
        (fun i => out i.succ) (carry 0) (fun i => carry i.succ)

def hashAdditionColumnSum : (m : Nat) → (Fin m → Nat) → Nat
  | 0, _ => 0
  | m+1, a => a 0 + hashAdditionColumnSum m (fun i => a i.succ)

theorem natBit_cast (b : Bool) : (natBit b : Int) = bit b := by
  cases b <;> rfl

theorem affineEval_cons {n : Nat} (t : LTerm n) (ts : Affine n) (x : Assignment n) :
    affineEval (t :: ts) x = linearTermEval x t + affineEval ts x := rfl

-- Keep the canonical shared matcher used by the two affine constructors.
def populationAffine {total : Nat} : (arity : Nat) → (Fin arity → Fin total) → Affine total
  | 0, _ => []
  | arity + 1, embed => .linear 1 (embed 0) ::
      populationAffine arity (fun i => embed i.succ)

def binaryAffine {total : Nat} : (width : Nat) → (Fin width → Fin total) → Affine total
  | 0, _ => []
  | width + 1, embed => .linear 1 (embed 0) ::
      affineScale 2 (binaryAffine width (fun i => embed i.succ))

theorem binaryAffine_correct {total : Nat} (width : Nat) (embed : Fin width → Fin total)
    (x : Assignment total) :
    affineEval (binaryAffine width embed) x =
      (binaryValue width (fun i => x (embed i)) : Int) := by
  induction width with
  | zero => rfl
  | succ width ih =>
    simp only [binaryAffine, affineEval_cons, linearTermEval, Int.one_mul, affineScale_eval]
    change bit (x (embed 0)) + 2 * affineEval (binaryAffine width (fun i => embed i.succ)) x =
      (natBit (x (embed 0)) : Int) + 2 * (binaryValue width (fun i => x (embed i.succ)) : Int)
    rw [ih, natBit_cast]

def inputIndex (arity aux : Nat) (i : Fin arity) : Fin (arity + aux) :=
  ⟨i.val, by omega⟩

def auxIndex (arity aux : Nat) (i : Fin aux) : Fin (arity + aux) :=
  ⟨arity + i.val, by omega⟩

def joinAssignment {arity aux : Nat} (x : Assignment arity) (s : Assignment aux) :
    Assignment (arity + aux) := fun i =>
  if h : i.val < arity then x ⟨i.val, h⟩ else
    s ⟨i.val - arity, by have hi := i.isLt; omega⟩

theorem joinAssignment_input {arity aux : Nat} (x : Assignment arity) (s : Assignment aux)
    (i : Fin arity) : joinAssignment x s (inputIndex arity aux i) = x i := by
  simp [joinAssignment, inputIndex, i.isLt]

theorem joinAssignment_aux {arity aux : Nat} (x : Assignment arity) (s : Assignment aux)
    (i : Fin aux) : joinAssignment x s (auxIndex arity aux i) = s i := by
  have h : ¬ arity + i.val < arity := by omega
  simp [joinAssignment, auxIndex, h]

def coefficientZeroAssignment (n : Nat) : Assignment n := fun _ => false

def coefficientOneAssignment {n : Nat} (i : Fin n) : Assignment n :=
  fun k => decide (k=i)

theorem quadratic_coefficient_zero_eval {n : Nat} (q : Quadratic n) :
    q.eval (coefficientZeroAssignment n)=q.constant := by
  change q.constant+sumFn n (fun i => q.linear i*bit false)+
    sumFn n (fun i => sumFn n (fun j =>
      if i.val<j.val then q.pair i j*bit false*bit false else 0))=q.constant
  simp [bit,sumFn_zero]

theorem quadratic_coefficient_one_eval {n : Nat} (q : Quadratic n) (i : Fin n) :
    q.eval (coefficientOneAssignment i)=q.constant+q.linear i := by
  have hl (k : Fin n) : q.linear k*bit (coefficientOneAssignment i k)=
      if k=i then q.linear i else 0 := by
    by_cases hk : k=i <;> simp [coefficientOneAssignment,bit,hk]
  have hp (k l : Fin n) :
      (if k.val<l.val then
        q.pair k l*bit (coefficientOneAssignment i k)*bit (coefficientOneAssignment i l)
        else 0)=0 := by
    by_cases hk : k=i <;> by_cases hl : l=i <;>
      simp_all [coefficientOneAssignment,bit]
  change q.constant+sumFn n (fun k => q.linear k*bit (coefficientOneAssignment i k))+
    sumFn n (fun k => sumFn n (fun l => if k.val<l.val then
      q.pair k l*bit (coefficientOneAssignment i k)*bit (coefficientOneAssignment i l)
      else 0))=_
  simp only [hl,hp,sumFn_single,sumFn_zero,Int.add_zero]

def compiledAffineSquares {n : Nat} : List (Affine n) → Quadratic n
  | [] => quadZero n
  | a::as => quadAdd (affineProductQubo a a) (compiledAffineSquares as)

def hashOperandAffines {N w : Nat} : (m : Nat) → (Fin m → Fin w → Fin N) → Affine N
  | 0, _ => []
  | m+1, a => binaryAffine w (a 0) ++ hashOperandAffines m (fun j => a j.succ)

theorem hash_operand_affines_eval {N w : Nat} (m : Nat)
    (a : Fin m → Fin w → Fin N) (x : Assignment N) :
    affineEval (hashOperandAffines m a) x =
      (hashAdditionColumnSum m (fun j => binaryValue w (fun d => x (a j d))) : Int) := by
  induction m with
  | zero => rfl
  | succ m ih =>
    simp only [hashOperandAffines, affineEval_append, binaryAffine_correct,
      hashAdditionColumnSum, Int.natCast_add, ih]

def hashMixedBinaryRows {N : Nat} (m k : Nat) :
    (n : Nat) → (w : Fin n → Nat) →
    (Fin m → (i : Fin n) → Fin (w i) → Fin N) →
    ((i : Fin n) → Fin (w i) → Fin N) →
    (Fin n → Fin k → Fin N) → Affine N → List (Affine N)
  | 0, _, _, _, _, _ => []
  | n+1, w, a, out, carry, cin =>
      (hashOperandAffines m (fun j => a j 0) ++
        affineScale (-1) (binaryAffine (w 0) (out 0)) ++ cin ++
        affineScale (-((2 : Int)^(w 0))) (binaryAffine k (carry 0))) ::
      hashMixedBinaryRows m k n (fun i => w i.succ) (fun j i => a j i.succ)
        (fun i => out i.succ) (fun i => carry i.succ) (binaryAffine k (carry 0))

def hashMixedBinaryQubo {N : Nat} (m n k : Nat) (w : Fin n → Nat)
    (a : Fin m → (i : Fin n) → Fin (w i) → Fin N)
    (out : (i : Fin n) → Fin (w i) → Fin N) (carry : Fin n → Fin k → Fin N) :
    Quadratic N := compiledAffineSquares (hashMixedBinaryRows m k n w a out carry [])

theorem hash_mixed_binary_rows_eval {N : Nat} (m k n : Nat) (w : Fin n → Nat)
    (a : Fin m → (i : Fin n) → Fin (w i) → Fin N)
    (out : (i : Fin n) → Fin (w i) → Fin N) (carry : Fin n → Fin k → Fin N)
    (cin : Affine N) (v : Nat) (x : Assignment N) (hin : affineEval cin x = (v : Int)) :
    (compiledAffineSquares (hashMixedBinaryRows m k n w a out carry cin)).eval x =
      hashMixedCarryEnergy n (fun i => 2^(w i))
        (fun i => hashAdditionColumnSum m (fun j => binaryValue (w i) (fun d => x (a j i d))))
        (fun i => binaryValue (w i) (fun d => x (out i d))) v
        (fun i => binaryValue k (fun d => x (carry i d))) := by
  induction n generalizing v cin with
  | zero => simp [hashMixedBinaryRows, compiledAffineSquares, quadZero_eval, hashMixedCarryEnergy]
  | succ n ih =>
    simp only [hashMixedBinaryRows, compiledAffineSquares, quadAdd_eval,
      affineProductQubo_correct]
    rw [ih (fun i => w i.succ) (fun j i => a j i.succ) (fun i => out i.succ)
      (fun i => carry i.succ) (binaryAffine k (carry 0))
      (binaryValue k (fun d => x (carry 0 d))) (binaryAffine_correct _ _ _)]
    simp only [affineEval_append, affineScale_eval, hash_operand_affines_eval,
      binaryAffine_correct, hin, hashMixedCarryEnergy, Int.natCast_add, Int.natCast_mul, Int.natCast_pow]
    simp only [Int.neg_mul]
    have rearrange : ∀ A B V P : Int, A + -B + V + -P = (A+V)-(B+P) := by
      intros; omega
    rw [rearrange]
    simp only [Int.pow_succ, Int.pow_zero, Int.one_mul]
    rfl

theorem hash_mixed_binary_qubo_eval {N : Nat} (m n k : Nat) (w : Fin n → Nat)
    (a : Fin m → (i : Fin n) → Fin (w i) → Fin N)
    (out : (i : Fin n) → Fin (w i) → Fin N) (carry : Fin n → Fin k → Fin N)
    (x : Assignment N) :
    (hashMixedBinaryQubo m n k w a out carry).eval x =
      hashMixedCarryEnergy n (fun i => 2^(w i))
        (fun i => hashAdditionColumnSum m (fun j => binaryValue (w i) (fun d => x (a j i d))))
        (fun i => binaryValue (w i) (fun d => x (out i d))) 0
        (fun i => binaryValue k (fun d => x (carry i d))) :=
  hash_mixed_binary_rows_eval m k n w a out carry [] 0 x rfl

def additionPairIndex {m n : Nat} (i : Fin m) (j : Fin n) : Fin (m*n) :=
  ⟨j.val+n*i.val,by
    have hm := Nat.mul_le_mul_left n (Nat.succ_le_of_lt i.isLt)
    simp only [Nat.mul_succ] at hm
    have hj := j.isLt
    have hc : n*m=m*n := Nat.mul_comm _ _
    omega⟩

theorem addition_pair_index_injective {m n : Nat} (i i' : Fin m) (j j' : Fin n)
    (h : additionPairIndex i j=additionPairIndex i' j') : i=i' ∧ j=j' := by
  have hv := congrArg Fin.val h
  change j.val+n*i.val=j'.val+n*i'.val at hv
  have hr := congrArg (fun v : Nat => v%n) hv
  rw [Nat.add_mul_mod_self_left,Nat.add_mul_mod_self_left,
    Nat.mod_eq_of_lt j.isLt,Nat.mod_eq_of_lt j'.isLt] at hr
  have hm : n*i.val=n*i'.val := by omega
  have hn : 0<n := by have h := j.isLt;omega
  exact ⟨Fin.ext (Nat.mul_left_cancel hn hm),Fin.ext hr⟩

theorem addition_pair_index_surjective {m n : Nat} (p : Fin (m*n)) :
    ∃ i : Fin m, ∃ j : Fin n, additionPairIndex i j=p := by
  have hn : 0<n := by
    by_cases h : 0<n
    · exact h
    · have hz : n=0 := by omega
      have hp := p.isLt
      simp only [hz,Nat.mul_zero] at hp
      omega
  let i : Fin m := ⟨p.val/n,(Nat.div_lt_iff_lt_mul hn).mpr p.isLt⟩
  let j : Fin n := ⟨p.val%n,Nat.mod_lt _ hn⟩
  exact ⟨i,j,Fin.ext (Nat.mod_add_div p.val n)⟩

def hashMixedAllocatedQubo {P : Nat} (m n k : Nat) (w : Fin n → Nat)
    (a : Fin m → (i : Fin n) → Fin (w i) → Fin P)
    (out : (i : Fin n) → Fin (w i) → Fin P) : Quadratic (P+n*k) :=
  hashMixedBinaryQubo m n k w
    (fun j i d => inputIndex P (n*k) (a j i d))
    (fun i d => inputIndex P (n*k) (out i d))
    (fun i d => auxIndex P (n*k) (additionPairIndex i d))

theorem hash_mixed_allocated_qubo_eval {P : Nat} (m n k : Nat) (w : Fin n → Nat)
    (a : Fin m → (i : Fin n) → Fin (w i) → Fin P)
    (out : (i : Fin n) → Fin (w i) → Fin P) (x : Assignment P) (s : Assignment (n*k)) :
    (hashMixedAllocatedQubo m n k w a out).eval (joinAssignment x s) =
      hashMixedCarryEnergy n (fun i => 2^(w i))
        (fun i => hashAdditionColumnSum m (fun j => binaryValue (w i) (fun d => x (a j i d))))
        (fun i => binaryValue (w i) (fun d => x (out i d))) 0
        (fun i => binaryValue k (fun d => s (additionPairIndex i d))) := by
  simp only [hashMixedAllocatedQubo, hash_mixed_binary_qubo_eval,
    joinAssignment_input, joinAssignment_aux]

theorem hash_binary_value_false (k : Nat) : binaryValue k (fun _ => false)=0 := by
  induction k with
  | zero => rfl
  | succ k ih => simp only [binaryValue,natBit,Bool.false_eq_true,↓reduceIte,ih,Nat.mul_zero,Nat.zero_add]

theorem hash_binary_value_one (k : Nat) (b : Fin k) :
    binaryValue k (coefficientOneAssignment b)=2^b.val := by
  induction k with
  | zero => exact Fin.elim0 b
  | succ k ih =>
    refine Fin.cases ?_ (fun b => ?_) b
    · have ht : (fun i : Fin k => coefficientOneAssignment (0 : Fin (k+1)) i.succ)=(fun _ => false) := by
        funext i; simp [coefficientOneAssignment,Fin.ext_iff]
      change natBit (coefficientOneAssignment (0 : Fin (k+1)) 0)+2*binaryValue k (fun i => coefficientOneAssignment (0 : Fin (k+1)) i.succ)=_
      rw [ht,hash_binary_value_false]
      rfl
    · have ht : (fun i : Fin k => coefficientOneAssignment b.succ i.succ)=coefficientOneAssignment b := by
        funext i; simp [coefficientOneAssignment]
      change natBit (coefficientOneAssignment b.succ 0)+2*binaryValue k (fun i => coefficientOneAssignment b.succ i.succ)=_
      rw [ht,ih]
      simp [coefficientOneAssignment,natBit,Nat.pow_succ,Nat.mul_comm,Fin.ext_iff]

theorem hash_column_sum_zero (m : Nat) : hashAdditionColumnSum m (fun _ => 0)=0 := by
  induction m with
  | zero => rfl
  | succ m ih => simp only [hashAdditionColumnSum,ih,Nat.zero_add]

theorem hash_zero_carry_energy (n : Nat) (q : Fin n → Nat) (cin : Nat) :
    hashMixedCarryEnergy n q (fun _ => 0) (fun _ => 0) cin (fun _ => 0)=
      if n=0 then 0 else (cin : Int)^2 := by
  induction n generalizing cin with
  | zero => rfl
  | succ n ih =>
    change (((0+cin : Nat) : Int)-((0+q 0*0 : Nat) : Int))^2+
      hashMixedCarryEnergy n (fun i => q i.succ) (fun _ => 0) (fun _ => 0) 0 (fun _ => 0)=_
    rw [ih]
    by_cases hn : n=0 <;> simp [hn]

theorem hash_one_carry_energy (n : Nat) (q : Fin n → Nat) (t : Fin n) (v : Nat) :
    hashMixedCarryEnergy n q (fun _ => 0) (fun _ => 0) 0
      (fun i => if i=t then v else 0)=
      ((q t*v : Nat) : Int)^2+(if t.val+1<n then (v : Int)^2 else 0) := by
  induction n with
  | zero => exact Fin.elim0 t
  | succ n ih =>
    refine Fin.cases ?_ (fun t => ?_) t
    · have ht : (fun i : Fin n => if i.succ=(0 : Fin (n+1)) then v else 0)=(fun _ => 0) := by
        funext i; simp [Fin.ext_iff]
      simp only [hashMixedCarryEnergy,↓reduceIte,Nat.zero_add,Fin.val_zero,Int.natCast_zero]
      rw [ht,hash_zero_carry_energy]
      simp only [Int.zero_sub,show ∀ x : Int, (-x)^2=x^2 from fun x => by simp only [Int.pow_succ,Int.pow_zero,Int.one_mul,Int.neg_mul_neg]]
      by_cases hn : n=0
      · simp [hn]
      · have hp : 0<n := by omega
        simp [hn,hp]
    · have ht : (fun i : Fin n => if i.succ=t.succ then v else 0)=(fun i => if i=t then v else 0) := by
        funext i; simp
      have h0 : (0 : Fin (n+1))≠t.succ := by simp [Fin.ext_iff]
      simp only [hashMixedCarryEnergy,h0,↓reduceIte,Nat.zero_add,Nat.mul_zero,Int.natCast_zero,Int.sub_self,Int.zero_pow (by decide : 2≠0),Int.zero_add]
      rw [ht,ih]
      have hh : t.val+1<n ↔ t.succ.val+1<n+1 := by simp only [Fin.val_succ]; omega
      simp only [hh]

theorem hash_allocated_one_carry_values (n k : Nat) (t : Fin n) (b : Fin k) :
    ∀ i, binaryValue k (fun d => coefficientOneAssignment (additionPairIndex t b)
      (additionPairIndex i d))=if i=t then 2^b.val else 0 := by
  intro i
  by_cases hi : i=t
  · subst i
    have he : (fun d : Fin k => coefficientOneAssignment (additionPairIndex t b) (additionPairIndex t d))=coefficientOneAssignment b := by
      funext d
      have hh : additionPairIndex t d=additionPairIndex t b ↔ d=b :=
        ⟨fun h => (addition_pair_index_injective _ _ _ _ h).2,fun h => by subst d; rfl⟩
      simp only [coefficientOneAssignment,hh]
    rw [he,hash_binary_value_one]; simp
  · have he : (fun d : Fin k => coefficientOneAssignment (additionPairIndex t b) (additionPairIndex i d))=(fun _ => false) := by
      funext d
      have hh : additionPairIndex i d≠additionPairIndex t b := fun h => hi (addition_pair_index_injective _ _ _ _ h).1
      simp [coefficientOneAssignment,hh]
    rw [he,hash_binary_value_false]; simp [hi]

theorem hash_allocated_constant_zero {P : Nat} (m n k : Nat) (w : Fin n → Nat)
    (a : Fin m → (i : Fin n) → Fin (w i) → Fin P)
    (out : (i : Fin n) → Fin (w i) → Fin P) :
    (hashMixedAllocatedQubo m n k w a out).constant=0 := by
  have he : joinAssignment (fun _ : Fin P => false) (fun _ : Fin (n*k) => false)=coefficientZeroAssignment (P+n*k) := by
    funext i
    refine Fin.addCases ?_ ?_ i
    · intro j; change joinAssignment _ _ (inputIndex P (n*k) j)=_; rw [joinAssignment_input]; rfl
    · intro j; change joinAssignment _ _ (auxIndex P (n*k) j)=_; rw [joinAssignment_aux]; rfl
  have h := hash_mixed_allocated_qubo_eval m n k w a out (fun _ => false) (fun _ => false)
  rw [he,quadratic_coefficient_zero_eval] at h
  simp only [hash_binary_value_false,hash_column_sum_zero] at h
  rw [hash_zero_carry_energy] at h
  by_cases hn : n=0 <;> simpa [hn] using h

theorem hash_allocated_carry_diagonal {P : Nat} (m n k : Nat) (w : Fin n → Nat)
    (a : Fin m → (i : Fin n) → Fin (w i) → Fin P)
    (out : (i : Fin n) → Fin (w i) → Fin P) (t : Fin n) (b : Fin k) :
    (hashMixedAllocatedQubo m n k w a out).linear (auxIndex P (n*k) (additionPairIndex t b))=
      (((2^(w t)*2^b.val : Nat) : Int)^2)+
      (if t.val+1<n then ((2^b.val : Nat) : Int)^2 else 0) := by
  have he : joinAssignment (fun _ : Fin P => false) (coefficientOneAssignment (additionPairIndex t b))=
      coefficientOneAssignment (auxIndex P (n*k) (additionPairIndex t b)) := by
    funext i; refine Fin.addCases ?_ ?_ i
    · intro j
      change joinAssignment _ _ (inputIndex P (n*k) j)=_
      rw [joinAssignment_input]
      have hn : inputIndex P (n*k) j≠auxIndex P (n*k) (additionPairIndex t b) := by
        intro h; have hv := congrArg Fin.val h; change j.val=P+(additionPairIndex t b).val at hv; have hj:=j.isLt; omega
      change false=decide (inputIndex P (n*k) j=auxIndex P (n*k) (additionPairIndex t b))
      simp [hn]
    · intro j
      change joinAssignment _ _ (auxIndex P (n*k) j)=_
      rw [joinAssignment_aux]
      have hh : auxIndex P (n*k) j=auxIndex P (n*k) (additionPairIndex t b) ↔ j=additionPairIndex t b := by
        constructor
        · intro h; exact Fin.ext (by have hv:=congrArg Fin.val h; change P+j.val=P+(additionPairIndex t b).val at hv; omega)
        · intro h; subst j; rfl
      change decide (j=additionPairIndex t b)=decide (auxIndex P (n*k) j=auxIndex P (n*k) (additionPairIndex t b))
      simp only [hh]
  have h := hash_mixed_allocated_qubo_eval m n k w a out (fun _ => false) (coefficientOneAssignment (additionPairIndex t b))
  rw [he,quadratic_coefficient_one_eval,hash_allocated_constant_zero,Int.zero_add] at h
  simp only [hash_binary_value_false,hash_column_sum_zero,hash_allocated_one_carry_values] at h
  rw [hash_one_carry_energy] at h
  exact h

theorem hash_allocated_carry_diagonal_power {P : Nat} (m n k : Nat) (w : Fin n → Nat)
    (a : Fin m → (i : Fin n) → Fin (w i) → Fin P)
    (out : (i : Fin n) → Fin (w i) → Fin P) (t : Fin n) (b : Fin k) :
    (hashMixedAllocatedQubo m n k w a out).linear (auxIndex P (n*k) (additionPairIndex t b))=
      ((2^(2*w t+2*b.val)+(if t.val+1<n then 2^(2*b.val) else 0) : Nat) : Int) := by
  rw [hash_allocated_carry_diagonal]
  have h1 : (2^(w t)*2^b.val : Nat)^2=2^(2*w t+2*b.val) := by
    rw [←Nat.pow_add,←Nat.pow_mul]
    congr 1; omega
  have h2 : (2^b.val : Nat)^2=2^(2*b.val) := by
    rw [←Nat.pow_mul]
    congr 1; omega
  rw [←Int.natCast_pow,←Int.natCast_pow,h1,h2]
  by_cases h : t.val+1<n <;> simp [h]

theorem hash_zero_carries_energy_sum (n : Nat) (q a out : Fin n → Nat) :
    hashMixedCarryEnergy n q a out 0 (fun _ => 0)=
      (List.ofFn (fun i => ((a i : Int)-(out i : Int))^2)).sum := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [hashMixedCarryEnergy,Nat.add_zero,Nat.mul_zero,ih,List.ofFn_succ,List.sum_cons]

theorem hash_allocated_primary_diagonal {P : Nat} (m n k : Nat) (w : Fin n → Nat)
    (a : Fin m → (i : Fin n) → Fin (w i) → Fin P)
    (out : (i : Fin n) → Fin (w i) → Fin P) (p : Fin P) :
    (hashMixedAllocatedQubo m n k w a out).linear (inputIndex P (n*k) p)=
      (List.ofFn (fun i =>
        ((hashAdditionColumnSum m (fun j => binaryValue (w i) (fun d => coefficientOneAssignment p (a j i d))) : Int)-
          (binaryValue (w i) (fun d => coefficientOneAssignment p (out i d)) : Int))^2)).sum := by
  have he : joinAssignment (coefficientOneAssignment p) (fun _ : Fin (n*k) => false)=
      coefficientOneAssignment (inputIndex P (n*k) p) := by
    funext i; refine Fin.addCases ?_ ?_ i
    · intro j
      change joinAssignment _ _ (inputIndex P (n*k) j)=_
      rw [joinAssignment_input]
      have hh : inputIndex P (n*k) j=inputIndex P (n*k) p ↔ j=p := by
        constructor
        · intro h; have hv:=congrArg Fin.val h; change j.val=p.val at hv; exact Fin.ext hv
        · intro h; subst j; rfl
      change decide (j=p)=decide (inputIndex P (n*k) j=inputIndex P (n*k) p)
      simp only [hh]
    · intro j
      change joinAssignment _ _ (auxIndex P (n*k) j)=_
      rw [joinAssignment_aux]
      have hn : auxIndex P (n*k) j≠inputIndex P (n*k) p := by
        intro h; have hv:=congrArg Fin.val h; change P+j.val=p.val at hv; have hp:=p.isLt; omega
      change false=decide (auxIndex P (n*k) j=inputIndex P (n*k) p)
      simp [hn]
  have h := hash_mixed_allocated_qubo_eval m n k w a out (coefficientOneAssignment p) (fun _ => false)
  rw [he,quadratic_coefficient_one_eval,hash_allocated_constant_zero,Int.zero_add] at h
  simp only [hash_binary_value_false] at h
  rw [hash_zero_carries_energy_sum] at h
  exact h

def hashUniformBlockBudget (B k : Nat) : Nat :=
  2^(2*B+2*(k-1))+2^(2*(k-1))

theorem hash_column_sum_single (m : Nat) (j : Fin m) (v : Nat) :
    hashAdditionColumnSum m (fun i => if i=j then v else 0)=v := by
  induction m with
  | zero => exact Fin.elim0 j
  | succ m ih =>
    refine Fin.cases ?_ (fun j => ?_) j
    · have ht : (fun i : Fin m => if i.succ=(0 : Fin (m+1)) then v else 0)=(fun _ => 0) := by
        funext i; simp [Fin.ext_iff]
      change (if (0 : Fin (m+1))=0 then v else 0)+hashAdditionColumnSum m (fun i => if i.succ=0 then v else 0)=v
      rw [ht,hash_column_sum_zero]; simp
    · have ht : (fun i : Fin m => if i.succ=j.succ then v else 0)=(fun i => if i=j then v else 0) := by
        funext i; simp
      have h0 : (0 : Fin (m+1))≠j.succ := by simp [Fin.ext_iff]
      change (if (0 : Fin (m+1))=j.succ then v else 0)+hashAdditionColumnSum m (fun i => if i.succ=j.succ then v else 0)=v
      rw [ht,ih]; simp [h0]

def hashMixedBlockIndex : (n : Nat) → (w : Fin n → Nat) →
    (t : Fin n) → Fin (w t) → Fin (hashTotalWidth n w)
  | 0, _, t => Fin.elim0 t
  | n+1, w, t => Fin.cases
      (fun b => inputIndex (w 0) (hashTotalWidth n (fun i => w i.succ)) b)
      (fun t b => auxIndex (w 0) _ (hashMixedBlockIndex n (fun i => w i.succ) t b)) t

theorem hash_mixed_block_index_injective (n : Nat) (w : Fin n → Nat)
    (t : Fin n) (b : Fin (w t)) (s : Fin n) (d : Fin (w s))
    (h : hashMixedBlockIndex n w t b=hashMixedBlockIndex n w s d) :
    t=s ∧ b.val=d.val := by
  induction n with
  | zero => exact Fin.elim0 t
  | succ n ih =>
    revert b
    refine Fin.cases ?_ (fun t => ?_) t
    · intro b
      revert d
      refine Fin.cases ?_ (fun s => ?_) s
      · intro d h
        have hv:=congrArg Fin.val h
        change b.val=d.val at hv
        exact ⟨rfl,hv⟩
      · intro d h
        have hv:=congrArg Fin.val h
        change b.val=w 0+(hashMixedBlockIndex n (fun i => w i.succ) s d).val at hv
        have hb:=b.isLt; omega
    · intro b
      revert d
      refine Fin.cases ?_ (fun s => ?_) s
      · intro d h
        have hv:=congrArg Fin.val h
        change w 0+(hashMixedBlockIndex n (fun i => w i.succ) t b).val=d.val at hv
        have hd:=d.isLt; omega
      · intro d h
        have hv:=congrArg Fin.val h
        change w 0+(hashMixedBlockIndex n (fun i => w i.succ) t b).val=
          w 0+(hashMixedBlockIndex n (fun i => w i.succ) s d).val at hv
        have he : hashMixedBlockIndex n (fun i => w i.succ) t b=
            hashMixedBlockIndex n (fun i => w i.succ) s d := Fin.ext (by omega)
        obtain ⟨ht,hb⟩ := ih (fun i => w i.succ) t b s d he
        exact ⟨congrArg Fin.succ ht,hb⟩

theorem hash_mixed_block_index_surjective (n : Nat) (w : Fin n → Nat)
    (p : Fin (hashTotalWidth n w)) :
    ∃ t, ∃ b, hashMixedBlockIndex n w t b=p := by
  induction n with
  | zero => exact Fin.elim0 p
  | succ n ih =>
    change Fin (w 0+hashTotalWidth n (fun i => w i.succ)) at p
    refine Fin.addCases ?_ ?_ p
    · intro b; exact ⟨0,b,rfl⟩
    · intro q
      obtain ⟨t,b,h⟩ := ih (fun i => w i.succ) q
      exact ⟨t.succ,b,congrArg (auxIndex (w 0) _) h⟩

def hashMixedPrimaryWire (m n : Nat) (w : Fin n → Nat) (tag : Fin (m+1))
    (t : Fin n) (b : Fin (w t)) : Fin ((m+1)*hashTotalWidth n w) :=
  additionPairIndex tag (hashMixedBlockIndex n w t b)

def hashCompactBlockQubo (m n k : Nat) (w : Fin n → Nat) :
    Quadratic ((m+1)*hashTotalWidth n w+n*k) :=
  hashMixedAllocatedQubo m n k w
    (fun j t b => hashMixedPrimaryWire m n w (inputIndex m 1 j) t b)
    (fun t b => hashMixedPrimaryWire m n w (auxIndex m 1 0) t b)

theorem hash_compact_primary_word_value (m n : Nat) (w : Fin n → Nat)
    (tag r : Fin (m+1)) (t s : Fin n) (b : Fin (w t)) :
    binaryValue (w s) (fun d => coefficientOneAssignment (hashMixedPrimaryWire m n w tag t b)
      (hashMixedPrimaryWire m n w r s d))=if r=tag ∧ s=t then 2^b.val else 0 := by
  by_cases h : r=tag ∧ s=t
  · obtain ⟨rfl,rfl⟩ := h
    have he : (fun d : Fin (w s) => coefficientOneAssignment (hashMixedPrimaryWire m n w r s b)
        (hashMixedPrimaryWire m n w r s d))=coefficientOneAssignment b := by
      funext d
      have hh : hashMixedPrimaryWire m n w r s d=hashMixedPrimaryWire m n w r s b ↔ d=b := by
        constructor
        · intro h
          have hp := (addition_pair_index_injective _ _ _ _ h).2
          exact Fin.ext (hash_mixed_block_index_injective n w s d s b hp).2
        · intro h; subst d; rfl
      simp only [coefficientOneAssignment,hh]
    rw [he,hash_binary_value_one]; simp
  · have he : (fun d : Fin (w s) => coefficientOneAssignment (hashMixedPrimaryWire m n w tag t b)
        (hashMixedPrimaryWire m n w r s d))=(fun _ => false) := by
      funext d
      have hh : hashMixedPrimaryWire m n w r s d≠hashMixedPrimaryWire m n w tag t b := by
        intro he
        obtain ⟨hr,hp⟩ := addition_pair_index_injective _ _ _ _ he
        exact h ⟨hr,(hash_mixed_block_index_injective n w s d t b hp).1⟩
      simp [coefficientOneAssignment,hh]
    rw [he,hash_binary_value_false]; simp [h]

theorem hash_compact_primary_load (m n : Nat) (w : Fin n → Nat) (tag : Fin (m+1))
    (t s : Fin n) (b : Fin (w t)) :
    (hashAdditionColumnSum m (fun j => binaryValue (w s) (fun d =>
      coefficientOneAssignment (hashMixedPrimaryWire m n w tag t b)
        (hashMixedPrimaryWire m n w (inputIndex m 1 j) s d))) : Int)-
    (binaryValue (w s) (fun d => coefficientOneAssignment (hashMixedPrimaryWire m n w tag t b)
      (hashMixedPrimaryWire m n w (auxIndex m 1 0) s d)) : Int)=
      if s=t then (if tag.val<m then ((2^b.val : Nat) : Int) else -((2^b.val : Nat) : Int)) else 0 := by
  simp only [hash_compact_primary_word_value]
  by_cases hs : s=t
  · simp only [hs,and_true,↓reduceIte]
    by_cases ht : tag.val<m
    · let j : Fin m := ⟨tag.val,ht⟩
      have he : tag=inputIndex m 1 j := rfl
      have hin : ∀ i : Fin m, inputIndex m 1 i=tag ↔ i=j := by
        intro i; rw [he]; simp [inputIndex,Fin.ext_iff]
      have hout : auxIndex m 1 0≠tag := by
        intro h; have hv:=congrArg Fin.val h; change m+0=tag.val at hv; omega
      simp only [hin,hout,↓reduceIte,hash_column_sum_single,Int.natCast_zero,Int.sub_zero,ht]
    · have hout : auxIndex m 1 0=tag := by
        apply Fin.ext; change m+0=tag.val; have hb:=tag.isLt; omega
      have hin : ∀ i : Fin m, inputIndex m 1 i≠tag := by
        intro i h; have hv:=congrArg Fin.val h; change i.val=tag.val at hv; have hi:=i.isLt; omega
      simp only [hin,hout,↓reduceIte,hash_column_sum_zero,Int.natCast_zero,Int.zero_sub,ht]
  · simp only [hs,and_false,↓reduceIte,hash_column_sum_zero,Int.natCast_zero,Int.sub_self]

theorem hash_compact_primary_diagonal (m n k : Nat) (w : Fin n → Nat) (tag : Fin (m+1))
    (t : Fin n) (b : Fin (w t)) :
    (hashCompactBlockQubo m n k w).linear
      (inputIndex ((m+1)*hashTotalWidth n w) (n*k) (hashMixedPrimaryWire m n w tag t b))=
      ((2^(2*b.val) : Nat) : Int) := by
  rw [hashCompactBlockQubo,hash_allocated_primary_diagonal]
  simp only [hash_compact_primary_load]
  have he : (fun s : Fin n =>
      (if s=t then (if tag.val<m then ((2^b.val : Nat) : Int) else -((2^b.val : Nat) : Int)) else 0)^2)=
      (fun s : Fin n => if s=t then (((2^b.val : Nat) : Int)^2) else 0) := by
    funext s
    by_cases hs : s=t <;> by_cases ht : tag.val<m <;>
      simp [hs,ht,Int.pow_succ,Int.pow_zero,Int.one_mul,Int.neg_mul_neg]
  rw [he]
  change sumFn n (fun s => if s=t then (((2^b.val : Nat) : Int)^2) else 0)=_
  rw [sumFn_single,←Int.natCast_pow,←Nat.pow_mul]
  congr 2; omega

theorem hash_compact_all_diagonal_bound (m n k B : Nat) (w : Fin n → Nat)
    (hw : ∀ t, w t≤B) :
    ∀ i, (hashCompactBlockQubo m n k w).linear i≤(hashUniformBlockBudget B k : Int) := by
  intro i
  refine Fin.addCases ?_ ?_ i
  · intro p
    obtain ⟨tag,z,rfl⟩ := addition_pair_index_surjective p
    obtain ⟨t,b,h⟩ := hash_mixed_block_index_surjective n w z
    rw [←h]
    change (hashCompactBlockQubo m n k w).linear
      (inputIndex _ _ (hashMixedPrimaryWire m n w tag t b))≤_
    rw [hash_compact_primary_diagonal]
    apply Int.ofNat_le.mpr
    have hp := power_two_monotone (2*b.val) (2*B+2*(k-1)) (by have hb:=b.isLt; have ht:=hw t; omega)
    exact Nat.le_trans hp (Nat.le_add_right _ _)
  · intro c
    obtain ⟨t,b,rfl⟩ := addition_pair_index_surjective c
    change (hashCompactBlockQubo m n k w).linear (auxIndex _ _ (additionPairIndex t b))≤_
    rw [hashCompactBlockQubo,hash_allocated_carry_diagonal_power]
    apply Int.ofNat_le.mpr
    have hb : b.val≤k-1 := by have hb:=b.isLt; omega
    have hp := power_two_monotone (2*w t+2*b.val) (2*B+2*(k-1)) (by have ht:=hw t; omega)
    have hq := power_two_monotone (2*b.val) (2*(k-1)) (by omega)
    by_cases h : t.val+1<n
    · simp only [h,↓reduceIte]
      exact Nat.add_le_add hp hq
    · simp only [h,↓reduceIte,Nat.add_zero]
      exact Nat.le_trans hp (Nat.le_add_right _ _)

theorem hash_compact_high_carry_attains (m n k B : Nat) (w : Fin n → Nat)
    (t : Fin n) (ht : w t=B) (hnext : t.val+1<n) (hk : 1≤k) :
    ∃ i, (hashCompactBlockQubo m n k w).linear i=(hashUniformBlockBudget B k : Int) := by
  let b : Fin k := ⟨k-1,by omega⟩
  refine ⟨auxIndex _ _ (additionPairIndex t b),?_⟩
  rw [hashCompactBlockQubo,hash_allocated_carry_diagonal_power]
  simp only [ht,hnext,↓reduceIte,b,hashUniformBlockBudget]

end CryptoQUBO
