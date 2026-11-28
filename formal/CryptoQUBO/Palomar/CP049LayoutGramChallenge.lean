module
public import Std

@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO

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

def linearTermScale {n : Nat} (scale : Int) : LTerm n → LTerm n
  | .constant value => .constant (scale * value)
  | .linear value i => .linear (scale * value) i

def affineScale {n : Nat} (scale : Int) (a : Affine n) : Affine n :=
  a.map (linearTermScale scale)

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

-- Keep the canonical shared matcher used by the two affine constructors.
def populationAffine {total : Nat} : (arity : Nat) → (Fin arity → Fin total) → Affine total
  | 0, _ => []
  | arity + 1, embed => .linear 1 (embed 0) ::
      populationAffine arity (fun i => embed i.succ)

def binaryAffine {total : Nat} : (width : Nat) → (Fin width → Fin total) → Affine total
  | 0, _ => []
  | width + 1, embed => .linear 1 (embed 0) ::
      affineScale 2 (binaryAffine width (fun i => embed i.succ))

def inputIndex (arity aux : Nat) (i : Fin arity) : Fin (arity + aux) :=
  ⟨i.val, by omega⟩

def auxIndex (arity aux : Nat) (i : Fin aux) : Fin (arity + aux) :=
  ⟨arity + i.val, by omega⟩

def coefficientZeroAssignment (n : Nat) : Assignment n := fun _ => false

def coefficientOneAssignment {n : Nat} (i : Fin n) : Assignment n :=
  fun k => decide (k=i)

def coefficientTwoAssignment {n : Nat} (i j : Fin n) : Assignment n :=
  fun k => decide (k=i ∨ k=j)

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

theorem quadratic_coefficient_two_eval {n : Nat} (q : Quadratic n)
    (i j : Fin n) (hij : i.val<j.val) :
    q.eval (coefficientTwoAssignment i j)=
      q.constant+q.linear i+q.linear j+q.pair i j := by
  have hne : i≠j := by intro h; subst j; omega
  have hji : ¬j.val<i.val := by omega
  have hl (k : Fin n) : q.linear k*bit (coefficientTwoAssignment i j k)=
      (if k=i then q.linear i else 0)+(if k=j then q.linear j else 0) := by
    by_cases hki : k=i <;> by_cases hkj : k=j <;>
      simp_all [coefficientTwoAssignment,bit]
  have hp (k l : Fin n) :
      (if k.val<l.val then
        q.pair k l*bit (coefficientTwoAssignment i j k)*bit (coefficientTwoAssignment i j l)
        else 0)=
      (if k=i then if l=j then q.pair i j else 0 else 0) := by
    by_cases hki : k=i <;> by_cases hkj : k=j <;>
      by_cases hli : l=i <;> by_cases hlj : l=j <;>
      simp_all [coefficientTwoAssignment,bit] <;> omega
  have hr (k : Fin n) :
      sumFn n (fun l => if k=i then if l=j then q.pair i j else 0 else 0)=
        if k=i then q.pair i j else 0 := by
    by_cases hk : k=i
    · subst k
      simp only [↓reduceIte,sumFn_single]
    · simp only [hk,↓reduceIte,sumFn_zero]
  change q.constant+sumFn n (fun k => q.linear k*bit (coefficientTwoAssignment i j k))+
    sumFn n (fun k => sumFn n (fun l => if k.val<l.val then
      q.pair k l*bit (coefficientTwoAssignment i j k)*bit (coefficientTwoAssignment i j l)
      else 0))=_
  simp only [hl,hp,hr,sumFn_add,sumFn_single]
  omega

def linearScalarConstant {n : Nat} : LTerm n → Int
  | .constant v => v
  | .linear _ _ => 0

def linearWireCoefficient {n : Nat} (i : Fin n) : LTerm n → Int
  | .constant _ => 0
  | .linear v j => if j=i then v else 0

def affineScalarConstant {n : Nat} (a : Affine n) : Int :=
  (a.map linearScalarConstant).sum

def affineWireCoefficient {n : Nat} (a : Affine n) (i : Fin n) : Int :=
  (a.map (linearWireCoefficient i)).sum

theorem affine_scalar_constant_append {n : Nat} (a b : Affine n) :
    affineScalarConstant (a++b)=affineScalarConstant a+affineScalarConstant b := by
  simp [affineScalarConstant,List.map_append,List.sum_append]

theorem affine_scalar_constant_scale {n : Nat} (v : Int) (a : Affine n) :
    affineScalarConstant (affineScale v a)=v*affineScalarConstant a := by
  induction a with
  | nil => simp [affineScale,affineScalarConstant]
  | cons t ts ih =>
    change linearScalarConstant (linearTermScale v t)+
      affineScalarConstant (affineScale v ts)=
      v*(linearScalarConstant t+affineScalarConstant ts)
    rw [ih]
    cases t <;> simp [linearTermScale,linearScalarConstant,Int.mul_add]

theorem affine_coefficient_zero_eval {n : Nat} (a : Affine n) :
    affineEval a (coefficientZeroAssignment n)=affineScalarConstant a := by
  induction a with
  | nil => rfl
  | cons t ts ih =>
    change linearTermEval (coefficientZeroAssignment n) t+
      affineEval ts (coefficientZeroAssignment n)=
      linearScalarConstant t+affineScalarConstant ts
    rw [ih]
    cases t <;> simp [linearTermEval,coefficientZeroAssignment,linearScalarConstant,bit]

theorem affine_coefficient_one_eval {n : Nat} (a : Affine n) (i : Fin n) :
    affineEval a (coefficientOneAssignment i)=
      affineScalarConstant a+affineWireCoefficient a i := by
  induction a with
  | nil => simp [affineEval,affineScalarConstant,affineWireCoefficient]
  | cons t ts ih =>
    change linearTermEval (coefficientOneAssignment i) t+
      affineEval ts (coefficientOneAssignment i)=
      (linearScalarConstant t+affineScalarConstant ts)+
        (linearWireCoefficient i t+affineWireCoefficient ts i)
    rw [ih]
    cases t with
    | constant c => simp [linearTermEval,linearScalarConstant,linearWireCoefficient,Int.add_assoc]
    | linear v j =>
      by_cases hj : j=i <;>
        simp [linearTermEval,coefficientOneAssignment,bit,
          linearScalarConstant,linearWireCoefficient,hj] <;> omega

theorem affine_coefficient_two_eval {n : Nat} (a : Affine n)
    (i j : Fin n) (hne : i≠j) :
    affineEval a (coefficientTwoAssignment i j)=
      affineScalarConstant a+affineWireCoefficient a i+affineWireCoefficient a j := by
  induction a with
  | nil => simp [affineEval,affineScalarConstant,affineWireCoefficient]
  | cons t ts ih =>
    change linearTermEval (coefficientTwoAssignment i j) t+
      affineEval ts (coefficientTwoAssignment i j)=
      (linearScalarConstant t+affineScalarConstant ts)+
        (linearWireCoefficient i t+affineWireCoefficient ts i)+
        (linearWireCoefficient j t+affineWireCoefficient ts j)
    rw [ih]
    cases t with
    | constant c => simp [linearTermEval,linearScalarConstant,linearWireCoefficient,Int.add_assoc]
    | linear v k =>
      by_cases hki : k=i <;> by_cases hkj : k=j <;>
        simp_all [linearTermEval,coefficientTwoAssignment,bit,
          linearScalarConstant,linearWireCoefficient] <;> omega

theorem affine_square_constant_coefficient {n : Nat} (a : Affine n) :
    (affineProductQubo a a).constant=affineScalarConstant a*affineScalarConstant a := by
  have h := affineProductQubo_correct a a (coefficientZeroAssignment n)
  rw [quadratic_coefficient_zero_eval,affine_coefficient_zero_eval] at h
  exact h

theorem affine_square_linear_coefficient {n : Nat} (a : Affine n)
    (ha : affineScalarConstant a=0) (i : Fin n) :
    (affineProductQubo a a).linear i=affineWireCoefficient a i*affineWireCoefficient a i := by
  have h := affineProductQubo_correct a a (coefficientOneAssignment i)
  rw [quadratic_coefficient_one_eval,affine_coefficient_one_eval,
    affine_square_constant_coefficient,ha] at h
  simpa only [Int.zero_mul,Int.zero_add] using h

theorem affine_square_pair_coefficient {n : Nat} (a : Affine n)
    (ha : affineScalarConstant a=0) (i j : Fin n) (hij : i.val<j.val) :
    (affineProductQubo a a).pair i j=
      2*(affineWireCoefficient a i*affineWireCoefficient a j) := by
  have hne : i≠j := by intro h; subst j; omega
  have h := affineProductQubo_correct a a (coefficientTwoAssignment i j)
  rw [quadratic_coefficient_two_eval _ _ _ hij,affine_coefficient_two_eval _ _ _ hne,
    affine_square_constant_coefficient,ha,affine_square_linear_coefficient _ ha i,
    affine_square_linear_coefficient _ ha j] at h
  simp only [Int.zero_mul,Int.zero_add,Int.add_mul,Int.mul_add] at h
  have hc : affineWireCoefficient a j*affineWireCoefficient a i=
      affineWireCoefficient a i*affineWireCoefficient a j := Int.mul_comm _ _
  omega

def compiledAffineSquares {n : Nat} : List (Affine n) → Quadratic n
  | [] => quadZero n
  | a::as => quadAdd (affineProductQubo a a) (compiledAffineSquares as)

def hashOperandAffines {N w : Nat} : (m : Nat) → (Fin m → Fin w → Fin N) → Affine N
  | 0, _ => []
  | m+1, a => binaryAffine w (a 0) ++ hashOperandAffines m (fun j => a j.succ)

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

def additionPairIndex {m n : Nat} (i : Fin m) (j : Fin n) : Fin (m*n) :=
  ⟨j.val+n*i.val,by
    have hm := Nat.mul_le_mul_left n (Nat.succ_le_of_lt i.isLt)
    simp only [Nat.mul_succ] at hm
    have hj := j.isLt
    have hc : n*m=m*n := Nat.mul_comm _ _
    omega⟩

theorem binary_affine_scalar_constant {total : Nat} (B : Nat)
    (embed : Fin B → Fin total) : affineScalarConstant (binaryAffine B embed)=0 := by
  induction B with
  | zero => rfl
  | succ B ih =>
    change 0+affineScalarConstant (affineScale 2 (binaryAffine B (fun i => embed i.succ)))=0
    rw [affine_scalar_constant_scale,ih]
    rfl

def hashMixedAllocatedQubo {P : Nat} (m n k : Nat) (w : Fin n → Nat)
    (a : Fin m → (i : Fin n) → Fin (w i) → Fin P)
    (out : (i : Fin n) → Fin (w i) → Fin P) : Quadratic (P+n*k) :=
  hashMixedBinaryQubo m n k w
    (fun j i d => inputIndex P (n*k) (a j i d))
    (fun i d => inputIndex P (n*k) (out i d))
    (fun i d => auxIndex P (n*k) (additionPairIndex i d))

theorem int_gram_pair_sandwich (x y : Int) :
    -(x*x+y*y)≤2*(x*y) ∧ 2*(x*y)≤x*x+y*y := by
  have hp := Int.sq_nonneg (x+y)
  have hm := Int.sq_nonneg (x-y)
  simp only [Int.pow_succ,Int.pow_zero,Int.one_mul,Int.add_mul,Int.mul_add,
    Int.sub_mul,Int.mul_sub,Int.mul_comm y x] at hp hm
  omega

theorem compiled_squares_linear_nonnegative {N : Nat} (rows : List (Affine N))
    (hz : ∀ r∈rows, affineScalarConstant r=0) (i : Fin N) :
    0≤(compiledAffineSquares rows).linear i := by
  induction rows with
  | nil => exact Int.le_refl _
  | cons r rows ih =>
    have hr := hz r (by simp)
    have ht := ih (fun r h => hz r (by simp [h]))
    change 0≤(affineProductQubo r r).linear i+(compiledAffineSquares rows).linear i
    rw [affine_square_linear_coefficient _ hr]
    have hs := Int.sq_nonneg (affineWireCoefficient r i)
    simp only [Int.pow_succ,Int.pow_zero,Int.one_mul] at hs
    omega

theorem compiled_squares_pair_sandwich {N : Nat} (rows : List (Affine N))
    (hz : ∀ r∈rows, affineScalarConstant r=0) (i j : Fin N) (hij : i.val<j.val) :
    -((compiledAffineSquares rows).linear i+(compiledAffineSquares rows).linear j)≤
      (compiledAffineSquares rows).pair i j ∧
    (compiledAffineSquares rows).pair i j≤
      (compiledAffineSquares rows).linear i+(compiledAffineSquares rows).linear j := by
  induction rows with
  | nil => exact ⟨Int.le_refl _,Int.le_refl _⟩
  | cons r rows ih =>
    have hr := hz r (by simp)
    have ht := ih (fun r h => hz r (by simp [h]))
    have hs := int_gram_pair_sandwich (affineWireCoefficient r i) (affineWireCoefficient r j)
    change -((affineProductQubo r r).linear i+(compiledAffineSquares rows).linear i+
      ((affineProductQubo r r).linear j+(compiledAffineSquares rows).linear j))≤
      (affineProductQubo r r).pair i j+(compiledAffineSquares rows).pair i j ∧
      (affineProductQubo r r).pair i j+(compiledAffineSquares rows).pair i j≤
      (affineProductQubo r r).linear i+(compiledAffineSquares rows).linear i+
      ((affineProductQubo r r).linear j+(compiledAffineSquares rows).linear j)
    rw [affine_square_linear_coefficient _ hr,affine_square_linear_coefficient _ hr,
      affine_square_pair_coefficient _ hr _ _ hij]
    omega

theorem compiled_squares_coefficient_bound_from_diagonal {N : Nat}
    (rows : List (Affine N)) (hz : ∀ r∈rows, affineScalarConstant r=0) (D : Nat)
    (hd : ∀ i, (compiledAffineSquares rows).linear i≤(D : Int)) :
    (∀ i, ((compiledAffineSquares rows).linear i).natAbs≤D) ∧
    (∀ i j, i.val<j.val → ((compiledAffineSquares rows).pair i j).natAbs≤2*D) := by
  constructor
  · intro i
    apply Int.ofNat_le.mp
    rw [Int.ofNat_natAbs_of_nonneg (compiled_squares_linear_nonnegative rows hz i)]
    exact hd i
  · intro i j hij
    have hs := compiled_squares_pair_sandwich rows hz i j hij
    have hi := hd i
    have hj := hd j
    apply Int.ofNat_le.mp
    by_cases hp : 0≤(compiledAffineSquares rows).pair i j
    · rw [Int.ofNat_natAbs_of_nonneg hp]
      omega
    · rw [Int.ofNat_natAbs_of_nonpos (by omega)]
      omega

theorem hash_mixed_rows_zero_scalar {N : Nat} (m k n : Nat) (w : Fin n → Nat)
    (a : Fin m → (i : Fin n) → Fin (w i) → Fin N)
    (out : (i : Fin n) → Fin (w i) → Fin N) (carry : Fin n → Fin k → Fin N)
    (cin : Affine N) (hc : affineScalarConstant cin=0) :
    ∀ r∈hashMixedBinaryRows m k n w a out carry cin, affineScalarConstant r=0 := by
  have ho : ∀ (r b : Nat) (aa : Fin r → Fin b → Fin N), affineScalarConstant (hashOperandAffines r aa)=0 := by
    intro r
    induction r with
    | zero => intro b aa; rfl
    | succ r ih =>
      intro b aa
      simp only [hashOperandAffines,affine_scalar_constant_append,binary_affine_scalar_constant,
        ih,Int.zero_add]
  induction n generalizing cin with
  | zero => intro r h; exact False.elim (List.not_mem_nil h)
  | succ n ih =>
    intro r h
    change r∈_::_ at h
    rcases List.mem_cons.mp h with h | h
    · subst r
      simp only [affine_scalar_constant_append,affine_scalar_constant_scale,ho,
        binary_affine_scalar_constant,hc,Int.mul_zero,Int.add_zero]
    · exact ih (fun i => w i.succ) (fun j i => a j i.succ) (fun i => out i.succ)
        (fun i => carry i.succ) _ (binary_affine_scalar_constant _ _) r h

theorem hash_allocated_coefficient_bound_from_diagonal {P : Nat} (m n k : Nat) (w : Fin n → Nat)
    (a : Fin m → (i : Fin n) → Fin (w i) → Fin P)
    (out : (i : Fin n) → Fin (w i) → Fin P) (D : Nat)
    (hd : ∀ i, (hashMixedAllocatedQubo m n k w a out).linear i≤(D : Int)) :
    (∀ i, ((hashMixedAllocatedQubo m n k w a out).linear i).natAbs≤D) ∧
    (∀ i j, i.val<j.val → ((hashMixedAllocatedQubo m n k w a out).pair i j).natAbs≤2*D) := by
  apply compiled_squares_coefficient_bound_from_diagonal _ _ D hd
  exact hash_mixed_rows_zero_scalar _ _ _ _ _ _ _ [] rfl

end CryptoQUBO
