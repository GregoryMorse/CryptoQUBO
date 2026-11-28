module
public import Std

@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-! Each block contributes one squared carry residual. The diagonal
coefficient of a high carry adds its outgoing and incoming contributions
where the next block exists. -/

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

theorem sumFn_congr (n : Nat) (f g : Fin n → Int) (h : ∀ i, f i = g i) :
    sumFn n f = sumFn n g := congrArg (sumFn n) (funext h)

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

-- Keep the two original modules' matcher names when bundling their definitions.
abbrev linearScalarConstant.match_1.{u_1} {n : Nat} (motive : LTerm n → Sort u_1)
    (t : LTerm n) (constant : (v : Int) → motive (.constant v))
    (linear : (v : Int) → (i : Fin n) → motive (.linear v i)) : motive t :=
  @LTerm.casesOn n (fun x => motive x) t (fun v => constant v) (fun v i => linear v i)

def linearScalarConstant {n : Nat} (t : LTerm n) : Int :=
  linearScalarConstant.match_1 (fun _ => Int) t (fun v => v) (fun _ _ => 0)

def linearWireCoefficient {n : Nat} (i : Fin n) (t : LTerm n) : Int :=
  linearScalarConstant.match_1 (fun _ => Int) t (fun _ => 0)
    (fun v j => if j = i then v else 0)

def affineScalarConstant {n : Nat} (a : Affine n) : Int :=
  (a.map linearScalarConstant).sum

def affineWireCoefficient {n : Nat} (a : Affine n) (i : Fin n) : Int :=
  (a.map (linearWireCoefficient i)).sum

theorem affine_scalar_constant_append {n : Nat} (a b : Affine n) :
    affineScalarConstant (a++b)=affineScalarConstant a+affineScalarConstant b := by
  simp [affineScalarConstant,List.map_append,List.sum_append]

theorem affine_wire_coefficient_append {n : Nat} (a b : Affine n) (i : Fin n) :
    affineWireCoefficient (a++b) i=affineWireCoefficient a i+affineWireCoefficient b i := by
  simp [affineWireCoefficient,List.map_append,List.sum_append]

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

theorem affine_wire_coefficient_scale {n : Nat} (v : Int) (a : Affine n) (i : Fin n) :
    affineWireCoefficient (affineScale v a) i=v*affineWireCoefficient a i := by
  induction a with
  | nil => simp [affineScale,affineWireCoefficient]
  | cons t ts ih =>
    change linearWireCoefficient i (linearTermScale v t)+
      affineWireCoefficient (affineScale v ts) i=
      v*(linearWireCoefficient i t+affineWireCoefficient ts i)
    rw [ih]
    cases t with
    | constant c => simp [linearTermScale,linearWireCoefficient]
    | linear w j =>
      by_cases hj : j=i <;>
        simp [linearTermScale,linearWireCoefficient,linearScalarConstant.match_1,hj,Int.mul_add]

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
          linearScalarConstant,linearWireCoefficient,linearScalarConstant.match_1,hj] <;> omega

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

def compiledAffineSquares {n : Nat} : List (Affine n) → Quadratic n
  | [] => quadZero n
  | a::as => quadAdd (affineProductQubo a a) (compiledAffineSquares as)

theorem compiled_affine_squares_linear {n : Nat} (rows : List (Affine n))
    (hrows : ∀ a∈rows,affineScalarConstant a=0) (i : Fin n) :
    (compiledAffineSquares rows).linear i=
      (rows.map (fun a => affineWireCoefficient a i*affineWireCoefficient a i)).sum := by
  induction rows with
  | nil => rfl
  | cons a rows ih =>
    have ha := hrows a (by simp)
    have ht := ih (fun b hb => hrows b (by simp [hb]))
    change (affineProductQubo a a).linear i+(compiledAffineSquares rows).linear i=_
    rw [affine_square_linear_coefficient _ ha,ht]
    rfl

def natBit (b : Bool) : Nat := if b then 1 else 0

def binaryValue : (width : Nat) → Assignment width → Nat
  | 0, _ => 0
  | width + 1, x => natBit (x 0) + 2 * binaryValue width (fun i => x i.succ)

theorem natBit_cast (b : Bool) : (natBit b : Int) = bit b := by
  cases b <;> rfl

theorem affineEval_cons {n : Nat} (t : LTerm n) (ts : Affine n) (x : Assignment n) :
    affineEval (t :: ts) x = linearTermEval x t + affineEval ts x := rfl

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

def manuscriptCarryRows (q : Int) : (n : Nat) →
    (Fin n → Int) → (Fin n → Int) → (Fin n → Int) →
    Int → (Fin n → Int) → Prop
  | 0, _,_,_,_,_ => True
  | n+1,a,b,c,cin,s =>
    a 0+b 0-c 0+cin-q*s 0=0 ∧
    manuscriptCarryRows q n (fun i => a i.succ) (fun i => b i.succ)
      (fun i => c i.succ) (s 0) (fun i => s i.succ)

theorem manuscript_sumFn_scale (q : Int) (n : Nat) (f : Fin n → Int) :
    sumFn n (fun i => q*f i)=q*sumFn n f := by
  induction n with
  | zero => simp [sumFn]
  | succ n ih =>
    simp only [sumFn,List.ofFn_succ,List.sum_cons]
    change q*f 0+sumFn n (fun i => q*f i.succ)=
      q*(f 0+sumFn n (fun i => f i.succ))
    rw [ih,Int.mul_add]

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

theorem binary_affine_wire_coefficient {total : Nat} (B : Nat)
    (embed : Fin B → Fin total) (query : Fin total) :
    affineWireCoefficient (binaryAffine B embed) query=
      sumFn B (fun digit => if embed digit=query then (2 : Int)^digit.val else 0) := by
  induction B with
  | zero => rfl
  | succ B ih =>
    change (if embed 0=query then 1 else 0)+
      affineWireCoefficient (affineScale 2 (binaryAffine B (fun i => embed i.succ))) query=_
    rw [affine_wire_coefficient_scale,ih]
    simp only [sumFn,List.ofFn_succ,List.sum_cons,Fin.val_zero,Int.pow_zero]
    change (if embed 0=query then 1 else 0)+
      2*sumFn B (fun digit => if embed digit.succ=query then (2 : Int)^digit.val else 0)=
      (if embed 0=query then 1 else 0)+
      sumFn B (fun digit => if embed digit.succ=query then (2 : Int)^(digit.val+1) else 0)
    rw [←manuscript_sumFn_scale]
    congr 1
    apply sumFn_congr
    intro digit
    by_cases h : embed digit.succ=query
    · simp only [h,↓reduceIte,Int.pow_succ]
      rw [Int.mul_comm]
    · simp [h]

theorem addition_sum_next_indicator (blocks : Nat) (stage : Fin blocks) :
    sumFn blocks (fun row => if row.val=stage.val+1 then (1 : Int) else 0)=
      if stage.val+1<blocks then 1 else 0 := by
  by_cases h : stage.val+1<blocks
  · let next : Fin blocks := ⟨stage.val+1,h⟩
    have he : (fun row : Fin blocks => if row.val=stage.val+1 then (1 : Int) else 0)=
        (fun row : Fin blocks => if row=next then 1 else 0) := by
      funext row
      have hr : row.val=stage.val+1 ↔ row=next := by
        constructor
        · intro he
          apply Fin.ext
          exact he
        · intro he
          have hv:=congrArg Fin.val he
          exact hv
      simp only [hr]
    rw [he,sumFn_single]
    simp [h]
  · have he : (fun row : Fin blocks => if row.val=stage.val+1 then (1 : Int) else 0)=
        (fun _ => 0) := by
      funext row
      have hr : row.val≠stage.val+1 := by have hb:=row.isLt;omega
      simp [hr]
    rw [he,sumFn_zero]
    simp [h]

theorem compiled_affine_squares_nonnegative {n : Nat} (rows : List (Affine n))
    (x : Assignment n) : 0≤(compiledAffineSquares rows).eval x := by
  induction rows with
  | nil => simp [compiledAffineSquares,quadZero_eval]
  | cons a rows ih =>
    change 0≤(quadAdd (affineProductQubo a a) (compiledAffineSquares rows)).eval x
    rw [quadAdd_eval,affineProductQubo_correct]
    have hs : 0≤affineEval a x*affineEval a x := by
      simpa only [Int.pow_succ,Int.pow_zero,Int.one_mul] using Int.sq_nonneg (affineEval a x)
    omega

theorem compiled_affine_squares_zero_iff {n : Nat} (rows : List (Affine n))
    (x : Assignment n) :
    (compiledAffineSquares rows).eval x=0 ↔ ∀ a∈rows,affineEval a x=0 := by
  induction rows with
  | nil => simp [compiledAffineSquares,quadZero_eval]
  | cons a rows ih =>
    change (quadAdd (affineProductQubo a a) (compiledAffineSquares rows)).eval x=0 ↔
      ∀ b∈a::rows,affineEval b x=0
    rw [quadAdd_eval,affineProductQubo_correct]
    have ht := compiled_affine_squares_nonnegative rows x
    have hs : 0≤affineEval a x*affineEval a x := by
      simpa only [Int.pow_succ,Int.pow_zero,Int.one_mul] using Int.sq_nonneg (affineEval a x)
    have hz : affineEval a x*affineEval a x=0 ↔ affineEval a x=0 := by
      rw [Int.mul_eq_zero]
      omega
    constructor
    · intro h b hb
      have ha : affineEval a x=0 := hz.mp (by omega)
      have htail : (compiledAffineSquares rows).eval x=0 := by omega
      rcases List.mem_cons.mp hb with he|hm
      · subst b;exact ha
      · exact ih.mp htail b hm
    · intro h
      have ha:=h a (by simp)
      have htail:=(ih.mpr (fun b hb => h b (by simp [hb])))
      rw [ha,htail]
      rfl

theorem additionIncomingValue._proof_2 (blocks : Nat) (stage : Fin blocks)
    (_h : 0 < stage.val) : stage.val - 1 < blocks := by
  have hs := stage.isLt
  omega

def additionCarryBefore {n : Nat} (cin : Int) (s : Fin n → Int) (stage : Fin n) : Int :=
  if h : 0<stage.val then s ⟨stage.val-1,additionIncomingValue._proof_2 n stage h⟩ else cin

theorem addition_carry_before_zero {n : Nat} (cin : Int) (s : Fin (n+1) → Int) :
    additionCarryBefore cin s 0=cin := by simp [additionCarryBefore]

theorem addition_carry_before_succ {n : Nat} (cin : Int) (s : Fin (n+1) → Int)
    (stage : Fin n) :
    additionCarryBefore cin s stage.succ=s stage.castSucc := by
  unfold additionCarryBefore
  split
  · apply congrArg s
    apply Fin.ext
    change stage.val+1-1=stage.val
    omega
  · next h => have hs : stage.succ.val=stage.val+1 := rfl;omega

theorem addition_carry_before_tail {n : Nat} (s : Fin (n+1) → Int) (stage : Fin n) :
    additionCarryBefore (s 0) (fun i => s i.succ) stage=s stage.castSucc := by
  unfold additionCarryBefore
  split
  · next h =>
    apply congrArg s
    apply Fin.ext
    change (stage.val-1)+1=stage.val
    omega
  · next h =>
    have he : stage.castSucc=(0 : Fin (n+1)) := by
      apply Fin.ext
      change stage.val=0
      omega
    rw [he]

theorem manuscript_carry_rows_iff_all_indices (q : Int) (n : Nat)
    (a b c s : Fin n → Int) (cin : Int) :
    manuscriptCarryRows q n a b c cin s ↔
      ∀ stage,a stage+b stage-c stage+additionCarryBefore cin s stage-q*s stage=0 := by
  induction n generalizing cin with
  | zero => simp [manuscriptCarryRows]
  | succ n ih =>
    have ihTail := ih (fun i => a i.succ) (fun i => b i.succ)
      (fun i => c i.succ) (fun i => s i.succ) (s 0)
    constructor
    · rintro ⟨head,tail⟩ stage
      refine Fin.cases ?_ ?_ stage
      · simpa only [addition_carry_before_zero] using head
      · intro j
        have ht := ihTail.mp tail j
        rw [addition_carry_before_tail] at ht
        rw [addition_carry_before_succ]
        exact ht
    · intro h
      refine ⟨?_,ihTail.mpr ?_⟩
      · have hh:=h 0
        simpa only [addition_carry_before_zero] using hh
      · intro j
        have ht:=h j.succ
        rw [addition_carry_before_succ] at ht
        rw [addition_carry_before_tail]
        exact ht

def fourAdditionPrimaryIndex (B blocks : Nat) (tag : Fin 5)
    (stage : Fin blocks) (digit : Fin B) : Fin (5*blocks*B+2*blocks) :=
  inputIndex (5*blocks*B) (2*blocks)
    (additionPairIndex (additionPairIndex tag stage) digit)

def fourAdditionCarryIndex (B blocks : Nat) (stage : Fin blocks) (j : Fin 2) :
    Fin (5*blocks*B+2*blocks) :=
  auxIndex (5*blocks*B) (2*blocks)
    ⟨j.val+2*stage.val,by have hj:=j.isLt;have hs:=stage.isLt;omega⟩

theorem four_addition_primary_ne_carry (B blocks : Nat) (tag : Fin 5)
    (row stage : Fin blocks) (digit : Fin B) (j : Fin 2) :
    fourAdditionPrimaryIndex B blocks tag row digit≠fourAdditionCarryIndex B blocks stage j := by
  intro h
  have hv:=congrArg Fin.val h
  have hb:=(additionPairIndex (additionPairIndex tag row) digit).isLt
  change (additionPairIndex (additionPairIndex tag row) digit).val=
    5*blocks*B+(j.val+2*stage.val) at hv
  omega

theorem four_addition_carry_index_eq_iff (B blocks : Nat)
    (row stage : Fin blocks) (j k : Fin 2) :
    fourAdditionCarryIndex B blocks row j=fourAdditionCarryIndex B blocks stage k ↔
      row=stage ∧ j=k := by
  constructor
  · intro h
    have hv:=congrArg Fin.val h
    change 5*blocks*B+(j.val+2*row.val)=5*blocks*B+(k.val+2*stage.val) at hv
    have hj:=j.isLt;have hk:=k.isLt
    exact ⟨Fin.ext (by omega),Fin.ext (by omega)⟩
  · rintro ⟨rfl,rfl⟩;rfl

def fourAdditionPrimaryAffine (B blocks : Nat) (tag : Fin 5) (stage : Fin blocks) :
    Affine (5*blocks*B+2*blocks) :=
  binaryAffine B (fourAdditionPrimaryIndex B blocks tag stage)

def fourAdditionCarryOutAffine (B blocks : Nat) (stage : Fin blocks) :
    Affine (5*blocks*B+2*blocks) :=
  [.linear (-((2 : Int)^B)) (fourAdditionCarryIndex B blocks stage 0),
   .linear (-2*((2 : Int)^B)) (fourAdditionCarryIndex B blocks stage 1)]

theorem fourAdditionCarryInAffine._proof_2 (blocks : Nat) (stage : Fin blocks)
    (_h : 0 < stage.val) : stage.val - 1 < blocks := by
  have hs := stage.isLt
  omega

def fourAdditionCarryInAffine (B blocks : Nat) (stage : Fin blocks) :
    Affine (5*blocks*B+2*blocks) :=
  if h : 0<stage.val then
    let prev : Fin blocks := ⟨stage.val-1,fourAdditionCarryInAffine._proof_2 blocks stage h⟩
    [.linear 1 (fourAdditionCarryIndex B blocks prev 0),
     .linear 2 (fourAdditionCarryIndex B blocks prev 1)]
  else []

def fourAdditionBlockAffine (B blocks : Nat) (stage : Fin blocks) :
    Affine (5*blocks*B+2*blocks) :=
  fourAdditionPrimaryAffine B blocks 0 stage ++
  fourAdditionPrimaryAffine B blocks 1 stage ++
  fourAdditionPrimaryAffine B blocks 2 stage ++
  fourAdditionPrimaryAffine B blocks 3 stage ++
  affineScale (-1) (fourAdditionPrimaryAffine B blocks 4 stage) ++
  fourAdditionCarryInAffine B blocks stage ++ fourAdditionCarryOutAffine B blocks stage

def fourAdditionFullQubo (B blocks : Nat) : Quadratic (5*blocks*B+2*blocks) :=
  compiledAffineSquares (List.ofFn (fourAdditionBlockAffine B blocks))

theorem four_addition_block_scalar_constant (B blocks : Nat) (stage : Fin blocks) :
    affineScalarConstant (fourAdditionBlockAffine B blocks stage)=0 := by
  simp only [fourAdditionBlockAffine,affine_scalar_constant_append,affine_scalar_constant_scale,
    fourAdditionPrimaryAffine,binary_affine_scalar_constant,Int.mul_zero,Int.add_zero]
  unfold fourAdditionCarryInAffine fourAdditionCarryOutAffine
  split <;> rfl

theorem four_addition_rows_zero_constant (B blocks : Nat) :
    ∀ row∈List.ofFn (fourAdditionBlockAffine B blocks),affineScalarConstant row=0 := by
  intro row hrow
  obtain ⟨stage,hstage⟩:=List.mem_ofFn.mp hrow
  subst row
  exact four_addition_block_scalar_constant B blocks stage

theorem four_addition_primary_carry_coefficient (B blocks : Nat)
    (tag : Fin 5) (row stage : Fin blocks) (j : Fin 2) :
    affineWireCoefficient (fourAdditionPrimaryAffine B blocks tag row)
      (fourAdditionCarryIndex B blocks stage j)=0 := by
  simp [fourAdditionPrimaryAffine,binary_affine_wire_coefficient,
    four_addition_primary_ne_carry,sumFn_zero]

theorem four_addition_out_high_coefficient (B blocks : Nat) (row stage : Fin blocks) :
    affineWireCoefficient (fourAdditionCarryOutAffine B blocks row)
      (fourAdditionCarryIndex B blocks stage 1)=
      if row=stage then -2*((2 : Int)^B) else 0 := by
  simp [fourAdditionCarryOutAffine,affineWireCoefficient,linearWireCoefficient,
    linearScalarConstant.match_1,four_addition_carry_index_eq_iff]

theorem four_addition_in_high_coefficient (B blocks : Nat) (row stage : Fin blocks) :
    affineWireCoefficient (fourAdditionCarryInAffine B blocks row)
      (fourAdditionCarryIndex B blocks stage 1)=
      if stage.val+1=row.val then 2 else 0 := by
  unfold fourAdditionCarryInAffine
  split
  · next h =>
    simp only [affineWireCoefficient,List.map_cons,List.map_nil,List.sum_cons,
      List.sum_nil,Int.add_zero,linearWireCoefficient,linearScalarConstant.match_1,
      four_addition_carry_index_eq_iff]
    have hc : (⟨row.val-1,by have hs:=row.isLt;omega⟩ : Fin blocks)=stage ↔
        stage.val+1=row.val := by
      constructor
      · intro he;have hv:=congrArg Fin.val he;change row.val-1=stage.val at hv;omega
      · intro he;apply Fin.ext;change row.val-1=stage.val;omega
    simp [hc]
  · next h =>
    have hn : stage.val+1≠row.val := by omega
    simp [affineWireCoefficient,hn]

theorem four_addition_block_high_coefficient (B blocks : Nat) (row stage : Fin blocks) :
    affineWireCoefficient (fourAdditionBlockAffine B blocks row)
      (fourAdditionCarryIndex B blocks stage 1)=
      (if row=stage then -2*((2 : Int)^B) else 0)+
      (if stage.val+1=row.val then 2 else 0) := by
  simp only [fourAdditionBlockAffine,affine_wire_coefficient_append,affine_wire_coefficient_scale,
    four_addition_primary_carry_coefficient,four_addition_in_high_coefficient,
    four_addition_out_high_coefficient,Int.mul_zero,Int.zero_add]
  rw [Int.add_comm]

theorem four_addition_high_column_square (B blocks : Nat) (row stage : Fin blocks) :
    affineWireCoefficient (fourAdditionBlockAffine B blocks row)
      (fourAdditionCarryIndex B blocks stage 1)*
    affineWireCoefficient (fourAdditionBlockAffine B blocks row)
      (fourAdditionCarryIndex B blocks stage 1)=
      (if row=stage then 4*(((2 : Int)^B)*((2 : Int)^B)) else 0)+
      (if row.val=stage.val+1 then 4 else 0) := by
  rw [four_addition_block_high_coefficient]
  by_cases he : row=stage
  · subst row
    have hn : stage.val+1≠stage.val := by omega
    have hn' : stage.val≠stage.val+1 := by omega
    simp only [hn,hn',↓reduceIte,Int.add_zero]
    rw [Int.mul_assoc,Int.mul_left_comm ((2 : Int)^B) (-2),←Int.mul_assoc]
    rfl
  · by_cases hn : stage.val+1=row.val
    · simp [he,hn]
    · have hn' : row.val≠stage.val+1 := fun h=>hn h.symm
      simp [he,hn,hn']

theorem four_addition_full_qubo_high_carry_linear (B blocks : Nat) (stage : Fin blocks) :
    (fourAdditionFullQubo B blocks).linear (fourAdditionCarryIndex B blocks stage 1)=
      4*(((2 : Int)^B)*((2 : Int)^B)+(if stage.val+1<blocks then 1 else 0)) := by
  rw [fourAdditionFullQubo,compiled_affine_squares_linear _ (four_addition_rows_zero_constant B blocks)]
  simp only [List.map_ofFn]
  change sumFn blocks (fun row=>
    affineWireCoefficient (fourAdditionBlockAffine B blocks row) (fourAdditionCarryIndex B blocks stage 1)*
    affineWireCoefficient (fourAdditionBlockAffine B blocks row) (fourAdditionCarryIndex B blocks stage 1))=_
  simp only [four_addition_high_column_square]
  rw [sumFn_add,sumFn_single]
  have he : (fun row : Fin blocks=>if row.val=stage.val+1 then (4 : Int) else 0)=
      (fun row=>4*(if row.val=stage.val+1 then 1 else 0)) := by
    funext row;split <;> rfl
  rw [he,manuscript_sumFn_scale,addition_sum_next_indicator]
  rw [Int.mul_add]

theorem four_addition_full_qubo_coefficient_lower_witness (B blocks : Nat) (hn : 0<blocks) :
    ∃ i : Fin (5*blocks*B+2*blocks),
      ((fourAdditionFullQubo B blocks).linear i).natAbs=2^(2*B+2) := by
  let stage : Fin blocks := ⟨blocks-1,by omega⟩
  refine ⟨fourAdditionCarryIndex B blocks stage 1,?_⟩
  rw [four_addition_full_qubo_high_carry_linear]
  have hf : ¬stage.val+1<blocks := by dsimp [stage];omega
  simp only [hf,↓reduceIte,Int.add_zero,Int.natAbs_mul,Int.natAbs_pow]
  rw [show 2*B+2=B+B+2 by omega,Nat.pow_add,Nat.pow_add]
  change 4*(2^B*2^B)=2^B*2^B*4
  exact Nat.mul_comm _ _

def fourAdditionWordValue (B blocks : Nat) (x : Assignment (5*blocks*B+2*blocks))
    (tag : Fin 5) (stage : Fin blocks) : Int :=
  (binaryValue B (fun digit=>x (fourAdditionPrimaryIndex B blocks tag stage digit)) : Int)

def fourAdditionCarryValue (B blocks : Nat) (x : Assignment (5*blocks*B+2*blocks))
    (stage : Fin blocks) : Int :=
  bit (x (fourAdditionCarryIndex B blocks stage 0))+2*bit (x (fourAdditionCarryIndex B blocks stage 1))

def fourAdditionResidual (B blocks : Nat) (x : Assignment (5*blocks*B+2*blocks))
    (stage : Fin blocks) : Int :=
  (fourAdditionWordValue B blocks x 0 stage+fourAdditionWordValue B blocks x 1 stage)+
  (fourAdditionWordValue B blocks x 2 stage+fourAdditionWordValue B blocks x 3 stage)-
  fourAdditionWordValue B blocks x 4 stage+
  additionCarryBefore 0 (fourAdditionCarryValue B blocks x) stage-
  (2 : Int)^B*fourAdditionCarryValue B blocks x stage

theorem four_addition_primary_affine_eval (B blocks : Nat) (tag : Fin 5) (stage : Fin blocks)
    (x : Assignment (5*blocks*B+2*blocks)) :
    affineEval (fourAdditionPrimaryAffine B blocks tag stage) x=fourAdditionWordValue B blocks x tag stage :=
  binaryAffine_correct _ _ _

theorem four_addition_out_affine_eval (B blocks : Nat) (stage : Fin blocks)
    (x : Assignment (5*blocks*B+2*blocks)) :
    affineEval (fourAdditionCarryOutAffine B blocks stage) x=
      -((2 : Int)^B)*fourAdditionCarryValue B blocks x stage := by
  simp only [fourAdditionCarryOutAffine,fourAdditionCarryValue,affineEval,
    List.map_cons,List.map_nil,List.sum_cons,List.sum_nil,linearTermEval]
  simp only [Int.add_zero,Int.mul_add,Int.neg_mul,Int.mul_assoc,
    Int.mul_left_comm ((2 : Int)^B) 2]

theorem four_addition_in_affine_eval (B blocks : Nat) (stage : Fin blocks)
    (x : Assignment (5*blocks*B+2*blocks)) :
    affineEval (fourAdditionCarryInAffine B blocks stage) x=
      additionCarryBefore 0 (fourAdditionCarryValue B blocks x) stage := by
  unfold fourAdditionCarryInAffine additionCarryBefore
  split <;> simp [fourAdditionCarryValue,affineEval,linearTermEval]

theorem four_addition_block_affine_eval (B blocks : Nat) (stage : Fin blocks)
    (x : Assignment (5*blocks*B+2*blocks)) :
    affineEval (fourAdditionBlockAffine B blocks stage) x=fourAdditionResidual B blocks x stage := by
  simp only [fourAdditionBlockAffine,affineEval_append,affineScale_eval,
    four_addition_primary_affine_eval,four_addition_in_affine_eval,four_addition_out_affine_eval,
    fourAdditionResidual]
  simp only [Int.sub_eq_add_neg,Int.neg_mul,Int.one_mul,Int.add_assoc]

theorem four_addition_full_qubo_zero_iff_manuscript_rows (B blocks : Nat)
    (x : Assignment (5*blocks*B+2*blocks)) :
    (fourAdditionFullQubo B blocks).eval x=0 ↔
      manuscriptCarryRows ((2 : Int)^B) blocks
        (fun i=>fourAdditionWordValue B blocks x 0 i+fourAdditionWordValue B blocks x 1 i)
        (fun i=>fourAdditionWordValue B blocks x 2 i+fourAdditionWordValue B blocks x 3 i)
        (fourAdditionWordValue B blocks x 4) 0 (fourAdditionCarryValue B blocks x) := by
  rw [fourAdditionFullQubo,compiled_affine_squares_zero_iff,manuscript_carry_rows_iff_all_indices]
  constructor
  · intro h stage
    have hs:=h (fourAdditionBlockAffine B blocks stage) (List.mem_ofFn.mpr ⟨stage,rfl⟩)
    rw [four_addition_block_affine_eval] at hs
    exact hs
  · intro h row hrow
    obtain ⟨stage,hstage⟩:=List.mem_ofFn.mp hrow
    subst row
    rw [four_addition_block_affine_eval]
    exact h stage

end CryptoQUBO
