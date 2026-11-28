module
public import Std

/-! Corrected Eq. 47 at arbitrary radix, and the integer QUBO obtained by
compiling the squared carry residuals for bit-encoded blocks. Each block
has one Boolean carry. The initial carry is zero and the final carry is
unrestricted in the modular relation. -/
@[expose] public section
set_option autoImplicit false
set_option Elab.async false

namespace CryptoQUBO

def bit (b : Bool) : Int := if b then 1 else 0

abbrev Assignment (n : Nat) := Fin n → Bool

/-- An explicitly quadratic integer polynomial, in upper-triangular coefficient order. -/
structure Quadratic (n : Nat) where
  constant : Int
  linear : Fin n → Int
  pair : Fin n → Fin n → Int

def Quadratic.eval {n : Nat} (q : Quadratic n) (x : Assignment n) : Int :=
  q.constant + (List.ofFn fun i => q.linear i * bit (x i)).sum +
    (List.ofFn fun i => (List.ofFn fun j =>
      if i.val < j.val then q.pair i j * bit (x i) * bit (x j) else 0).sum).sum

def Nonnegative {X A : Type} (energy : X → A → Int) : Prop :=
  ∀ x a, 0 ≤ energy x a

/-- SAT semantics: nonnegative everywhere and a zero witness exactly on satisfying inputs. -/
structure Encodes {X A : Type} (energy : X → A → Int) (relation : X → Prop) : Prop where
  nonnegative : Nonnegative energy
  zero_iff : ∀ x, (∃ a, energy x a = 0) ↔ relation x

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

/-- Full explicit upper-triangular coefficients, including diagonal folding. -/
def affineProductQubo {n : Nat} (a b : Affine n) : Quadratic n :=
  termsCompile (affineProduct a b)

theorem affineProductQubo_correct {n : Nat} (a b : Affine n) (x : Assignment n) :
    (affineProductQubo a b).eval x = affineEval a x * affineEval b x := by
  rw [affineProductQubo, termsCompile_correct, affineProduct_eval]

def compiledAffineSquares {n : Nat} : List (Affine n) → Quadratic n
  | [] => quadZero n
  | a::as => quadAdd (affineProductQubo a a) (compiledAffineSquares as)

theorem compiled_affine_squares_eval {n : Nat} (rows : List (Affine n)) (x : Assignment n) :
    (compiledAffineSquares rows).eval x=
      (rows.map (fun a => affineEval a x*affineEval a x)).sum := by
  induction rows with
  | nil => simp [compiledAffineSquares,quadZero_eval]
  | cons a rows ih =>
    simp only [compiledAffineSquares,quadAdd_eval,affineProductQubo_correct,
      List.map_cons,List.sum_cons,ih]

def natBit (b : Bool) : Nat := if b then 1 else 0

/-- Little-endian ordinary binary weights, evaluated on exactly `width` Booleans. -/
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

def additionPairIndex {m n : Nat} (i : Fin m) (j : Fin n) : Fin (m*n) :=
  ⟨j.val+n*i.val,by
    have hm := Nat.mul_le_mul_left n (Nat.succ_le_of_lt i.isLt)
    simp only [Nat.mul_succ] at hm
    have hj := j.isLt
    have hc : n*m=m*n := Nat.mul_comm _ _
    omega⟩

inductive AdditionWire (B blocks : Nat) where
  | primary (tag : Fin 3) (stage : Fin blocks) (digit : Fin B)
  | carry (stage : Fin blocks)
deriving DecidableEq, Repr

def additionWireEncode {B blocks : Nat} :
    AdditionWire B blocks → Fin (3*blocks*B+blocks)
  | .primary tag stage digit =>
    inputIndex (3*blocks*B) blocks (additionPairIndex (additionPairIndex tag stage) digit)
  | .carry stage => auxIndex (3*blocks*B) blocks stage

def additionPrimaryAffine (B blocks : Nat) (tag : Fin 3) (stage : Fin blocks) :
    Affine (3*blocks*B+blocks) :=
  binaryAffine B (fun digit => additionWireEncode (.primary tag stage digit))

def additionCarryOutAffine (B blocks : Nat) (stage : Fin blocks) :
    Affine (3*blocks*B+blocks) :=
  [.linear (-((2 : Int)^B)) (additionWireEncode (.carry stage))]

def additionCarryInAffine (B blocks : Nat) (stage : Fin blocks) :
    Affine (3*blocks*B+blocks) :=
  if h : 0<stage.val then
    [.linear 1 (additionWireEncode (.carry ⟨stage.val-1,by have hs:=stage.isLt;omega⟩))]
  else []

def additionBlockAffine (B blocks : Nat) (stage : Fin blocks) :
    Affine (3*blocks*B+blocks) :=
  additionPrimaryAffine B blocks 0 stage ++
  additionPrimaryAffine B blocks 1 stage ++
  affineScale (-1) (additionPrimaryAffine B blocks 2 stage) ++
  additionCarryInAffine B blocks stage ++ additionCarryOutAffine B blocks stage

/-- Sum the squared carry residuals in upper-triangular integer coefficients. Primary words precede the one-bit outgoing carries. -/
def additionFullQubo (B blocks : Nat) : Quadratic (3*blocks*B+blocks) :=
  compiledAffineSquares (List.ofFn (additionBlockAffine B blocks))

def additionWordValue (B blocks : Nat) (x : Assignment (3*blocks*B+blocks))
    (tag : Fin 3) (stage : Fin blocks) : Int :=
  (binaryValue B (fun digit => x (additionWireEncode (.primary tag stage digit))) : Int)

def additionCarryValue (B blocks : Nat) (x : Assignment (3*blocks*B+blocks))
    (stage : Fin blocks) : Int := bit (x (additionWireEncode (.carry stage)))

theorem additionIncomingValue._proof_2 (blocks : Nat) (stage : Fin blocks)
    (_h : 0 < stage.val) : stage.val - 1 < blocks := by
  have hs := stage.isLt
  omega

def additionIncomingValue (B blocks : Nat) (x : Assignment (3*blocks*B+blocks))
    (stage : Fin blocks) : Int :=
  if h : 0<stage.val then
    bit (x (additionWireEncode (.carry ⟨stage.val-1,additionIncomingValue._proof_2 blocks stage h⟩)))
  else 0

theorem additionResidual._proof_1 :
    @NeZero Nat (@Zero.ofOfNat0 Nat (instOfNatNat (nat_lit 0))) (2 + 1) := ⟨by decide⟩

/-- The two input words minus the output word, plus the incoming carry, minus the radix times the outgoing carry. -/
def additionResidual (B blocks : Nat) (x : Assignment (3*blocks*B+blocks))
    (stage : Fin blocks) : Int :=
  additionWordValue B blocks x (@OfNat.ofNat (Fin 3) (nat_lit 0) (@Fin.instOfNat 3 additionResidual._proof_1 (nat_lit 0))) stage +
    additionWordValue B blocks x (@OfNat.ofNat (Fin 3) (nat_lit 1) (@Fin.instOfNat 3 additionResidual._proof_1 (nat_lit 1))) stage-
    additionWordValue B blocks x (@OfNat.ofNat (Fin 3) (nat_lit 2) (@Fin.instOfNat 3 additionResidual._proof_1 (nat_lit 2))) stage +
    additionIncomingValue B blocks x stage -
    (2 : Int)^B*additionCarryValue B blocks x stage

theorem addition_primary_affine_eval (B blocks : Nat)
    (tag : Fin 3) (stage : Fin blocks) (x : Assignment (3*blocks*B+blocks)) :
    affineEval (additionPrimaryAffine B blocks tag stage) x=
      additionWordValue B blocks x tag stage := by
  exact binaryAffine_correct _ _ _

theorem addition_carry_out_affine_eval (B blocks : Nat) (stage : Fin blocks)
    (x : Assignment (3*blocks*B+blocks)) :
    affineEval (additionCarryOutAffine B blocks stage) x=
      -((2 : Int)^B)*additionCarryValue B blocks x stage := by
  simp [additionCarryOutAffine,additionCarryValue,affineEval,linearTermEval]

theorem addition_carry_in_affine_eval (B blocks : Nat) (stage : Fin blocks)
    (x : Assignment (3*blocks*B+blocks)) :
    affineEval (additionCarryInAffine B blocks stage) x=
      additionIncomingValue B blocks x stage := by
  unfold additionCarryInAffine additionIncomingValue
  split <;> simp [affineEval,linearTermEval]

theorem addition_block_affine_eval (B blocks : Nat) (stage : Fin blocks)
    (x : Assignment (3*blocks*B+blocks)) :
    affineEval (additionBlockAffine B blocks stage) x=additionResidual B blocks x stage := by
  simp only [additionBlockAffine,affineEval_append,affineScale_eval,
    addition_primary_affine_eval,addition_carry_in_affine_eval,
    addition_carry_out_affine_eval,additionResidual,Int.neg_mul,Int.one_mul,
    Int.sub_eq_add_neg,Int.add_assoc]

theorem addition_full_qubo_eval (B blocks : Nat)
    (x : Assignment (3*blocks*B+blocks)) :
    (additionFullQubo B blocks).eval x=
      sumFn blocks (fun stage => additionResidual B blocks x stage*
        additionResidual B blocks x stage) := by
  rw [additionFullQubo,compiled_affine_squares_eval]
  simp only [List.map_ofFn]
  change sumFn blocks (fun stage => affineEval (additionBlockAffine B blocks stage) x*
    affineEval (additionBlockAffine B blocks stage) x)=_
  apply sumFn_congr
  intro stage
  rw [addition_block_affine_eval]

def manuscriptRadixValue (q : Int) : (n : Nat) → (Fin n → Int) → Int
  | 0, _ => 0
  | n+1, x => x 0+q*manuscriptRadixValue q n (fun i => x i.succ)

def manuscriptCarryRows (q : Int) : (n : Nat) →
    (Fin n → Int) → (Fin n → Int) → (Fin n → Int) →
    Int → (Fin n → Int) → Prop
  | 0, _,_,_,_,_ => True
  | n+1,a,b,c,cin,s =>
    a 0+b 0-c 0+cin-q*s 0=0 ∧
    manuscriptCarryRows q n (fun i => a i.succ) (fun i => b i.succ)
      (fun i => c i.succ) (s 0) (fun i => s i.succ)

def manuscriptFinalCarry : (n : Nat) → Int → (Fin n → Int) → Int
  | 0,cin,_ => cin
  | n+1,_,s => manuscriptFinalCarry n (s 0) (fun i => s i.succ)

theorem manuscript_carry_rows_telescope (q : Int) (n : Nat)
    (a b c s : Fin n → Int) (cin : Int)
    (h : manuscriptCarryRows q n a b c cin s) :
    manuscriptRadixValue q n a+manuscriptRadixValue q n b-
      manuscriptRadixValue q n c+cin=
      q^n*manuscriptFinalCarry n cin s := by
  induction n generalizing cin with
  | zero => simp [manuscriptRadixValue,manuscriptFinalCarry]
  | succ n ih =>
    obtain ⟨head,tail⟩ := h
    have ht := ih (fun i => a i.succ) (fun i => b i.succ)
      (fun i => c i.succ) (fun i => s i.succ) (s 0) tail
    have hm := congrArg (fun v : Int => q*v) ht
    simp only [Int.mul_add,Int.mul_sub] at hm
    simp only [manuscriptRadixValue,manuscriptFinalCarry,Int.pow_succ]
    rw [Int.mul_comm (q^n) q,Int.mul_assoc]
    omega

theorem manuscript_nat_bit_cast (b : Bool) :
    (natBit b : Int)=bit b := by cases b <;> decide

theorem corrected_eq47_local_carry_complete (q a b : Nat) (hq : 1<q)
    (ha : a<q) (hb : b<q) (cin : Bool) :
    ∃ d : Fin q, ∃ cout : Bool,
      a+b+natBit cin=d.val+q*natBit cout ∧ d.val=(a+b+natBit cin)%q := by
  let total := a+b+natBit cin
  have hin : natBit cin≤1 := by cases cin <;> decide
  have ht : total<2*q := by dsimp [total]; omega
  have hdiv : total/q<2 := (Nat.div_lt_iff_lt_mul (by omega)).mpr ht
  have hcout : ∃ cout : Bool, natBit cout=total/q := by
    have hnonneg : 0≤((total/q : Nat) : Int) := Int.natCast_nonneg _
    have hv : total/q=0 ∨ total/q=1 := by omega
    rcases hv with h|h
    · exact ⟨false,by simp [natBit,h]⟩
    · exact ⟨true,by simp [natBit,h]⟩
  obtain ⟨cout,hcout⟩ := hcout
  refine ⟨⟨total%q,Nat.mod_lt _ (by omega)⟩,cout,?_,rfl⟩
  rw [hcout]
  exact (Nat.mod_add_div total q).symm

theorem corrected_eq47_all_blocks_witness (q : Nat) (hq : 1<q) (n : Nat)
    (a b : Fin n → Fin q) (cin : Bool) :
    ∃ c : Fin n → Fin q, ∃ s : Assignment n,
      manuscriptCarryRows (q : Int) n (fun i => a i) (fun i => b i)
        (fun i => c i) (bit cin) (fun i => bit (s i)) := by
  induction n generalizing cin with
  | zero => exact ⟨Fin.elim0,Fin.elim0,True.intro⟩
  | succ n ih =>
    obtain ⟨head,cout,hhead,_⟩ := corrected_eq47_local_carry_complete q
      (a 0).val (b 0).val hq (a 0).isLt (b 0).isLt cin
    obtain ⟨tail,s,htail⟩ := ih (fun i => a i.succ) (fun i => b i.succ) cout
    let result : Fin (n+1) → Fin q := Fin.cases head tail
    let carries : Assignment (n+1) := Fin.cases cout s
    refine ⟨result,carries,?_,?_⟩
    · have hh := congrArg (fun v : Nat => (v : Int)) hhead
      simp only [Int.natCast_add,Int.natCast_mul,manuscript_nat_bit_cast] at hh
      change ((a 0).val : Int)+(b 0).val-head.val+bit cin-(q : Int)*bit cout=0
      omega
    · simpa only [result,carries,Fin.cases_zero,Fin.cases_succ] using htail

/-- Sum the squared row residuals at radix `q` in low-digit-first order, feeding each outgoing carry into the next row. -/
def manuscriptCarryEnergy (q : Int) : (n : Nat) →
    (Fin n → Int) → (Fin n → Int) → (Fin n → Int) →
    Int → (Fin n → Int) → Int
  | 0,_,_,_,_,_ => 0
  | n+1,a,b,c,cin,s =>
    (a 0+b 0-c 0+cin-q*s 0)^2+
    manuscriptCarryEnergy q n (fun i => a i.succ) (fun i => b i.succ)
      (fun i => c i.succ) (s 0) (fun i => s i.succ)

theorem manuscript_carry_energy_nonnegative (q : Int) (n : Nat)
    (a b c s : Fin n → Int) (cin : Int) :
    0≤manuscriptCarryEnergy q n a b c cin s := by
  induction n generalizing cin with
  | zero => simp [manuscriptCarryEnergy]
  | succ n ih =>
    have ht := ih (fun i => a i.succ) (fun i => b i.succ)
      (fun i => c i.succ) (fun i => s i.succ) (s 0)
    have hh := Int.sq_nonneg (a 0+b 0-c 0+cin-q*s 0)
    simp only [manuscriptCarryEnergy]
    omega

theorem manuscript_carry_energy_zero_iff (q : Int) (n : Nat)
    (a b c s : Fin n → Int) (cin : Int) :
    manuscriptCarryEnergy q n a b c cin s=0 ↔
      manuscriptCarryRows q n a b c cin s := by
  induction n generalizing cin with
  | zero => simp [manuscriptCarryEnergy,manuscriptCarryRows]
  | succ n ih =>
    have hnonneg := manuscript_carry_energy_nonnegative q n
      (fun i => a i.succ) (fun i => b i.succ) (fun i => c i.succ)
      (fun i => s i.succ) (s 0)
    have hsquare := Int.sq_nonneg (a 0+b 0-c 0+cin-q*s 0)
    have hzero : (a 0+b 0-c 0+cin-q*s 0)^2=0 ↔
        a 0+b 0-c 0+cin-q*s 0=0 := by
      simp only [Int.pow_succ,Int.pow_zero,Int.one_mul,Int.mul_eq_zero]
      omega
    simp only [manuscriptCarryEnergy,manuscriptCarryRows]
    rw [←ih,hzero.symm]
    omega

/-- Interpret a low-digit-first vector in radix `q`. -/
def manuscriptNatRadixValue (q : Nat) : (n : Nat) → (Fin n → Nat) → Nat
  | 0,_ => 0
  | n+1,x => x 0+q*manuscriptNatRadixValue q n (fun i => x i.succ)

theorem manuscript_nat_radix_value_cast (q n : Nat) (a : Fin n → Nat) :
    (manuscriptNatRadixValue q n a : Int)=
      manuscriptRadixValue (q : Int) n (fun i => a i) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [manuscriptNatRadixValue,manuscriptRadixValue,
      Int.natCast_add,Int.natCast_mul,ih]

theorem manuscript_nat_radix_value_bound (q n : Nat)
    (a : Fin n → Nat) (ha : ∀ i, a i<q) :
    manuscriptNatRadixValue q n a<q^n := by
  induction n with
  | zero => simp [manuscriptNatRadixValue]
  | succ n ih =>
    have ht := ih (fun i => a i.succ) (fun i => ha i.succ)
    have hstep : manuscriptNatRadixValue q n (fun i => a i.succ)+1≤q^n := by omega
    have hm := Nat.mul_le_mul_left q hstep
    simp only [Nat.mul_add,Nat.mul_one] at hm
    have hh := ha 0
    simp only [manuscriptNatRadixValue,Nat.pow_succ]
    rw [Nat.mul_comm (q^n) q]
    omega

theorem manuscript_nat_radix_value_injective (q n : Nat) (hq : 0<q)
    (a b : Fin n → Fin q)
    (h : manuscriptNatRadixValue q n (fun i => a i)=
      manuscriptNatRadixValue q n (fun i => b i)) : a=b := by
  induction n with
  | zero => funext i; exact Fin.elim0 i
  | succ n ih =>
    have hh := congrArg (fun v : Nat => v%q) h
    simp only [manuscriptNatRadixValue,Nat.add_mul_mod_self_left] at hh
    rw [Nat.mod_eq_of_lt (a 0).isLt,Nat.mod_eq_of_lt (b 0).isLt] at hh
    have hhead : a 0=b 0 := Fin.ext hh
    have hm : q*manuscriptNatRadixValue q n (fun i => a i.succ)=
        q*manuscriptNatRadixValue q n (fun i => b i.succ) := by
      simp only [manuscriptNatRadixValue] at h
      omega
    have htail := ih (fun i => a i.succ) (fun i => b i.succ)
      (Nat.mul_left_cancel hq hm)
    funext i
    exact Fin.cases hhead (fun j => congrFun htail j) i

def manuscriptNatFinalCarry : (n : Nat) → Nat → (Fin n → Nat) → Nat
  | 0,cin,_ => cin
  | n+1,_,s => manuscriptNatFinalCarry n (s 0) (fun i => s i.succ)

theorem manuscript_nat_final_carry_cast (n cin : Nat) (s : Fin n → Nat) :
    (manuscriptNatFinalCarry n cin s : Int)=
      manuscriptFinalCarry n (cin : Int) (fun i => s i) := by
  induction n generalizing cin with
  | zero => rfl
  | succ n ih => exact ih (s 0) (fun i => s i.succ)

theorem manuscript_nat_carry_rows_telescope (q n : Nat) (a b c s : Fin n → Nat)
    (cin : Nat)
    (h : manuscriptCarryRows (q : Int) n (fun i => a i) (fun i => b i)
      (fun i => c i) (cin : Int) (fun i => s i)) :
    manuscriptNatRadixValue q n a+manuscriptNatRadixValue q n b+cin=
      manuscriptNatRadixValue q n c+q^n*manuscriptNatFinalCarry n cin s := by
  have ht := manuscript_carry_rows_telescope (q : Int) n
    (fun i => a i) (fun i => b i) (fun i => c i) (fun i => s i) (cin : Int) h
  rw [←manuscript_nat_radix_value_cast,←manuscript_nat_radix_value_cast,
    ←manuscript_nat_radix_value_cast,←Int.natCast_pow,
    ←manuscript_nat_final_carry_cast] at ht
  have he : ((manuscriptNatRadixValue q n a+
      manuscriptNatRadixValue q n b+cin : Nat) : Int)=
      ((manuscriptNatRadixValue q n c+q^n*manuscriptNatFinalCarry n cin s : Nat) : Int) := by
    simp only [Int.natCast_add,Int.natCast_mul]
    omega
  omega

private theorem residueOfRows (q n : Nat) (a b c : Fin n → Fin q)
    (s : Assignment n)
    (rows : manuscriptCarryRows (q : Int) n (fun i => a i) (fun i => b i)
      (fun i => c i) 0 (fun i => bit (s i))) :
    (manuscriptNatRadixValue q n (fun i => a i) +
      manuscriptNatRadixValue q n (fun i => b i)) % q^n =
        manuscriptNatRadixValue q n (fun i => c i) := by
  have natRows : manuscriptCarryRows (q : Int) n (fun i => a i) (fun i => b i)
      (fun i => c i) 0 (fun i => (natBit (s i) : Int)) := by
    simpa only [manuscript_nat_bit_cast] using rows
  have total := manuscript_nat_carry_rows_telescope q n
    (fun i => (a i).val) (fun i => (b i).val) (fun i => (c i).val)
    (fun i => natBit (s i)) 0 natRows
  have digitBound := manuscript_nat_radix_value_bound q n
    (fun i => (c i).val) (fun i => (c i).isLt)
  simpa only [Nat.add_zero, Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt digitBound]
    using congrArg (fun v : Nat => v % q^n) total

theorem corrected_eq47_full_blocks_encodes (q : Nat) (hq : 1<q) (n : Nat) :
    Encodes
      (fun (x : (Fin n → Fin q) × (Fin n → Fin q) × (Fin n → Fin q))
        (s : Assignment n) =>
        manuscriptCarryEnergy (q : Int) n (fun i => x.1 i) (fun i => x.2.1 i)
          (fun i => x.2.2 i) 0 (fun i => bit (s i)))
      (fun x => (manuscriptNatRadixValue q n (fun i => x.1 i)+
        manuscriptNatRadixValue q n (fun i => x.2.1 i))%q^n=
          manuscriptNatRadixValue q n (fun i => x.2.2 i)) := by
  constructor
  · intro x s
    exact manuscript_carry_energy_nonnegative _ _ _ _ _ _ _
  · rintro ⟨a,b,c⟩
    change (∃ s : Assignment n, manuscriptCarryEnergy (q : Int) n
        (fun i => a i) (fun i => b i) (fun i => c i) 0 (fun i => bit (s i)) = 0) ↔ _
    constructor
    · rintro ⟨s,zero⟩
      exact residueOfRows q n a b c s ((manuscript_carry_energy_zero_iff ..).mp zero)
    · intro residue
      obtain ⟨d,s,rows⟩ := corrected_eq47_all_blocks_witness q hq n a b false
      have rowsAtZero : manuscriptCarryRows (q : Int) n (fun i => a i)
          (fun i => b i) (fun i => d i) 0 (fun i => bit (s i)) := rows
      have digitEquality := (residueOfRows q n a b d s rowsAtZero).symm.trans residue
      have outputEquality := manuscript_nat_radix_value_injective q n
        (Nat.zero_lt_of_lt hq) d c digitEquality
      subst d
      exact ⟨s, (manuscript_carry_energy_zero_iff ..).mpr rowsAtZero⟩

private theorem rowSquares (n : Nat) (f : Fin n → Int) :
    0 ≤ sumFn n (fun i => f i * f i) ∧
      (sumFn n (fun i => f i * f i) = 0 ↔ ∀ i, f i = 0) := by
  induction n with
  | zero =>
    simp [sumFn]
  | succ n ih =>
    obtain ⟨tailNonneg,tailZero⟩ := ih (fun i => f i.succ)
    have headNonneg : 0 ≤ f 0 * f 0 := by
      simpa only [Int.pow_succ, Int.pow_zero, Int.one_mul] using Int.sq_nonneg (f 0)
    simp only [sumFn, List.ofFn_succ, List.sum_cons]
    change 0 ≤ f 0 * f 0 + sumFn n (fun i => f i.succ * f i.succ) ∧
      (f 0 * f 0 + sumFn n (fun i => f i.succ * f i.succ) = 0 ↔ ∀ i, f i = 0)
    refine ⟨Int.add_nonneg headNonneg tailNonneg, ?_⟩
    constructor
    · intro total
      have head : f 0 * f 0 = 0 := by omega
      have tail : sumFn n (fun i => f i.succ * f i.succ) = 0 := by omega
      exact Fin.cases ((Int.mul_eq_zero.mp head).elim id id) (tailZero.mp tail)
    · intro zeros
      rw [zeros 0, tailZero.mpr (fun i => zeros i.succ)]
      rfl

theorem addition_full_qubo_nonnegative (B blocks : Nat)
    (x : Assignment (3*blocks*B+blocks)) : 0≤(additionFullQubo B blocks).eval x := by
  rw [addition_full_qubo_eval]
  exact (rowSquares blocks (additionResidual B blocks x)).1

theorem addition_full_qubo_zero_iff_rows (B blocks : Nat)
    (x : Assignment (3*blocks*B+blocks)) :
    (additionFullQubo B blocks).eval x=0 ↔ ∀ stage,additionResidual B blocks x stage=0 := by
  rw [addition_full_qubo_eval]
  exact (rowSquares blocks (additionResidual B blocks x)).2

end CryptoQUBO
