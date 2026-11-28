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

def Nonnegative {X A : Type} (energy : X → A → Int) : Prop :=
  ∀ x a, 0 ≤ energy x a

structure Encodes {X A : Type} (energy : X → A → Int) (relation : X → Prop) : Prop where
  nonnegative : Nonnegative energy
  zero_iff : ∀ x, (∃ a, energy x a = 0) ↔ relation x

theorem bit_idempotent (b : Bool) : bit b * bit b = bit b := by cases b <;> decide

def natBit (b : Bool) : Nat := if b then 1 else 0

def binaryValue : (width : Nat) → Assignment width → Nat
  | 0, _ => 0
  | width + 1, x => natBit (x 0) + 2 * binaryValue width (fun i => x i.succ)

theorem power_two_positive (width : Nat) : 0 < 2 ^ width := by
  induction width with
  | zero => decide
  | succ width ih => simp only [Nat.pow_succ]; omega

theorem binaryValue_bound (width : Nat) (x : Assignment width) :
    binaryValue width x < 2 ^ width := by
  induction width with
  | zero => simp [binaryValue]
  | succ width ih =>
    have ht := ih (fun i => x i.succ)
    cases hb : x 0 <;> simp only [binaryValue, hb, natBit, Bool.false_eq_true,
      ↓reduceIte, Nat.pow_succ] <;> omega

theorem binaryValue_covers (width value : Nat) (hv : value < 2 ^ width) :
    ∃ x : Assignment width, binaryValue width x = value := by
  induction width generalizing value with
  | zero =>
    have h : value = 0 := by simpa using hv
    exact ⟨Fin.elim0, by simp [binaryValue, h]⟩
  | succ width ih =>
    have hq : value / 2 < 2 ^ width := by
      simp only [Nat.pow_succ] at hv
      omega
    obtain ⟨tail, ht⟩ := ih (value / 2) hq
    by_cases hr : value % 2 = 0
    · refine ⟨Fin.cases false tail, ?_⟩
      simp [binaryValue, natBit, ht]
      omega
    · refine ⟨Fin.cases true tail, ?_⟩
      simp [binaryValue, natBit, ht]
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

def manuscriptNatFinalCarry : (n : Nat) → Nat → (Fin n → Nat) → Nat
  | 0,cin,_ => cin
  | n+1,_,s => manuscriptNatFinalCarry n (s 0) (fun i => s i.succ)

def hashMixedModulus : (n : Nat) → (Fin n → Nat) → Nat
  | 0, _ => 1
  | n+1, q => q 0 * hashMixedModulus n (fun i => q i.succ)

def hashMixedValue : (n : Nat) → (Fin n → Nat) → (Fin n → Nat) → Nat
  | 0, _, _ => 0
  | n+1, q, a => a 0 + q 0 * hashMixedValue n (fun i => q i.succ) (fun i => a i.succ)

def hashMixedCarryRows : (n : Nat) → (Fin n → Nat) → (Fin n → Nat) →
    (Fin n → Nat) → Nat → (Fin n → Nat) → Prop
  | 0, _, _, _, _, _ => True
  | n+1, q, a, out, cin, carry =>
      a 0 + cin = out 0 + q 0 * carry 0 ∧
      hashMixedCarryRows n (fun i => q i.succ) (fun i => a i.succ)
        (fun i => out i.succ) (carry 0) (fun i => carry i.succ)

def hashMixedCarryEnergy : (n : Nat) → (Fin n → Nat) → (Fin n → Nat) →
    (Fin n → Nat) → Nat → (Fin n → Nat) → Int
  | 0, _, _, _, _, _ => 0
  | n+1, q, a, out, cin, carry =>
      (((a 0 + cin : Nat) : Int) - ((out 0 + q 0 * carry 0 : Nat) : Int))^2 +
      hashMixedCarryEnergy n (fun i => q i.succ) (fun i => a i.succ)
        (fun i => out i.succ) (carry 0) (fun i => carry i.succ)

theorem hash_mixed_value_bound (n : Nat) (q a : Fin n → Nat)
    (ha : ∀ i, a i < q i) : hashMixedValue n q a < hashMixedModulus n q := by
  induction n with
  | zero => simp [hashMixedValue, hashMixedModulus]
  | succ n ih =>
    have ht := ih (fun i => q i.succ) (fun i => a i.succ) (fun i => ha i.succ)
    have hm := Nat.mul_le_mul_left (q 0) (show hashMixedValue n
      (fun i => q i.succ) (fun i => a i.succ)+1 ≤ hashMixedModulus n (fun i => q i.succ) by omega)
    simp only [Nat.mul_add, Nat.mul_one] at hm
    have hh := ha 0
    simp only [hashMixedValue, hashMixedModulus]
    omega

theorem hash_mixed_value_injective (n : Nat) (q : Fin n → Nat) (hq : ∀ i, 0 < q i)
    (a b : (i : Fin n) → Fin (q i))
    (h : hashMixedValue n q (fun i => a i) = hashMixedValue n q (fun i => b i)) : a = b := by
  induction n with
  | zero => funext i; exact Fin.elim0 i
  | succ n ih =>
    have hh := congrArg (fun v : Nat => v % q 0) h
    simp only [hashMixedValue, Nat.add_mul_mod_self_left] at hh
    rw [Nat.mod_eq_of_lt (a 0).isLt, Nat.mod_eq_of_lt (b 0).isLt] at hh
    have hhead : a 0 = b 0 := Fin.ext hh
    have hm : q 0 * hashMixedValue n (fun i => q i.succ) (fun i => a i.succ) =
        q 0 * hashMixedValue n (fun i => q i.succ) (fun i => b i.succ) := by
      simp only [hashMixedValue] at h
      omega
    have htail := ih (fun i => q i.succ) (fun i => hq i.succ)
      (fun i => a i.succ) (fun i => b i.succ) (Nat.mul_left_cancel (hq 0) hm)
    funext i
    exact Fin.cases hhead (fun j => congrFun htail j) i

theorem hash_mixed_carry_telescope (n : Nat) (q a out carry : Fin n → Nat) (cin : Nat)
    (h : hashMixedCarryRows n q a out cin carry) :
    hashMixedValue n q a + cin = hashMixedValue n q out +
      hashMixedModulus n q * manuscriptNatFinalCarry n cin carry := by
  induction n generalizing cin with
  | zero => simp [hashMixedValue, hashMixedModulus, manuscriptNatFinalCarry]
  | succ n ih =>
    obtain ⟨head, tail⟩ := h
    have ht := ih (fun i => q i.succ) (fun i => a i.succ) (fun i => out i.succ)
      (fun i => carry i.succ) (carry 0) tail
    have hm := congrArg (fun v : Nat => q 0 * v) ht
    simp only [Nat.mul_add] at hm
    simp only [hashMixedValue, hashMixedModulus, manuscriptNatFinalCarry, Nat.mul_assoc]
    omega

theorem hash_mixed_carry_energy_nonnegative (n : Nat) (q a out carry : Fin n → Nat) (cin : Nat) :
    0 ≤ hashMixedCarryEnergy n q a out cin carry := by
  induction n generalizing cin with
  | zero => simp [hashMixedCarryEnergy]
  | succ n ih =>
    have ht := ih (fun i => q i.succ) (fun i => a i.succ) (fun i => out i.succ)
      (fun i => carry i.succ) (carry 0)
    have hh := Int.sq_nonneg (((a 0+cin : Nat) : Int)-((out 0+q 0*carry 0 : Nat) : Int))
    simp only [hashMixedCarryEnergy]
    omega

theorem hash_mixed_carry_energy_zero_iff (n : Nat) (q a out carry : Fin n → Nat) (cin : Nat) :
    hashMixedCarryEnergy n q a out cin carry = 0 ↔ hashMixedCarryRows n q a out cin carry := by
  induction n generalizing cin with
  | zero => simp [hashMixedCarryEnergy, hashMixedCarryRows]
  | succ n ih =>
    have ht := hash_mixed_carry_energy_nonnegative n (fun i => q i.succ) (fun i => a i.succ)
      (fun i => out i.succ) (fun i => carry i.succ) (carry 0)
    let d : Int := ((a 0+cin : Nat) : Int)-((out 0+q 0*carry 0 : Nat) : Int)
    have hd := Int.sq_nonneg d
    have hz : d^2=0 ↔ a 0+cin=out 0+q 0*carry 0 := by
      have hs : d^2=0 ↔ d=0 := by
        simp only [Int.pow_succ, Int.pow_zero, Int.one_mul, Int.mul_eq_zero]
        omega
      rw [hs]
      dsimp [d]
      omega
    change d^2 + _ = 0 ↔ _ ∧ _
    rw [←ih, ←hz]
    omega

def hashAdditionColumnSum : (m : Nat) → (Fin m → Nat) → Nat
  | 0, _ => 0
  | m+1, a => a 0 + hashAdditionColumnSum m (fun i => a i.succ)

theorem hash_addition_column_sum_bound (m q : Nat) (a : Fin m → Nat) (ha : ∀ i, a i < q) :
    hashAdditionColumnSum m a ≤ m*(q-1) := by
  induction m with
  | zero => simp [hashAdditionColumnSum]
  | succ m ih =>
    have ht := ih (fun i => a i.succ) (fun i => ha i.succ)
    have hh := ha 0
    simp only [hashAdditionColumnSum, Nat.succ_mul]
    omega

theorem hash_mixed_carry_witness (m n : Nat) (q a : Fin n → Nat)
    (hq : ∀ i, 0 < q i) (ha : ∀ i, a i ≤ m*(q i-1)) (cin : Nat) (hc : cin < m) :
    ∃ out : (i : Fin n) → Fin (q i), ∃ carry : Fin n → Nat,
      (∀ i, carry i < m) ∧ hashMixedCarryRows n q a (fun i => out i) cin carry := by
  induction n generalizing cin with
  | zero => exact ⟨(fun i => Fin.elim0 i), Fin.elim0, (by intro i; exact Fin.elim0 i), True.intro⟩
  | succ n ih =>
    let total := a 0+cin
    have hmul : m*(q 0-1)+m=m*q 0 := by
      have h := congrArg (fun v : Nat => m*v) (show q 0-1+1=q 0 by have h:=hq 0;omega)
      simpa only [Nat.mul_add, Nat.mul_one] using h
    have ht : total < m*q 0 := by have h:=ha 0;dsimp [total];omega
    have hdiv : total/q 0 < m := (Nat.div_lt_iff_lt_mul (hq 0)).mpr ht
    obtain ⟨tail, carries, hb, hr⟩ := ih (fun i => q i.succ) (fun i => a i.succ)
      (fun i => hq i.succ) (fun i => ha i.succ) (total/q 0) hdiv
    let out : (i : Fin (n+1)) → Fin (q i) := Fin.cases ⟨total%q 0, Nat.mod_lt _ (hq 0)⟩ tail
    let carry : Fin (n+1) → Nat := Fin.cases (total/q 0) carries
    refine ⟨out, carry, (fun i => Fin.cases hdiv (fun j => hb j) i), ?_, ?_⟩
    · change total = total%q 0+q 0*(total/q 0)
      exact (Nat.mod_add_div total (q 0)).symm
    · simpa only [out, carry, Fin.cases_zero, Fin.cases_succ] using hr

theorem hash_mixed_addition_boolean_carries (m n k : Nat) (hm : 0 < m) (hk : m ≤ 2^k)
    (q : Fin n → Nat) (hq : ∀ i, 0 < q i)
    (a : Fin m → (i : Fin n) → Fin (q i)) (out : (i : Fin n) → Fin (q i)) :
    (∃ s : Fin n → Assignment k,
      hashMixedCarryEnergy n q (fun i => hashAdditionColumnSum m (fun j => a j i))
        (fun i => out i) 0 (fun i => binaryValue k (s i)) = 0) ↔
      hashMixedValue n q (fun i => hashAdditionColumnSum m (fun j => a j i)) %
        hashMixedModulus n q = hashMixedValue n q (fun i => out i) := by
  have ho := hash_mixed_value_bound n q (fun i => (out i).val) (fun i => (out i).isLt)
  constructor
  · rintro ⟨s, hs⟩
    have ht := hash_mixed_carry_telescope n q _ _ _ 0
      ((hash_mixed_carry_energy_zero_iff _ _ _ _ _ _).mp hs)
    simp only [Nat.add_zero] at ht
    rw [ht, Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt ho]
  · intro hmod
    obtain ⟨actual, carry, hb, hr⟩ := hash_mixed_carry_witness m n q
      (fun i => hashAdditionColumnSum m (fun j => (a j i).val)) hq
      (fun i => hash_addition_column_sum_bound m (q i) (fun j => (a j i).val) (fun j => (a j i).isLt)) 0 hm
    have ht := hash_mixed_carry_telescope n q _ _ carry 0 hr
    simp only [Nat.add_zero] at ht
    rw [ht, Nat.add_mul_mod_self_left,
      Nat.mod_eq_of_lt (hash_mixed_value_bound n q (fun i => (actual i).val) (fun i => (actual i).isLt))] at hmod
    have same := hash_mixed_value_injective n q hq actual out hmod
    classical
    have exists_bits : ∀ i, ∃ bits : Assignment k, binaryValue k bits = carry i :=
      fun i => binaryValue_covers k (carry i) (by have h:=hb i;omega)
    let bits : Fin n → Assignment k := fun i => Classical.choose (exists_bits i)
    have bits_eq : (fun i => binaryValue k (bits i)) = carry := by
      funext i;exact Classical.choose_spec (exists_bits i)
    refine ⟨bits, ?_⟩
    rw [bits_eq]
    apply (hash_mixed_carry_energy_zero_iff _ _ _ _ _ _).mpr
    simpa only [same] using hr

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

theorem hash_mixed_binary_qubo_nonnegative {N : Nat} (m n k : Nat) (w : Fin n → Nat)
    (a : Fin m → (i : Fin n) → Fin (w i) → Fin N)
    (out : (i : Fin n) → Fin (w i) → Fin N) (carry : Fin n → Fin k → Fin N)
    (x : Assignment N) : 0 ≤ (hashMixedBinaryQubo m n k w a out carry).eval x := by
  rw [hash_mixed_binary_qubo_eval]
  exact hash_mixed_carry_energy_nonnegative _ _ _ _ _ _

def md5B6BlockWidth (i : Fin 6) : Nat := if i.val < 5 then 6 else 2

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

theorem hash_carry_assignment_pack (n k : Nat) (bits : Fin n → Assignment k) :
    ∃ s : Assignment (n*k), ∀ i j, s (additionPairIndex i j) = bits i j := by
  classical
  let ij : Fin (n*k) → Fin n × Fin k := fun p =>
    ⟨Classical.choose (addition_pair_index_surjective p),
      Classical.choose (Classical.choose_spec (addition_pair_index_surjective p))⟩
  have hp : ∀ p, additionPairIndex (ij p).1 (ij p).2 = p := fun p =>
    Classical.choose_spec (Classical.choose_spec (addition_pair_index_surjective p))
  refine ⟨fun p => bits (ij p).1 (ij p).2, ?_⟩
  intro i j
  obtain ⟨hi,hj⟩ := addition_pair_index_injective _ _ _ _ (hp (additionPairIndex i j))
  change bits (ij (additionPairIndex i j)).1 (ij (additionPairIndex i j)).2 = bits i j
  rw [hi,hj]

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

theorem hash_mixed_allocated_addition_encodes {P : Nat} (m n k : Nat)
    (hm : 0 < m) (hk : m ≤ 2^k) (w : Fin n → Nat)
    (a : Fin m → (i : Fin n) → Fin (w i) → Fin P)
    (out : (i : Fin n) → Fin (w i) → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment (n*k)) =>
      (hashMixedAllocatedQubo m n k w a out).eval (joinAssignment x s))
      (fun x => hashMixedValue n (fun i => 2^(w i))
        (fun i => hashAdditionColumnSum m (fun j => binaryValue (w i) (fun d => x (a j i d)))) %
          hashMixedModulus n (fun i => 2^(w i)) =
        hashMixedValue n (fun i => 2^(w i)) (fun i => binaryValue (w i) (fun d => x (out i d)))) := by
  refine ⟨?_, ?_⟩
  · intro x s
    exact hash_mixed_binary_qubo_nonnegative _ _ _ _ _ _ _ _
  · intro x
    have h := hash_mixed_addition_boolean_carries m n k hm hk
      (fun i => 2^(w i)) (fun i => power_two_positive (w i))
      (fun j i => ⟨binaryValue (w i) (fun d => x (a j i d)), binaryValue_bound _ _⟩)
      (fun i => ⟨binaryValue (w i) (fun d => x (out i d)), binaryValue_bound _ _⟩)
    constructor
    · rintro ⟨s,hs⟩
      apply h.mp
      exact ⟨fun i d => s (additionPairIndex i d), by
        simpa only [hash_mixed_allocated_qubo_eval] using hs⟩
    · intro hx
      obtain ⟨bits,hb⟩ := h.mpr hx
      obtain ⟨s,hs⟩ := hash_carry_assignment_pack n k bits
      refine ⟨s, ?_⟩
      simpa only [hash_mixed_allocated_qubo_eval, hs] using hb

theorem hash_mixed_power_modulus (n : Nat) (w : Fin n → Nat) :
    hashMixedModulus n (fun i => 2^(w i)) = 2^(hashTotalWidth n w) := by
  induction n with
  | zero => rfl
  | succ n ih => simp only [hashMixedModulus, hashTotalWidth, ih, Nat.pow_add]

theorem hash_mixed_value_zero (n : Nat) (q : Fin n → Nat) :
    hashMixedValue n q (fun _ => 0) = 0 := by
  induction n with
  | zero => rfl
  | succ n ih => simp only [hashMixedValue, ih, Nat.mul_zero, Nat.add_zero]

theorem hash_mixed_value_add (n : Nat) (q a b : Fin n → Nat) :
    hashMixedValue n q (fun i => a i + b i) =
      hashMixedValue n q a + hashMixedValue n q b := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [hashMixedValue, ih, Nat.mul_add]
    omega

theorem hash_mixed_value_column_sum (m n : Nat) (q : Fin n → Nat)
    (a : Fin m → Fin n → Nat) :
    hashMixedValue n q (fun i => hashAdditionColumnSum m (fun j => a j i)) =
      hashAdditionColumnSum m (fun j => hashMixedValue n q (a j)) := by
  induction m with
  | zero => exact hash_mixed_value_zero n q
  | succ m ih =>
    simp only [hashAdditionColumnSum, hash_mixed_value_add, ih]

def hashBlockWord (n : Nat) (w : Fin n → Nat) (bits : (i : Fin n) → Assignment (w i)) :
    BitVec (hashTotalWidth n w) :=
  BitVec.ofNat (hashTotalWidth n w)
    (hashMixedValue n (fun i => 2^(w i)) (fun i => binaryValue (w i) (bits i)))

theorem hash_block_word_toNat (n : Nat) (w : Fin n → Nat)
    (bits : (i : Fin n) → Assignment (w i)) :
    (hashBlockWord n w bits).toNat =
      hashMixedValue n (fun i => 2^(w i)) (fun i => binaryValue (w i) (bits i)) := by
  rw [hashBlockWord, BitVec.toNat_ofNat, Nat.mod_eq_of_lt]
  rw [←hash_mixed_power_modulus]
  exact hash_mixed_value_bound n _ _ (fun i => binaryValue_bound _ _)

def hashWordSum (W : Nat) : (m : Nat) → (Fin m → BitVec W) → BitVec W
  | 0, _ => 0
  | m+1, a => a 0 + hashWordSum W m (fun j => a j.succ)

theorem hash_word_sum_toNat (W m : Nat) (a : Fin m → BitVec W) :
    (hashWordSum W m a).toNat = hashAdditionColumnSum m (fun j => (a j).toNat) % 2^W := by
  induction m with
  | zero => simp [hashWordSum, hashAdditionColumnSum]
  | succ m ih =>
    simp only [hashWordSum, BitVec.toNat_add, ih, hashAdditionColumnSum, Nat.add_mod_mod]

theorem hash_mixed_allocated_word_sum_encodes {P : Nat} (m n k : Nat)
    (hm : 0 < m) (hk : m ≤ 2^k) (w : Fin n → Nat)
    (a : Fin m → (i : Fin n) → Fin (w i) → Fin P)
    (out : (i : Fin n) → Fin (w i) → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment (n*k)) =>
      (hashMixedAllocatedQubo m n k w a out).eval (joinAssignment x s))
      (fun x => hashWordSum (hashTotalWidth n w) m
          (fun j => hashBlockWord n w (fun i d => x (a j i d))) =
        hashBlockWord n w (fun i d => x (out i d))) := by
  have h := hash_mixed_allocated_addition_encodes m n k hm hk w a out
  refine ⟨h.nonnegative, ?_⟩
  intro x
  rw [h.zero_iff]
  constructor
  · intro hz
    apply BitVec.eq_of_toNat_eq
    simpa only [hash_word_sum_toNat, hash_block_word_toNat,
      hash_mixed_value_column_sum, hash_mixed_power_modulus] using hz
  · intro he
    have hz := congrArg BitVec.toNat he
    simpa only [hash_word_sum_toNat, hash_block_word_toNat,
      hash_mixed_value_column_sum, hash_mixed_power_modulus] using hz

def coveringSourceBits (m j : Nat) : Assignment m := fun i => Nat.testBit j i.val

theorem covering_source_bits_binary_value (m : Nat) (s : Assignment m) :
    coveringSourceBits m (binaryValue m s) = s := by
  induction m with
  | zero => funext i; exact Fin.elim0 i
  | succ m ih =>
    funext i
    refine Fin.cases ?_ (fun k => ?_) i
    · change Nat.testBit (natBit (s 0)+2*binaryValue m (fun j => s j.succ)) 0 = s 0
      cases s 0 <;> simp [Nat.testBit_zero,natBit]
    · change Nat.testBit (natBit (s 0)+2*binaryValue m (fun j => s j.succ)) (k.val+1) =
        s k.succ
      rw [Nat.testBit_add_one]
      have hquot : (natBit (s 0)+2*binaryValue m (fun j => s j.succ))/2 =
          binaryValue m (fun j => s j.succ) := by
        cases s 0 <;> simp [natBit] <;> omega
      rw [hquot]
      exact congrFun (ih (fun j => s j.succ)) k

theorem covering_binary_value_source_bits (m j : Nat) (hj : j < 2^m) :
    binaryValue m (coveringSourceBits m j) = j := by
  obtain ⟨s,hs⟩ := binaryValue_covers m j hj
  rw [← hs,covering_source_bits_binary_value]

def hashFlatWord (W : Nat) (bits : Assignment W) : BitVec W :=
  BitVec.ofNat W (binaryValue W bits)

theorem hash_binary_value_join (p q : Nat) (a : Assignment p) (b : Assignment q) :
    binaryValue (p+q) (joinAssignment a b) = binaryValue p a + 2^p * binaryValue q b := by
  let v := binaryValue p a + 2^p * binaryValue q b
  have hp := binaryValue_bound p a
  have hq := binaryValue_bound q b
  have hm := Nat.mul_le_mul_left (2^p) (show binaryValue q b+1 ≤ 2^q by omega)
  simp only [Nat.mul_add, Nat.mul_one] at hm
  have hv : v < 2^(p+q) := by
    dsimp [v]
    rw [Nat.pow_add]
    omega
  have hb : coveringSourceBits (p+q) v = joinAssignment a b := by
    funext i
    change Nat.testBit (binaryValue p a + 2^p * binaryValue q b) i.val = _
    rw [Nat.add_comm, Nat.testBit_two_pow_mul_add _ hp]
    by_cases hi : i.val < p
    · simp only [hi, ↓reduceIte, joinAssignment, ↓reduceDIte]
      exact congrFun (covering_source_bits_binary_value p a) ⟨i.val, hi⟩
    · simp only [hi, ↓reduceIte, joinAssignment, ↓reduceDIte]
      exact congrFun (covering_source_bits_binary_value q b) ⟨i.val-p, by have h := i.isLt; omega⟩
  rw [←hb, covering_binary_value_source_bits (p+q) v hv]

def hashFlattenBlocks : (n : Nat) → (w : Fin n → Nat) →
    ((i : Fin n) → Assignment (w i)) → Assignment (hashTotalWidth n w)
  | 0, _, _ => fun i => Fin.elim0 i
  | n+1, w, bits => joinAssignment (bits 0)
      (hashFlattenBlocks n (fun i => w i.succ) (fun i => bits i.succ))

theorem hash_flatten_blocks_value (n : Nat) (w : Fin n → Nat)
    (bits : (i : Fin n) → Assignment (w i)) :
    binaryValue (hashTotalWidth n w) (hashFlattenBlocks n w bits) =
      hashMixedValue n (fun i => 2^(w i)) (fun i => binaryValue (w i) (bits i)) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [hashTotalWidth, hashFlattenBlocks, hash_binary_value_join, hashMixedValue, ih]

theorem hash_block_word_flatten (n : Nat) (w : Fin n → Nat)
    (bits : (i : Fin n) → Assignment (w i)) :
    hashBlockWord n w bits = hashFlatWord (hashTotalWidth n w) (hashFlattenBlocks n w bits) := by
  apply BitVec.eq_of_toNat_eq
  rw [hash_block_word_toNat, hashFlatWord, BitVec.toNat_ofNat,
    Nat.mod_eq_of_lt (binaryValue_bound _ _), hash_flatten_blocks_value]

def hashBlockBitIndex : (n : Nat) → (w : Fin n → Nat) →
    (i : Fin n) → Fin (w i) → Fin (hashTotalWidth n w)
  | 0, _, i => Fin.elim0 i
  | n+1, w, i => Fin.cases
      (fun d => inputIndex (w 0) (hashTotalWidth n (fun j => w j.succ)) d)
      (fun j d => auxIndex (w 0) (hashTotalWidth n (fun j => w j.succ))
        (hashBlockBitIndex n (fun j => w j.succ) j d)) i

structure CompiledConstraint (n : Nat) where
  auxiliaryCount : Nat
  qubo : Quadratic (n+auxiliaryCount)
  relation : Assignment n → Prop
  certificate : Encodes
    (fun (x : Assignment n) (s : Assignment auxiliaryCount) =>
      qubo.eval (joinAssignment x s)) relation

theorem hash_block_word_of_flat_bits (n : Nat) (w : Fin n → Nat)
    (bits : Assignment (hashTotalWidth n w)) :
    hashBlockWord n w (fun i d => bits (hashBlockBitIndex n w i d)) =
      hashFlatWord (hashTotalWidth n w) bits := by
  rw [hash_block_word_flatten]
  congr 1
  induction n with
  | zero => funext i; exact Fin.elim0 i
  | succ n ih =>
    let p := w 0
    let q := hashTotalWidth n (fun j => w j.succ)
    let tail : Assignment q := fun j => bits (auxIndex p q j)
    change joinAssignment (fun j => bits (inputIndex p q j))
      (hashFlattenBlocks n (fun j => w j.succ)
        (fun i d => tail (hashBlockBitIndex n (fun j => w j.succ) i d))) = bits
    rw [ih (fun j => w j.succ) tail]
    exact join_assignment_split p q bits

def hashFlatWordAdditionConstraint {P : Nat} (m n k : Nat)
    (hm : 0 < m) (hk : m ≤ 2^k) (w : Fin n → Nat)
    (a : Fin m → Fin (hashTotalWidth n w) → Fin P)
    (out : Fin (hashTotalWidth n w) → Fin P) : CompiledConstraint P where
  auxiliaryCount := n*k
  qubo := hashMixedAllocatedQubo m n k w
    (fun j i d => a j (hashBlockBitIndex n w i d))
    (fun i d => out (hashBlockBitIndex n w i d))
  relation := fun x => hashWordSum (hashTotalWidth n w) m
    (fun j => hashFlatWord _ (fun i => x (a j i))) = hashFlatWord _ (fun i => x (out i))
  certificate := by
    have he := hash_mixed_allocated_word_sum_encodes m n k hm hk w
      (fun j i d => a j (hashBlockBitIndex n w i d))
      (fun i d => out (hashBlockBitIndex n w i d))
    refine ⟨he.nonnegative, ?_⟩
    intro x
    have hwords : ∀ j, hashBlockWord n w (fun i d => x (a j (hashBlockBitIndex n w i d))) =
        hashFlatWord _ (fun i => x (a j i)) := fun j =>
      hash_block_word_of_flat_bits n w (fun i => x (a j i))
    have hout := hash_block_word_of_flat_bits n w (fun i => x (out i))
    simpa only [hwords, hout] using he.zero_iff x

def md5WordAdditionConstraint {P : Nat} (b6 : Bool) (m k : Nat)
    (hm : 0 < m) (hk : m ≤ 2^k)
    (a : Fin m → Fin 32 → Fin P) (out : Fin 32 → Fin P) : CompiledConstraint P :=
  if b6 then hashFlatWordAdditionConstraint m 6 k hm hk md5B6BlockWidth a out
  else hashFlatWordAdditionConstraint m 32 k hm hk (fun _ => 1) a out

theorem md5_word_addition_relation {P : Nat} (b6 : Bool) (m k : Nat)
    (hm : 0 < m) (hk : m ≤ 2^k) (a : Fin m → Fin 32 → Fin P)
    (out : Fin 32 → Fin P) (x : Assignment P) :
    (md5WordAdditionConstraint b6 m k hm hk a out).relation x ↔
      hashWordSum 32 m (fun j => hashFlatWord 32 (fun i => x (a j i))) =
        hashFlatWord 32 (fun i => x (out i)) := by
  cases b6 <;> rfl

end CryptoQUBO
