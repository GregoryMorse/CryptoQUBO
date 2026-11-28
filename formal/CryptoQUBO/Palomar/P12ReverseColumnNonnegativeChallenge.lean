module
public import Std

/-! Global nonnegativity of the exact 128-bit reverse MixColumns QUBO.
The reverse layout swaps the two 32-bit primary ports of the forward
layout and preserves the 64 auxiliary positions. The forward layout
sums lifted parity squares, one for each output bit. -/

@[expose] public section
set_option autoImplicit false
set_option Elab.async false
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

theorem append_terms_eval {n : Nat} (ts us : List (QTerm n)) (x : Assignment n) :
    termsEval (ts ++ us) x = termsEval ts x + termsEval us x := by
  simp [termsEval,List.map_append,List.sum_append]

theorem flatmap_terms_eval {n : Nat} {C : Type}
    (terms : C → List (QTerm n)) (cs : List C) (x : Assignment n) :
    termsEval (cs.flatMap terms) x = (cs.map (fun c => termsEval (terms c) x)).sum := by
  induction cs with
  | nil => simp [termsEval]
  | cons c cs ih =>
    simp only [List.flatMap_cons,List.map_cons,List.sum_cons]
    rw [append_terms_eval,ih]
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

def affineDifference {n : Nat} (a b : Affine n) : Affine n := a ++ affineScale (-1) b

theorem affineDifference_eval {n : Nat} (a b : Affine n) (x : Assignment n) :
    affineEval (affineDifference a b) x = affineEval a x - affineEval b x := by
  simp [affineDifference, affineEval_append, affineScale_eval]
  omega

abbrev registerWidth (cap : Nat) : Nat := if cap = 0 then 0 else cap.log2 + 1

def populationAffine {total : Nat} : (arity : Nat) → (Fin arity → Fin total) → Affine total
  | 0, _ => []
  | arity + 1, embed => .linear 1 (embed 0) ::
      populationAffine arity (fun i => embed i.succ)

def binaryAffine {total : Nat} : (width : Nat) → (Fin width → Fin total) → Affine total
  | 0, _ => []
  | width + 1, embed => .linear 1 (embed 0) ::
      affineScale 2 (binaryAffine width (fun i => embed i.succ))

-- These named bounds retain the canonical compiler definition in the export.
theorem boundedAffine._proof_3 (cap : Nat) (i : Fin (cap + 1).log2) :
    i.val + 1 < registerWidth (cap + 1) := by simp [registerWidth]

theorem boundedAffine._proof_4 (cap : Nat) : 0 < registerWidth (cap + 1) := by
  simp [registerWidth]

def boundedAffine {total : Nat} :
    (cap : Nat) → (Fin (registerWidth cap) → Fin total) → Affine total
  | 0, _ => []
  | cap + 1, embed =>
    binaryAffine (cap + 1).log2
      (fun i => embed ⟨i.val + 1, boundedAffine._proof_3 cap i⟩) ++
    [.linear ((cap + 2 - 2 ^ (cap + 1).log2 : Nat) : Int)
      (embed ⟨0, boundedAffine._proof_4 cap⟩)]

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

def parityBitsQubo (arity cap : Nat) (offset : Int) :
    Quadratic (arity + registerWidth cap) :=
  let p := populationAffine arity (inputIndex arity (registerWidth cap))
  let t := [LTerm.constant offset] ++
    affineScale 2 (boundedAffine cap (auxIndex arity (registerWidth cap)))
  let d := affineDifference p t
  affineProductQubo d d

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

-- The canonical matchers come from different modules. Give the
-- complement matcher its original name when both are in one file.
abbrev complementTerm.match_1.{u_1} {n : Nat} (motive : QTerm n → Sort u_1)
    (x : QTerm n) (h_1 : (v : Int) → motive (.constant v))
    (h_2 : (v : Int) → (i : Fin n) → motive (.linear v i))
    (h_3 : (v : Int) → (i j : Fin n) → motive (.product v i j)) : motive x :=
  @QTerm.casesOn n (fun t => motive t) x
    (fun value => h_1 value) (fun value i => h_2 value i) (fun value i j => h_3 value i j)

def complementTerm {n : Nat} (flip : Fin n → Bool) (x : QTerm n) : List (QTerm n) :=
  complementTerm.match_1 (fun _ => List (QTerm n)) x
    (fun v => [.constant v])
    (fun v i => if flip i then [.constant v, .linear (-v) i] else [.linear v i])
    (fun v i j =>
      if flip i then
        if flip j then [.constant v, .linear (-v) i, .linear (-v) j, .product v i j]
        else [.linear v j, .product (-v) i j]
      else if flip j then [.linear v i, .product (-v) i j]
      else [.product v i j])

def complementTerms {n : Nat} (flip : Fin n → Bool) (ts : List (QTerm n)) : List (QTerm n) :=
  ts.flatMap (complementTerm flip)

theorem xor_complement_involution (x flag : Bool) :
    Bool.xor (Bool.xor x flag) flag = x := by
  cases x <;> cases flag <;> decide

theorem complement_term_eval {n : Nat} (flip : Fin n → Bool)
    (t : QTerm n) (x : Assignment n) :
    termsEval (complementTerm flip t) x =
      termEval (fun i => Bool.xor (x i) (flip i)) t := by
  cases t with
  | constant v => simp [complementTerm,complementTerm.match_1,termsEval,termEval]
  | linear v i =>
    cases hf : flip i <;> cases hx : x i <;>
      simp [complementTerm,complementTerm.match_1,termsEval,termEval,hf,hx,bit] <;> omega
  | product v i j =>
    cases hi : flip i <;> cases hj : flip j <;>
      cases hx : x i <;> cases hy : x j <;>
      simp [complementTerm,complementTerm.match_1,termsEval,termEval,hi,hj,hx,hy,bit] <;> omega

theorem complement_terms_eval {n : Nat} (flip : Fin n → Bool)
    (ts : List (QTerm n)) (x : Assignment n) :
    termsEval (complementTerms flip ts) x =
      termsEval ts (fun i => Bool.xor (x i) (flip i)) := by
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
  simp only [quadraticTermList,append_terms_eval,flatmap_terms_eval]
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

def orOutputFlags (k : Nat) : Assignment (k+1) := Fin.cases true (fun _ => false)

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

abbrev xorOutputAuxiliaryCount (k : Nat) := registerWidth (k/2)

def xorOutputQubo (k : Nat) : Quadratic ((k+1)+xorOutputAuxiliaryCount k) :=
  flipInputQubo (k+1) (xorOutputAuxiliaryCount k) (orOutputFlags k)
    (parityBitsQubo (k+1) (k/2) 1)

def quboBlockAuxIndex {m a : Nat} (block : Fin m) (i : Fin a) : Fin (a*m) :=
  ⟨a*block.val+i.val,by
    have hi := i.isLt
    have hb := Nat.mul_le_mul_left a (show block.val+1≤m by have h := block.isLt; omega)
    simp only [Nat.mul_add,Nat.mul_one] at hb
    omega⟩

theorem quboBlockWires._proof_2 {k a : Nat} (i : Fin (k + a))
    (hi : ¬ i.val < k) : i.val - k < a := by
  have hib := i.isLt
  omega

def quboBlockWires {n m k a : Nat} (wire : Fin m → Fin k → Fin n)
    (block : Fin m) : Fin (k+a) → Fin (n+a*m) :=
  fun i => if hi : i.val<k then inputIndex n (a*m) (wire block ⟨i.val,hi⟩)
    else auxIndex n (a*m) (quboBlockAuxIndex block
      ⟨i.val-k,quboBlockWires._proof_2 i hi⟩)

def quboBlockTerms {n m k a : Nat} (wire : Fin m → Fin k → Fin n)
    (q : Fin m → Quadratic (k+a)) : List (QTerm (n+a*m)) :=
  (List.finRange m).flatMap (fun block =>
    reindexTerms (quboBlockWires wire block) (quadraticTermList (q block)))

def quboBlockQubo {n m k a : Nat} (wire : Fin m → Fin k → Fin n)
    (q : Fin m → Quadratic (k+a)) : Quadratic (n+a*m) :=
  termsCompile (quboBlockTerms wire q)


private theorem xorOutputGlobalNonnegative (k : Nat)
    (z : Assignment ((k+1)+xorOutputAuxiliaryCount k)) :
    0 ≤ (xorOutputQubo k).eval z := by
  let x : Assignment (k+1) := fun i => z (inputIndex (k+1) (xorOutputAuxiliaryCount k) i)
  let s : Assignment (xorOutputAuxiliaryCount k) :=
    fun i => z (auxIndex (k+1) (xorOutputAuxiliaryCount k) i)
  have split : joinAssignment x s = z := join_assignment_split _ _ z
  rw [← split, xorOutputQubo, flip_input_qubo_eval, parityBitsQubo, affineProductQubo_correct]
  simpa only [Int.pow_succ, Int.pow_zero, Int.one_mul] using Int.sq_nonneg _

/-- Reindexing a block evaluates it on the restriction of the same
assignment to its wires. Thus even shared primary wires preserve
nonnegativity under additive assembly. -/
private theorem reindexedBlockSumNonnegative {n m k a : Nat}
    (wire : Fin m → Fin k → Fin n) (blocks : Fin m → Quadratic (k+a))
    (nonnegative : ∀ block z, 0 ≤ (blocks block).eval z)
    (z : Assignment (n+a*m)) : 0 ≤ (quboBlockQubo wire blocks).eval z := by
  rw [quboBlockQubo, termsCompile_correct, quboBlockTerms, flatmap_terms_eval]
  apply list_sum_nonnegative
  intro value member
  obtain ⟨block, _, rfl⟩ := List.mem_map.mp member
  rw [reindex_terms_eval, quadratic_term_list_eval]
  exact nonnegative block _

def quboRowWires {n m k : Nat} (lookup : Fin m → Fin k → Fin n)
    (row : Fin m) : Fin (k+1) → Fin (n+m) :=
  Fin.cases (auxIndex n m row) (fun j => inputIndex n m (lookup row j))

def quboRowQubo {n m k : Nat} (lookup : Fin m → Fin k → Fin n) :
    Quadratic ((n+m)+xorOutputAuxiliaryCount k*m) :=
  quboBlockQubo (quboRowWires lookup) (fun _ : Fin m => xorOutputQubo k)

def aesMixForwardPaddedRows (row : Fin 32) : List (Fin 32) :=
  ([[7, 8, 15, 16, 24, 0, 0], [0, 7, 8, 9, 15, 17, 25], [1, 9, 10, 18, 26, 0, 0], [2, 7, 10, 11, 15, 19, 27], [3, 7, 11, 12, 15, 20, 28], [4, 12, 13, 21, 29, 0, 0], [5, 13, 14, 22, 30, 0, 0], [6, 14, 15, 23, 31, 0, 0], [0, 15, 16, 23, 24, 0, 0], [1, 8, 15, 16, 17, 23, 25], [2, 9, 17, 18, 26, 0, 0], [3, 10, 15, 18, 19, 23, 27], [4, 11, 15, 19, 20, 23, 28], [5, 12, 20, 21, 29, 0, 0], [6, 13, 21, 22, 30, 0, 0], [7, 14, 22, 23, 31, 0, 0], [0, 8, 23, 24, 31, 0, 0], [1, 9, 16, 23, 24, 25, 31], [2, 10, 17, 25, 26, 0, 0], [3, 11, 18, 23, 26, 27, 31], [4, 12, 19, 23, 27, 28, 31], [5, 13, 20, 28, 29, 0, 0], [6, 14, 21, 29, 30, 0, 0], [7, 15, 22, 30, 31, 0, 0], [0, 7, 8, 16, 31, 0, 0], [0, 1, 7, 9, 17, 24, 31], [1, 2, 10, 18, 25, 0, 0], [2, 3, 7, 11, 19, 26, 31], [3, 4, 7, 12, 20, 27, 31], [4, 5, 13, 21, 28, 0, 0], [5, 6, 14, 22, 29, 0, 0], [6, 7, 15, 23, 30, 0, 0]] : List (List (Fin 32))).getD row.val []

def aesMixForwardPaddedInput (row : Fin 32) (j : Fin 7) : Fin 32 :=
  (aesMixForwardPaddedRows row).getD j.val 0

def aesMixForwardColumnQubo : Quadratic 128 :=
  quboRowQubo aesMixForwardPaddedInput

def aesMixReverseColumnWires (i : Fin 64) : Fin 64 :=
  if hi : i.val<32 then auxIndex 32 32 ⟨i.val,hi⟩
  else inputIndex 32 32 ⟨i.val-32,by have h := i.isLt; omega⟩

/-- Swap the input and output ports in the forward column QUBO. -/
def aesMixReverseColumnQubo : Quadratic 128 :=
  quboBlockQubo (a:=64) (fun _ : Fin 1 => aesMixReverseColumnWires)
    (fun _ : Fin 1 => aesMixForwardColumnQubo)


/-- The assembled reverse-column polynomial is nonnegative on every
assignment to the primary and auxiliary variables. -/
theorem aes_mixcolumn_reverse_column_qubo_global_nonnegative (z : Assignment 128) :
    0 ≤ aesMixReverseColumnQubo.eval z := by
  unfold aesMixReverseColumnQubo
  refine reindexedBlockSumNonnegative (a := 64) (m := 1) _ _ ?_ z
  intro _ bits
  unfold aesMixForwardColumnQubo quboRowQubo
  exact reindexedBlockSumNonnegative (a := 2) (m := 32) _ _
    (fun _ => xorOutputGlobalNonnegative 7) bits

end CryptoQUBO
