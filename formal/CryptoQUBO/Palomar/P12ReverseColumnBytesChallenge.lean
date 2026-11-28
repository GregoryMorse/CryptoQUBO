module
public import Std

/-! The byte-level encoding of inverse MixColumns.
The reverse layout swaps the two 32-bit primary ports of the forward
layout and preserves the 64 auxiliary positions. The forward layout
sums lifted parity squares, one for each output bit. -/

@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option maxRecDepth 3000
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

private theorem ofFn_sum {n : Nat} (f : Fin n → Int) : (List.ofFn f).sum = sumFn n f := rfl

theorem sumFn_zero (n : Nat) : sumFn n (fun _ => 0) = 0 := by
  induction n <;> simp_all [sumFn, List.ofFn_succ]

theorem sumFn_add (n : Nat) (f g : Fin n → Int) :
    sumFn n (fun i => f i + g i) = sumFn n f + sumFn n g := by
  induction n with
  | zero => rfl
  | succ n ih =>
    have tail := ih (fun i => f i.succ) (fun i => g i.succ)
    simp only [sumFn, List.ofFn_succ, List.sum_cons] at tail ⊢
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
  simp [Quadratic.eval, quadZero, ofFn_sum, sumFn_zero]

theorem quadAdd_eval {n : Nat} (a b : Quadratic n) (x : Assignment n) :
    (quadAdd a b).eval x = a.eval x + b.eval x := by
  have hp : ∀ i j : Fin n,
      (if i.val < j.val then (a.pair i j + b.pair i j) * bit (x i) * bit (x j) else 0) =
      (if i.val < j.val then a.pair i j * bit (x i) * bit (x j) else 0) +
      (if i.val < j.val then b.pair i j * bit (x i) * bit (x j) else 0) := by
    intro i j
    by_cases h : i.val < j.val <;> simp [h, Int.add_mul]
  simp only [Quadratic.eval, quadAdd, ofFn_sum, hp]
  simp only [Int.add_mul, sumFn_add]
  omega

def quadConstant (n : Nat) (value : Int) : Quadratic n :=
  ⟨value, fun _ => 0, fun _ _ => 0⟩

theorem quadConstant_eval (n : Nat) (value : Int) (x : Assignment n) :
    (quadConstant n value).eval x = value := by
  simp [Quadratic.eval, quadConstant, ofFn_sum, sumFn_zero]

def quadLinear {n : Nat} (value : Int) (i : Fin n) : Quadratic n :=
  ⟨0, fun j => if j = i then value else 0, fun _ _ => 0⟩

theorem quadLinear_eval {n : Nat} (value : Int) (i : Fin n) (x : Assignment n) :
    (quadLinear value i).eval x = value * bit (x i) := by
  have hl : (fun j => (if j = i then value else 0) * bit (x j)) =
      (fun j => if j = i then value * bit (x i) else 0) := by
    funext j
    by_cases h : j = i <;> simp [h]
  simp [Quadratic.eval, quadLinear, ofFn_sum, hl, sumFn_single, sumFn_zero]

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
  simp only [Quadratic.eval, quadPair, ofFn_sum, hp, hr, Int.zero_mul,
    sumFn_zero, sumFn_single, Int.zero_add]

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
    rw [append_terms_eval, affineProduct_row, ih, Int.add_mul]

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
def Nonnegative {X A : Type} (energy : X → A → Int) : Prop := ∀ x a, 0 ≤ energy x a

/-- SAT semantics: nonnegative everywhere and a zero witness exactly on satisfying inputs. -/
structure Encodes {X A : Type} (energy : X → A → Int) (relation : X → Prop) : Prop where
  nonnegative : Nonnegative energy
  zero_iff : ∀ x, (∃ a, energy x a = 0) ↔ relation x
def natBit (b : Bool) : Nat := if b then 1 else 0
def population : (arity : Nat) → Assignment arity → Nat
  | 0, _ => 0
  | arity + 1, x => natBit (x 0) + population arity (fun i => x i.succ)

def parity : (arity : Nat) → Assignment arity → Bool
  | 0, _ => false
  | arity + 1, x => Bool.xor (x 0) (parity arity (fun i => x i.succ))

theorem natBit_cast (b : Bool) : (natBit b : Int) = bit b := by
  cases b <;> rfl

theorem population_bound (arity : Nat) (x : Assignment arity) : population arity x ≤ arity := by
  induction arity with
  | zero => simp [population]
  | succ arity ih =>
    have ht := ih (fun i => x i.succ)
    cases hb : x 0 <;> simp [population, natBit, hb] <;> omega

theorem population_mod_two (arity : Nat) (x : Assignment arity) :
    population arity x % 2 = natBit (parity arity x) := by
  induction arity with
  | zero => rfl
  | succ arity ih =>
    rw [population, parity, Nat.add_mod, ih]
    cases x 0 <;> cases parity arity (fun i => x i.succ) <;> rfl
theorem populationAffine_correct {total : Nat} (arity : Nat) (embed : Fin arity → Fin total)
    (x : Assignment total) :
    affineEval (populationAffine arity embed) x =
      (population arity (fun i => x (embed i)) : Int) := by
  induction arity with
  | zero => rfl
  | succ arity ih =>
    simp only [populationAffine, affineEval, List.map_cons, List.sum_cons, linearTermEval, Int.one_mul]
    change bit (x (embed 0)) + affineEval (populationAffine arity (fun i => embed i.succ)) x =
      (natBit (x (embed 0)) : Int) + (population arity (fun i => x (embed i.succ)) : Int)
    rw [ih, natBit_cast]

private abbrev rowQubo : Quadratic 10 := xorOutputQubo 7

/-- Exact arithmetic of one width-seven XOR row, with a two-bit register
whose most significant bit is stored first. -/
private theorem rowSquare (p : Assignment 8) (w : Assignment 2) :
    rowQubo.eval (joinAssignment p w) =
      ((population 8 (clauseLiteralAssignment (orOutputFlags 7) p) : Int) -
        (1 + 2 * (bit (w 1) + 2 * bit (w 0)))) ^ 2 := by
  change (flipInputQubo 8 2 (orOutputFlags 7) (parityBitsQubo 8 3 1)).eval _ = _
  erw [flip_input_qubo_eval 8 2 (orOutputFlags 7) p (parityBitsQubo 8 3 1) w]
  let z : Assignment (8 + registerWidth 3) := joinAssignment
    (clauseLiteralAssignment (orOutputFlags 7) p) w
  let d : Affine (8 + registerWidth 3) :=
    affineDifference (populationAffine 8 (inputIndex 8 (registerWidth 3)))
      ([.constant 1] ++ affineScale 2 (boundedAffine 3 (auxIndex 8 (registerWidth 3))))
  change (affineProductQubo d d).eval z = _
  rw [affineProductQubo_correct]
  have ha : affineEval (boundedAffine 3 (auxIndex 8 (registerWidth 3))) z =
        bit (w 1) + 2 * bit (w 0) := by
    unfold boundedAffine
    erw [affineEval_append]
    change 1 * bit (joinAssignment _ w (auxIndex 8 2 1)) + (0 + 0) +
      (2 * bit (joinAssignment _ w (auxIndex 8 2 0)) + 0) = _
    simp only [joinAssignment_aux, Int.one_mul, Int.add_zero]
  unfold d
  rw [affineDifference_eval, affineEval_append, affineScale_eval, populationAffine_correct, ha]
  have hp := funext (joinAssignment_input (clauseLiteralAssignment (orOutputFlags 7) p) w)
  change (fun i => z (inputIndex 8 (registerWidth 3) i)) = _ at hp
  rw [hp, show affineEval [.constant 1] z = 1 from rfl, Int.pow_succ, Int.pow_one]

private theorem rowParity (r : Bool) (x : Assignment 7) :
    parity 8 (clauseLiteralAssignment (orOutputFlags 7) (Fin.cases r x)) =
      Bool.xor (!r) (parity 7 x) := by
  let p := clauseLiteralAssignment (orOutputFlags 7) (Fin.cases r x)
  have tail : (fun i : Fin 7 => p i.succ) = x := funext fun i => Bool.xor_false (x i)
  change Bool.xor (p 0) (parity 7 (fun i => p i.succ)) = _
  rw [tail]
  cases r <;> rfl

private theorem registerZero : ∀ n : Fin 9,
    (∃ (lo hi : Bool), ((n.val : Int) - (1 + 2 * (bit lo + 2 * bit hi))) ^ 2 = 0)
      ↔ n.val % 2 = 1 := by decide

private theorem rowZero (r : Bool) (x : Assignment 7) :
    (∃ w : Assignment 2, rowQubo.eval (joinAssignment (Fin.cases r x) w) = 0) ↔
      r = parity 7 x := by
  let p := clauseLiteralAssignment (orOutputFlags 7) (Fin.cases r x)
  let n : Fin 9 := ⟨population 8 p, Nat.lt_succ_of_le (population_bound 8 p)⟩
  have hTarget : n.val % 2 = 1 ↔ r = parity 7 x := by
    change population 8 p % 2 = 1 ↔ _
    rw [population_mod_two, rowParity]
    cases r <;> cases parity 7 x <;> decide
  constructor
  · rintro ⟨w, hw⟩
    rw [rowSquare] at hw
    exact hTarget.mp ((registerZero n).mp ⟨w 1, w 0, hw⟩)
  · intro h
    obtain ⟨lo, hi, he⟩ := (registerZero n).mpr (hTarget.mpr h)
    refine ⟨Fin.cases hi (fun _ => lo), ?_⟩
    rw [rowSquare]
    exact he
def quboBlockAuxSlice {m a : Nat} (s : Assignment (a*m)) (block : Fin m) : Assignment a :=
  fun i => s (quboBlockAuxIndex block i)

theorem qubo_block_wires_join {n m k a : Nat} (wire : Fin m → Fin k → Fin n)
    (block : Fin m) (x : Assignment n) (s : Assignment (a*m)) :
    (fun i => joinAssignment x s (quboBlockWires wire block i))=
      joinAssignment (fun i => x (wire block i)) (quboBlockAuxSlice s block) := by
  funext i
  by_cases hi : i.val<k
  · simp only [quboBlockWires,dite_eq_left hi,joinAssignment_input]
    simp only [joinAssignment,dite_eq_left hi]
  · simp only [quboBlockWires,dite_eq_right hi,joinAssignment_aux]
    simp only [joinAssignment,dite_eq_right hi,quboBlockAuxSlice]

theorem qubo_block_qubo_eval {n m k a : Nat} (wire : Fin m → Fin k → Fin n)
    (q : Fin m → Quadratic (k+a)) (x : Assignment n) (s : Assignment (a*m)) :
    (quboBlockQubo wire q).eval (joinAssignment x s)=
      ((List.finRange m).map (fun block =>
        (q block).eval (joinAssignment (fun i => x (wire block i))
          (quboBlockAuxSlice s block)))).sum := by
  rw [quboBlockQubo,termsCompile_correct,quboBlockTerms,flatmap_terms_eval]
  congr 1
  apply List.map_congr_left
  intro block _
  rw [reindex_terms_eval,qubo_block_wires_join,quadratic_term_list_eval]
theorem qubo_row_wires_join {n m k : Nat} (lookup : Fin m → Fin k → Fin n)
    (row : Fin m) (x : Assignment n) (y : Assignment m) :
    (fun i => joinAssignment x y (quboRowWires lookup row i))=
      Fin.cases (y row) (fun j => x (lookup row j)) := by
  funext i
  refine Fin.cases ?_ (fun j => ?_) i
  · simp only [quboRowWires,Fin.cases_zero,joinAssignment_aux]
  · simp only [quboRowWires,Fin.cases_succ,joinAssignment_input]
def quboRowApply {n m k : Nat} (lookup : Fin m → Fin k → Fin n)
    (x : Assignment n) : Assignment m :=
  fun row => parity k (fun j => x (lookup row j))
theorem aes_mixcolumn_reverse_wires_join (x y : Assignment 32) :
    (fun i => joinAssignment x y (aesMixReverseColumnWires i))=joinAssignment y x := by
  funext i
  by_cases hi : i.val<32
  · simp only [aesMixReverseColumnWires,dite_eq_left hi]
    rw [joinAssignment_aux]
    simp only [joinAssignment,dite_eq_left hi]
  · simp only [aesMixReverseColumnWires,dite_eq_right hi]
    rw [joinAssignment_input]
    simp only [joinAssignment,dite_eq_right hi]

theorem aes_mixcolumn_reverse_column_qubo_eval (x y : Assignment 32) (s : Assignment 64) :
    aesMixReverseColumnQubo.eval (joinAssignment (joinAssignment x y) s)=
      aesMixForwardColumnQubo.eval (joinAssignment (joinAssignment y x) s) := by
  rw [aesMixReverseColumnQubo,qubo_block_qubo_eval (a:=64)]
  change aesMixForwardColumnQubo.eval (joinAssignment
    (fun i => joinAssignment x y (aesMixReverseColumnWires i))
    (quboBlockAuxSlice (m:=1) (a:=64) s 0))+0=_
  have hs : quboBlockAuxSlice (m:=1) (a:=64) s 0=s := by
    funext i
    unfold quboBlockAuxSlice
    apply congrArg s
    apply Fin.ext
    simp only [quboBlockAuxIndex,Fin.val_mk,Fin.val_zero,Nat.mul_zero,Nat.zero_add]
  rw [aes_mixcolumn_reverse_wires_join,hs,Int.add_zero]

private theorem sumFacts (values : List Int) (nonneg : ∀ v ∈ values, 0 ≤ v) :
    0 ≤ values.sum ∧ (values.sum = 0 ↔ ∀ v ∈ values, v = 0) := by
  induction values with
  | nil => simp
  | cons v vs ih =>
    have hv := nonneg v (by simp)
    obtain ⟨hs, he⟩ := ih fun w hw => nonneg w (by simp [hw])
    simp only [List.sum_cons, List.mem_cons, forall_eq_or_imp, ← he]
    omega

private def rowInput (x y : Assignment 32) (i : Fin 32) : Assignment 8 :=
  Fin.cases (x i) (fun j => y (aesMixForwardPaddedInput i j))

private theorem rowBlockEval {n m k a : Nat} (lookup : Fin m → Fin k → Fin n)
    (q : Quadratic (k+1+a)) (x : Assignment n) (y : Assignment m)
    (s : Assignment (a*m)) :
    (quboBlockQubo (quboRowWires lookup) (fun _ => q)).eval (joinAssignment (joinAssignment x y) s) =
      ((List.finRange m).map (fun i => q.eval (joinAssignment
        (Fin.cases (y i) (fun j => x (lookup i j))) (quboBlockAuxSlice s i)))).sum := by
  rw [qubo_block_qubo_eval]
  congr 1
  apply List.map_congr_left
  intro i _
  rw [qubo_row_wires_join]

private theorem rowEnergies (x y : Assignment 32) (s : Assignment 64) :
    aesMixReverseColumnQubo.eval (joinAssignment (joinAssignment x y) s) =
      ((List.finRange 32).map (fun i =>
        rowQubo.eval (joinAssignment (rowInput x y i) (quboBlockAuxSlice (a:=2) s i)))).sum :=
  (aes_mixcolumn_reverse_column_qubo_eval x y s).trans
    (rowBlockEval (a:=2) aesMixForwardPaddedInput rowQubo y x s)
private theorem rowListNonnegative (x y : Assignment 32) (s : Assignment 64) :
    ∀ v ∈ (List.finRange 32).map
      (fun i => rowQubo.eval (joinAssignment (rowInput x y i) (quboBlockAuxSlice (a:=2) s i))), 0 ≤ v := by
  intro value h
  obtain ⟨i, _, rfl⟩ := List.mem_map.mp h
  rw [rowSquare]
  exact Int.sq_nonneg _

private theorem reverseZeroRows (x y : Assignment 32) :
    (∃ s : Assignment 64,
      aesMixReverseColumnQubo.eval (joinAssignment (joinAssignment x y) s) = 0) ↔
        ∀ i, x i = quboRowApply aesMixForwardPaddedInput y i := by
  have allZero (s : Assignment 64) :
      aesMixReverseColumnQubo.eval (joinAssignment (joinAssignment x y) s) = 0 ↔
        ∀ i, rowQubo.eval (joinAssignment (rowInput x y i) (quboBlockAuxSlice (a:=2) s i)) = 0 := by
    rw [rowEnergies, (sumFacts _ (rowListNonnegative x y s)).2]
    simp [List.mem_map]
  constructor
  · rintro ⟨s, h⟩ i
    have hz := (allZero s).mp h i
    apply (rowZero (x i) (fun j => y (aesMixForwardPaddedInput i j))).mp
    refine ⟨quboBlockAuxSlice (a:=2) s i, ?_⟩
    exact hz
  · intro h
    have localZero (i : Fin 32) : ∃ w : Assignment 2,
        rowQubo.eval (joinAssignment (rowInput x y i) w) = 0 := by
      have hi : x i = parity 7 (fun j => y (aesMixForwardPaddedInput i j)) := h i
      exact (rowZero _ _).mpr hi
    let w : Fin 32 → Assignment 2 := fun i => (localZero i).choose
    let row (j : Fin 64) : Fin 32 := ⟨j.val / 2, by have hj := j.isLt; omega⟩
    let bitInRow (j : Fin 64) : Fin 2 := ⟨j.val % 2, by omega⟩
    let s : Assignment 64 := fun j => w (row j) (bitInRow j)
    refine ⟨s, (allZero s).mpr (fun i => ?_)⟩
    have hp : quboBlockAuxSlice (a:=2) s i = w i := by
      funext j
      have hj := j.isLt
      have hi : (2 * i.val + j.val) / 2 = i.val := by omega
      have hm : (2 * i.val + j.val) % 2 = j.val := by omega
      change w (row (quboBlockAuxIndex i j)) (bitInRow (quboBlockAuxIndex i j)) = w i j
      have hr : row (quboBlockAuxIndex i j) = i := Fin.ext hi
      have hb : bitInRow (quboBlockAuxIndex i j) = j := Fin.ext hm
      rw [hr, hb]
    rw [hp]
    exact (localZero i).choose_spec
abbrev AesByte := Fin 256
def aesByteFromNat (n : Nat) : AesByte := ⟨n % 256,Nat.mod_lt n (by decide)⟩
def aesByteXor (a b : AesByte) : AesByte := aesByteFromNat (Nat.xor a.val b.val)

/-- GF(2) polynomial product, before modular reduction. Bit i is the x^i coefficient. -/
def aesCarrylessProduct (a b : AesByte) : Nat :=
  (List.range 8).foldl (fun acc i =>
    Nat.xor acc (if b.val.testBit i then a.val * 2^i else 0)) 0

/-- Polynomial long division for degree-at-most-14 byte products by x^8+x^4+x^3+x+1 (binary 0x11b). -/
def aesPolynomialReduce (p : Nat) : Nat :=
  (List.range 7).foldl (fun acc i =>
    let k := 14-i
    if acc.testBit k then Nat.xor acc (283 * 2^(k-8)) else acc) p

def aesPolynomialMul (a b : AesByte) : AesByte :=
  aesByteFromNat (aesPolynomialReduce (aesCarrylessProduct a b))
def aesLsbAssignment (a : AesByte) : Assignment 8 :=
  fun i => a.val.testBit i.val

theorem aes_byte_xor_test_bit (a b : AesByte) (i : Fin 8) :
    (aesByteXor a b).val.testBit i.val=
      Bool.xor (a.val.testBit i.val) (b.val.testBit i.val) := by
  change ((a.val ^^^ b.val)%2^8).testBit i.val=_
  rw [Nat.testBit_mod_two_pow,Nat.testBit_xor]
  simp only [i.isLt,decide_true,Bool.true_and]
def aesFixedMulConstant (c : Fin 7) : AesByte :=
  ([1,2,3,9,11,13,14] : List AesByte).getD c.val 0
def aesByteSupportXor {n : Nat} (rows : Fin n → AesByte) : List (Fin n) → AesByte
  | [] => 0
  | j::support => aesByteXor (rows j) (aesByteSupportXor rows support)
abbrev AesColumn := Fin 4 → AesByte

def aesColumnIndex (row : Fin 4) (b : Fin 8) : Fin 32 :=
  ⟨row.val*8+b.val,by have hr := row.isLt; have hb := b.isLt; omega⟩
def aesColumnRow (i : Fin 32) : Fin 4 := ⟨i.val/8,by have hi := i.isLt; omega⟩
def aesColumnBit (i : Fin 32) : Fin 8 := ⟨i.val%8,Nat.mod_lt _ (by decide)⟩
def aesColumnLsbAssignment (column : AesColumn) : Assignment 32 :=
  fun i => aesLsbAssignment (column (aesColumnRow i)) (aesColumnBit i)

theorem aes_column_lsb_at (column : AesColumn) (row : Fin 4) (b : Fin 8) :
    aesColumnLsbAssignment column (aesColumnIndex row b) = aesLsbAssignment (column row) b := by
  have hb := b.isLt
  have hr : (row.val * 8 + b.val) / 8 = row.val := by omega
  have hm : (row.val * 8 + b.val) % 8 = b.val := by omega
  have er : aesColumnRow (aesColumnIndex row b) = row := Fin.ext hr
  have em : aesColumnBit (aesColumnIndex row b) = b := Fin.ext hm
  rw [aesColumnLsbAssignment, er, em]

private def xagSupportParity {n : Nat} (support : List (Fin n)) (z : Assignment n) : Bool :=
  support.foldr (fun i acc => Bool.xor (z i) acc) false

private theorem xag_support_append {n : Nat} (a b : List (Fin n)) (z : Assignment n) :
    xagSupportParity (a ++ b) z = Bool.xor (xagSupportParity a z) (xagSupportParity b z) := by
  induction a with
  | nil => simp [xagSupportParity]
  | cons i is ih =>
    change Bool.xor (z i) (xagSupportParity (is ++ b) z) = _
    rw [ih]
    exact (Bool.xor_assoc _ _ _).symm

private theorem xag_support_reindex {n t : Nat} (w : Fin t → Fin n)
    (support : List (Fin t)) (z : Assignment n) :
    xagSupportParity (support.map w) z = xagSupportParity support (fun i => z (w i)) := by
  simp only [xagSupportParity, List.foldr_map]

def xagComposeSupportRows {n m : Nat} (rows : Fin m → List (Fin n)) :
    List (Fin m) → List (Fin n)
  | [] => []
  | i::support => rows i++xagComposeSupportRows rows support

private theorem xag_support_row_composition_parity {n m : Nat}
    (rows : Fin m → List (Fin n)) (support : List (Fin m)) (z : Assignment n) :
    xagSupportParity (xagComposeSupportRows rows support) z=
      xagSupportParity support (fun i => xagSupportParity (rows i) z) := by
  induction support with
  | nil => rfl
  | cons i support ih =>
    rw [xagComposeSupportRows, xag_support_append, ih]; rfl

private def xagApplyLinearRows {n m : Nat} (rows : Fin m → List (Fin n))
    (z : Assignment n) : Assignment m :=
  fun i => xagSupportParity (rows i) z
private theorem aes_lsb_support_xor {n : Nat} (rows : Fin n → AesByte)
    (support : List (Fin n)) (i : Fin 8) :
    aesLsbAssignment (aesByteSupportXor rows support) i=
      xagSupportParity support (fun j => aesLsbAssignment (rows j) i) := by
  induction support with
  | nil => simp [aesByteSupportXor,aesLsbAssignment,xagSupportParity]
  | cons j support ih =>
    rw [aesByteSupportXor]
    change _ = Bool.xor (aesLsbAssignment (rows j) i) (xagSupportParity support _)
    rw [← ih]
    exact aes_byte_xor_test_bit _ _ _

private theorem columnBitsInjective : Function.Injective aesColumnLsbAssignment := by
  intro a b h
  funext row
  apply Fin.ext
  apply Nat.eq_of_testBit_eq
  intro i
  by_cases hi : i < 8
  · simpa only [aes_column_lsb_at, aesLsbAssignment] using congrFun h (aesColumnIndex row ⟨i, hi⟩)
  · have hp : 256 ≤ 2 ^ i := Nat.pow_le_pow_right (i:=8) (j:=i) Nat.zero_lt_two (by omega)
    rw [Nat.testBit_lt_two_pow (Nat.le_trans (a row).isLt hp),
      Nat.testBit_lt_two_pow (Nat.le_trans (b row).isLt hp)]

private theorem parityPerm {n : Nat} (z : Assignment n) {l r : List (Fin n)}
    (perm : l.Perm r) : xagSupportParity l z = xagSupportParity r z :=
  perm.foldr_eq' (fun a _ b _ acc => Bool.xor_left_comm (z b) (z a) acc) false

/-- Every index with even multiplicity cancels under Boolean XOR. -/
private theorem parityEven {n : Nat} (l : List (Fin n)) (z : Assignment n)
    (h : ∀ i, l.count i % 2 = 0) : xagSupportParity l z = false := by
  cases hl : l with
  | nil => rfl
  | cons a as =>
    have counts (i : Fin n) : (a :: as).count i % 2 = 0 := by rw [← hl]; exact h i
    have ha := counts a
    rw [List.count_cons_self] at ha
    have hm : a ∈ as := List.count_pos_iff.mp (by omega)
    have ht (i : Fin n) : (as.erase a).count i % 2 = 0 := by
      by_cases e : i = a
      · subst i
        rw [List.count_erase_self]
        omega
      · rw [List.count_erase_of_ne e]
        simpa only [List.count_cons_of_ne (Ne.symm e)] using counts i
    have hz := parityEven (as.erase a) z ht
    rw [parityPerm z ((List.perm_cons_erase hm).cons a)]
    change Bool.xor (z a) (Bool.xor (z a) (xagSupportParity (as.erase a) z)) = false
    rw [hz, Bool.xor_false, Bool.xor_self]
termination_by l.length
decreasing_by
  rw [hl, List.length_cons]
  exact Nat.lt_succ_of_le List.length_erase_le

private theorem parityCounts {n : Nat} (l r : List (Fin n)) (z : Assignment n)
    (h : ∀ i, l.count i % 2 = r.count i % 2) :
    xagSupportParity l z = xagSupportParity r z := by
  have he (i : Fin n) : (l ++ r).count i % 2 = 0 := by
    have hi := h i
    rw [List.count_append]
    omega
  have hzero := parityEven (l ++ r) z he
  rw [xag_support_append] at hzero
  exact Bool.xor_left_inj.mp (hzero.trans (Bool.xor_self _).symm)
def aesFixedMulSupports (c : Fin 7) (i : Fin 8) : List (Fin 8) :=
  match c.val with
  | 0 => ([[0],[1],[2],[3],[4],[5],[6],[7]] : List (List (Fin 8))).getD i.val []
  | 1 => ([[7],[0,7],[1],[2,7],[3,7],[4],[5],[6]] : List (List (Fin 8))).getD i.val []
  | 2 => ([[0,7],[0,1,7],[1,2],[2,3,7],[3,4,7],[4,5],[5,6],[6,7]] : List (List (Fin 8))).getD i.val []
  | 3 => ([[0,5],[1,5,6],[2,6,7],[0,3,5,7],[1,4,5,6],[2,5,6,7],[3,6,7],[4,7]] : List (List (Fin 8))).getD i.val []
  | 4 => ([[0,5,7],[0,1,5,6,7],[1,2,6,7],[0,2,3,5],[1,3,4,5,6,7],[2,4,5,6,7],[3,5,6,7],[4,6,7]] : List (List (Fin 8))).getD i.val []
  | 5 => ([[0,5,6],[1,5,7],[0,2,6],[0,1,3,5,6,7],[1,2,4,5,7],[2,3,5,6],[3,4,6,7],[4,5,7]] : List (List (Fin 8))).getD i.val []
  | 6 => ([[5,6,7],[0,5],[0,1,6],[0,1,2,5,6],[1,2,3,5],[2,3,4,6],[3,4,5,7],[4,5,6]] : List (List (Fin 8))).getD i.val []
  | _ => []

private theorem aes_fixed_multiplier_bit_certificate :
    ∀ c : Fin 7, ∀ a : AesByte, ∀ i : Fin 8,
      aesLsbAssignment (aesPolynomialMul (aesFixedMulConstant c) a) i=
        xagSupportParity (aesFixedMulSupports c i) (aesLsbAssignment a) := by
  decide +kernel
def aesMixForwardCoefficient (i j : Fin 4) : Fin 7 :=
  (([[1,2,0,0],[0,1,2,0],[0,0,1,2],[2,0,0,1]] : List (List (Fin 7))).getD i.val []).getD j.val 0
def aesMixInverseCoefficient (i j : Fin 4) : Fin 7 :=
  (([[6,4,5,3],[3,6,4,5],[5,3,6,4],[4,5,3,6]] : List (List (Fin 7))).getD i.val []).getD j.val 0

def aesColumnMatrixReference (coefficients : Fin 4 → Fin 4 → Fin 7)
    (column : AesColumn) : AesColumn :=
  fun i => aesByteSupportXor
    (fun j => aesPolynomialMul (aesFixedMulConstant (coefficients i j)) (column j))
    [0,1,2,3]

def aesColumnMatrixSupports (coefficients : Fin 4 → Fin 4 → Fin 7)
    (i : Fin 32) : List (Fin 32) :=
  xagComposeSupportRows
    (fun j => (aesFixedMulSupports (coefficients (aesColumnRow i) j)
      (aesColumnBit i)).map (aesColumnIndex j)) [0,1,2,3]

private theorem aes_column_matrix_bits (coefficients : Fin 4 → Fin 4 → Fin 7)
    (column : AesColumn) (i : Fin 32) :
    aesColumnLsbAssignment (aesColumnMatrixReference coefficients column) i=
      xagSupportParity (aesColumnMatrixSupports coefficients i)
        (aesColumnLsbAssignment column) := by
  rw [aesColumnLsbAssignment,aesColumnMatrixReference,aes_lsb_support_xor,
    aesColumnMatrixSupports,xag_support_row_composition_parity]
  apply congrArg (xagSupportParity ([0,1,2,3] : List (Fin 4)))
  funext j
  rw [aes_fixed_multiplier_bit_certificate,xag_support_reindex]
  apply congrArg (xagSupportParity
    (aesFixedMulSupports (coefficients (aesColumnRow i) j) (aesColumnBit i)))
  funext b
  exact (aes_column_lsb_at column j b).symm
def aesInverseMixColumnReference : AesColumn → AesColumn :=
  aesColumnMatrixReference aesMixInverseCoefficient
private def forwardRows (i : Fin 32) := (List.finRange 7).map (aesMixForwardPaddedInput i)
private def inverseRows := aesColumnMatrixSupports aesMixInverseCoefficient

private theorem parityFinRange (n : Nat) (z : Assignment n) :
    xagSupportParity (List.finRange n) z = parity n z := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [List.finRange_succ]
    change Bool.xor (z 0) (xagSupportParity ((List.finRange n).map Fin.succ) z) = _
    rw [xag_support_reindex, ih]
    rfl
private theorem forwardRowParity (z : Assignment 32) (i : Fin 32) :
    quboRowApply aesMixForwardPaddedInput z i = xagSupportParity (forwardRows i) z := by
  simp only [forwardRows, xag_support_reindex, parityFinRange, quboRowApply]
private theorem composedColumnIdentity (b : Bool) (z : Assignment 32) :
    let upper := if b then forwardRows else inverseRows
    let lower := if b then inverseRows else forwardRows
    xagApplyLinearRows upper (xagApplyLinearRows lower z) = z := by
  have hc : ∀ (b : Bool) (i j : Fin 32),
    let upper := if b then forwardRows else inverseRows
    let lower := if b then inverseRows else forwardRows
    (xagComposeSupportRows lower (upper i)).count j % 2 = ([i] : List (Fin 32)).count j % 2 := by
    decide +kernel
  dsimp only
  funext i
  let upper := if b then forwardRows else inverseRows
  let lower := if b then inverseRows else forwardRows
  have h := xag_support_row_composition_parity lower (upper i) z
  refine h.symm.trans ?_
  exact (parityCounts _ [i] z (hc b i)).trans (Bool.xor_false _)

private theorem reverseByteRelation (x y : AesColumn) :
    (∀ i, aesColumnLsbAssignment x i = quboRowApply aesMixForwardPaddedInput
      (aesColumnLsbAssignment y) i) ↔ y = aesInverseMixColumnReference x := by
  simp only [forwardRowParity]
  have hInv : xagApplyLinearRows inverseRows (aesColumnLsbAssignment x) =
      aesColumnLsbAssignment (aesInverseMixColumnReference x) := by
    funext i
    exact (aes_column_matrix_bits aesMixInverseCoefficient x i).symm
  constructor
  · intro h
    have h' : xagApplyLinearRows forwardRows (aesColumnLsbAssignment y) =
        aesColumnLsbAssignment x := funext fun i => (h i).symm
    apply columnBitsInjective
    rw [← hInv, ← h']
    exact (composedColumnIdentity false _).symm
  · intro h i
    simpa only [h, ← hInv, xagApplyLinearRows, ite_true] using
      (congrFun (composedColumnIdentity true (aesColumnLsbAssignment x)) i).symm

theorem aes_mixcolumn_reverse_column_qubo_encodes_bytes :
    Encodes
      (fun (xy : AesColumn × AesColumn) (s : Assignment 64) =>
        aesMixReverseColumnQubo.eval (joinAssignment
          (joinAssignment (aesColumnLsbAssignment xy.1) (aesColumnLsbAssignment xy.2)) s))
      (fun xy => xy.2=aesInverseMixColumnReference xy.1) := by
  refine ⟨fun xy s => ?_, fun xy => ?_⟩
  · rw [rowEnergies]
    exact (sumFacts _ (rowListNonnegative _ _ _)).1
  · exact (reverseZeroRows _ _).trans (reverseByteRelation xy.1 xy.2)

end CryptoQUBO

