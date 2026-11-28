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

theorem binaryValue_bound (width : Nat) (x : Assignment width) :
    binaryValue width x < 2 ^ width := by
  induction width with
  | zero => simp [binaryValue]
  | succ width ih =>
    have ht := ih (fun i => x i.succ)
    cases hb : x 0 <;> simp only [binaryValue, hb, natBit, Bool.false_eq_true,
      ↓reduceIte, Nat.pow_succ] <;> omega

abbrev registerWidth (cap : Nat) : Nat := if cap = 0 then 0 else cap.log2 + 1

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

def affineProduct {n : Nat} : Affine n → Affine n → List (QTerm n)
  | [], _ => []
  | a :: ts, b => b.map (multiplyLinearTerms a) ++ affineProduct ts b

def affineProductQubo {n : Nat} (a b : Affine n) : Quadratic n :=
  termsCompile (affineProduct a b)

def affineDifference {n : Nat} (a b : Affine n) : Affine n := a ++ affineScale (-1) b

def populationAffine {total : Nat} : (arity : Nat) → (Fin arity → Fin total) → Affine total
  | 0, _ => []
  | arity + 1, embed => .linear 1 (embed 0) ::
      populationAffine arity (fun i => embed i.succ)

def binaryAffine {total : Nat} : (width : Nat) → (Fin width → Fin total) → Affine total
  | 0, _ => []
  | width + 1, embed => .linear 1 (embed 0) ::
      affineScale 2 (binaryAffine width (fun i => embed i.succ))

def boundedAffine {total : Nat} :
    (cap : Nat) → (Fin (registerWidth cap) → Fin total) → Affine total
  | 0, _ => []
  | cap + 1, embed =>
    binaryAffine (cap + 1).log2
      (fun i => embed ⟨i.val + 1, by simp [registerWidth]⟩) ++
    [.linear ((cap + 2 - 2 ^ (cap + 1).log2 : Nat) : Int)
      (embed ⟨0, by simp [registerWidth]⟩)]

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

abbrev Md5Word := BitVec 32

inductive Md5Kind where | f | g | h | i deriving DecidableEq

def md5ReferenceFunction : Md5Kind → Md5Word → Md5Word → Md5Word → Md5Word
  | .f, x,y,z => (x &&& y) ||| ((~~~x) &&& z)
  | .g, x,y,z => (x &&& z) ||| (y &&& (~~~z))
  | .h, x,y,z => (x ^^^ y) ^^^ z
  | .i, x,y,z => y ^^^ (x ||| (~~~z))

abbrev reindexTerm.match_1.{u_1} : {n : Nat} →
    (motive : QTerm n → Sort u_1) → (x : QTerm n) →
    ((v : Int) → motive (.constant v)) →
    ((v : Int) → (i : Fin n) → motive (.linear v i)) →
    ((v : Int) → (i j : Fin n) → motive (.product v i j)) → motive x :=
  fun {n} motive x h_1 h_2 h_3 =>
    @QTerm.casesOn.{u_1} n (fun x => motive x) x
      (fun value => h_1 value) (fun value i => h_2 value i)
      (fun value i j => h_3 value i j)
def reindexTerm {n m : Nat} (index : Fin n → Fin m) : QTerm n → QTerm m :=
  fun x => reindexTerm.match_1 (fun _ => QTerm m) x
    (fun v => .constant v)
    (fun v i => .linear v (index i))
    (fun v i j => .product v (index i) (index j))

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

theorem nonnegative_sum_zero_iff (p q : Int) (hp : 0 ≤ p) (hq : 0 ≤ q) :
    p + q = 0 ↔ p = 0 ∧ q = 0 := by omega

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

theorem list_sum_zero_iff (values : List Int) :
    (∀ v ∈ values, 0 ≤ v) → (values.sum = 0 ↔ ∀ v ∈ values, v = 0) := by
  induction values with
  | nil => simp
  | cons v vs ih =>
    intro hn
    have hv : 0 ≤ v := hn v (by simp)
    have ht : ∀ x ∈ vs, 0 ≤ x := by
      intro x hx
      exact hn x (by simp [hx])
    have hs := list_sum_nonnegative vs ht
    simp only [List.sum_cons, List.mem_cons, forall_eq_or_imp]
    rw [nonnegative_sum_zero_iff v vs.sum hv hs, ih ht]

abbrev complementTerm.match_1.{u_1} : {n : Nat} →
    (motive : QTerm n → Sort u_1) → (x : QTerm n) →
    ((v : Int) → motive (.constant v)) →
    ((v : Int) → (i : Fin n) → motive (.linear v i)) →
    ((v : Int) → (i j : Fin n) → motive (.product v i j)) → motive x :=
  fun {n} motive x h_1 h_2 h_3 =>
    @QTerm.casesOn.{u_1} n (fun x => motive x) x
      (fun value => h_1 value) (fun value i => h_2 value i)
      (fun value i j => h_3 value i j)
def complementTerm {n : Nat} (flip : Fin n → Bool) : QTerm n → List (QTerm n) :=
  fun x => complementTerm.match_1 (fun _ => List (QTerm n)) x
    (fun v => [.constant v])
    (fun v i => if flip i then [.constant v,.linear (-v) i] else [.linear v i])
    (fun v i j =>
      if flip i then
        if flip j then [.constant v,.linear (-v) i,.linear (-v) j,.product v i j]
        else [.linear v j,.product (-v) i j]
      else if flip j then [.linear v i,.product (-v) i j]
      else [.product v i j])

def complementTerms {n : Nat} (flip : Fin n → Bool) (ts : List (QTerm n)) : List (QTerm n) :=
  ts.flatMap (complementTerm flip)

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

def hashFlatWord (W : Nat) (bits : Assignment W) : BitVec W :=
  BitVec.ofNat W (binaryValue W bits)

def hashWordBits (W : Nat) (word : BitVec W) : Assignment W :=
  fun i => word.getLsbD i.val

theorem hash_flat_word_bits (W : Nat) (bits : Assignment W) :
    hashWordBits W (hashFlatWord W bits) = bits := by
  funext i
  change Nat.testBit (binaryValue W bits % 2^W) i.val = bits i
  rw [Nat.mod_eq_of_lt (binaryValue_bound W bits)]
  exact congrFun (covering_source_bits_binary_value W bits) i

def md5BitFunction : Md5Kind → Bool → Bool → Bool → Bool
  | .f, b,c,d => (b && c) || (!b && d)
  | .g, b,c,d => (b && d) || (c && !d)
  | .h, b,c,d => (b ^^ c) ^^ d
  | .i, b,c,d => c ^^ (b || !d)

theorem md5_reference_function_bit (kind : Md5Kind) (b c d : Md5Word) (i : Fin 32) :
    (md5ReferenceFunction kind b c d).getLsbD i.val =
      md5BitFunction kind (b.getLsbD i.val) (c.getLsbD i.val) (d.getLsbD i.val) := by
  cases kind <;> simp [md5ReferenceFunction, md5BitFunction, i.isLt]

def currentSelectionAssignment (a b c z s : Bool) : Assignment 5 :=
  fun i => match i.val with | 0 => a | 1 => b | 2 => c | 3 => z | _ => s

def currentSelectionQubo : Quadratic 5 where
  constant := 2
  linear := fun i => match i.val with | 0 => -2 | 1 => -2 | 2 => -1 | 3 => 5 | _ => -2
  pair := fun i j => match i.val,j.val with
    | 0,1 => 3 | 0,2 => 1 | 0,3 => -2 | 0,4 => 4
    | 1,2 => 2 | 1,3 => -4 | 1,4 => 6
    | 2,3 => -2 | 2,4 => 2 | 3,4 => -4 | _,_ => 0

def flipInputQubo (n m : Nat) (flags : Assignment n)
    (q : Quadratic (n+m)) : Quadratic (n+m) :=
  termsCompile (complementTerms (joinAssignment flags (fun _ => false : Assignment m))
    (quadraticTermList q))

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

-- Spell out the canonical case splitters so their names do not merge with Eq. 42.
abbrev currentMd5GateAssignment.match_1.{u_1}
    (motive : Nat → Sort u_1) (x : Nat)
    (h₀ : Unit → motive 0) (h₁ : Unit → motive 1)
    (h₂ : Unit → motive 2) (h₃ : Unit → motive 3)
    (fallback : (x : Nat) → motive x) : motive x :=
  dite (x = 0) (@Eq.ndrec_symm Nat 0 (fun v => motive v) (h₀ ()) x) fun _ =>
  dite (x = 1) (@Eq.ndrec_symm Nat 1 (fun v => motive v) (h₁ ()) x) fun _ =>
  dite (x = 2) (@Eq.ndrec_symm Nat 2 (fun v => motive v) (h₂ ()) x) fun _ =>
  dite (x = 3) (@Eq.ndrec_symm Nat 3 (fun v => motive v) (h₃ ()) x) fun _ =>
  fallback x

abbrev currentMd5GateQubo.match_1.{u_1}
    (motive : Nat → Nat → Sort u_1) (x y : Nat)
    (h₀₁ : Unit → motive 0 1) (h₀₂ : Unit → motive 0 2)
    (h₀₃ : Unit → motive 0 3) (h₀₄ : Unit → motive 0 4)
    (h₁₂ : Unit → motive 1 2) (h₁₃ : Unit → motive 1 3)
    (h₁₄ : Unit → motive 1 4) (h₂₃ : Unit → motive 2 3)
    (h₂₄ : Unit → motive 2 4) (h₃₄ : Unit → motive 3 4)
    (fallback : (x y : Nat) → motive x y) : motive x y :=
  dite (x = 0) (@Eq.ndrec_symm Nat 0 (fun v => motive v y)
    (dite (y = 1) (@Eq.ndrec_symm Nat 1 (fun v => motive 0 v)
      (h₀₁ ()) y) fun _ =>
     dite (y = 2) (@Eq.ndrec_symm Nat 2 (fun v => motive 0 v)
      (h₀₂ ()) y) fun _ =>
     dite (y = 3) (@Eq.ndrec_symm Nat 3 (fun v => motive 0 v)
      (h₀₃ ()) y) fun _ =>
     dite (y = 4) (@Eq.ndrec_symm Nat 4 (fun v => motive 0 v)
      (h₀₄ ()) y) fun _ =>
     fallback 0 y) x) fun _ =>
  dite (x = 1) (@Eq.ndrec_symm Nat 1 (fun v => motive v y)
    (dite (y = 2) (@Eq.ndrec_symm Nat 2 (fun v => motive 1 v)
      (h₁₂ ()) y) fun _ =>
     dite (y = 3) (@Eq.ndrec_symm Nat 3 (fun v => motive 1 v)
      (h₁₃ ()) y) fun _ =>
     dite (y = 4) (@Eq.ndrec_symm Nat 4 (fun v => motive 1 v)
      (h₁₄ ()) y) fun _ =>
     fallback 1 y) x) fun _ =>
  dite (x = 2) (@Eq.ndrec_symm Nat 2 (fun v => motive v y)
    (dite (y = 3) (@Eq.ndrec_symm Nat 3 (fun v => motive 2 v)
      (h₂₃ ()) y) fun _ =>
     dite (y = 4) (@Eq.ndrec_symm Nat 4 (fun v => motive 2 v)
      (h₂₄ ()) y) fun _ =>
     fallback 2 y) x) fun _ =>
  dite (x = 3) (@Eq.ndrec_symm Nat 3 (fun v => motive v y)
    (dite (y = 4) (@Eq.ndrec_symm Nat 4 (fun v => motive 3 v)
      (h₃₄ ()) y) fun _ =>
     fallback 3 y) x) fun _ =>
  fallback x y

def currentMd5GateQubo : Quadratic 5 where
  constant := 11
  linear := fun i => currentMd5GateAssignment.match_1 (fun _ => Int) i.val
    (fun _ => -7) (fun _ => -8) (fun _ => -5) (fun _ => -7) (fun _ => -10)
  pair := fun i j => currentMd5GateQubo.match_1 (fun _ _ => Int) i.val j.val
    (fun _ => 4) (fun _ => 2) (fun _ => 4) (fun _ => 6)
    (fun _ => 3) (fun _ => 4) (fun _ => 8)
    (fun _ => 2) (fun _ => 4) (fun _ => 6) (fun _ _ => 0)

def quboBlockAuxIndex {m a : Nat} (block : Fin m) (i : Fin a) : Fin (a*m) :=
  ⟨a*block.val+i.val,by
    have hi := i.isLt
    have hb := Nat.mul_le_mul_left a (show block.val+1≤m by have h := block.isLt; omega)
    simp only [Nat.mul_add,Nat.mul_one] at hb
    omega⟩

def quboBlockAuxSlice {m a : Nat} (s : Assignment (a*m)) (block : Fin m) : Assignment a :=
  fun i => s (quboBlockAuxIndex block i)

def quboBlockAuxPack {m a : Nat} (s : Fin m → Assignment a) : Assignment (a*m) :=
  fun j => if ha : 0<a then
    s ⟨j.val/a,by
      apply (Nat.div_lt_iff_lt_mul ha).mpr
      simpa only [Nat.mul_comm] using j.isLt⟩
      ⟨j.val%a,Nat.mod_lt _ ha⟩
  else false

theorem qubo_block_aux_slice_pack {m a : Nat} (s : Fin m → Assignment a)
    (block : Fin m) :
    quboBlockAuxSlice (quboBlockAuxPack s) block=s block := by
  funext i
  have ha : 0<a := by have hi := i.isLt; omega
  have hd : (quboBlockAuxIndex block i).val/a=block.val := by
    change (a*block.val+i.val)/a=block.val
    rw [Nat.add_comm,Nat.add_mul_div_left _ _ ha,Nat.div_eq_of_lt i.isLt,Nat.zero_add]
  have hm : (quboBlockAuxIndex block i).val%a=i.val := by
    change (a*block.val+i.val)%a=i.val
    rw [Nat.mul_add_mod_self_left,Nat.mod_eq_of_lt i.isLt]
  simp only [quboBlockAuxSlice,quboBlockAuxPack,dite_eq_left ha]
  congr 1 <;> apply Fin.ext
  · exact hd
  · exact hm

theorem quboBlockWires._proof_2 {arity aux : Nat} (i : Fin (arity + aux))
    (h : ¬ i.val < arity) : i.val - arity < aux := by
  have hi := i.isLt
  omega

def quboBlockWires {n m k a : Nat} (wire : Fin m → Fin k → Fin n)
    (block : Fin m) : Fin (k+a) → Fin (n+a*m) :=
  fun i => if hi : i.val<k then inputIndex n (a*m) (wire block ⟨i.val,hi⟩)
    else auxIndex n (a*m) (quboBlockAuxIndex block
      ⟨i.val-k,quboBlockWires._proof_2 i hi⟩)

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

def quboBlockTerms {n m k a : Nat} (wire : Fin m → Fin k → Fin n)
    (q : Fin m → Quadratic (k+a)) : List (QTerm (n+a*m)) :=
  (List.finRange m).flatMap (fun block =>
    reindexTerms (quboBlockWires wire block) (quadraticTermList (q block)))

def quboBlockQubo {n m k a : Nat} (wire : Fin m → Fin k → Fin n)
    (q : Fin m → Quadratic (k+a)) : Quadratic (n+a*m) :=
  termsCompile (quboBlockTerms wire q)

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

theorem qubo_block_qubo_nonnegative {n m k a : Nat} (wire : Fin m → Fin k → Fin n)
    (q : Fin m → Quadratic (k+a))
    (hn : ∀ block z, 0≤(q block).eval z) (x : Assignment n) (s : Assignment (a*m)) :
    0≤(quboBlockQubo wire q).eval (joinAssignment x s) := by
  rw [qubo_block_qubo_eval]
  apply list_sum_nonnegative
  intro value hv
  obtain ⟨block,_,he⟩ := List.mem_map.mp hv
  subst value
  exact hn block _

theorem qubo_block_qubo_zero_iff {n m k a : Nat} (wire : Fin m → Fin k → Fin n)
    (q : Fin m → Quadratic (k+a))
    (hn : ∀ block z, 0≤(q block).eval z) (x : Assignment n) (s : Assignment (a*m)) :
    (quboBlockQubo wire q).eval (joinAssignment x s)=0 ↔
      ∀ block, (q block).eval (joinAssignment (fun i => x (wire block i))
        (quboBlockAuxSlice s block))=0 := by
  rw [qubo_block_qubo_eval]
  have hz := list_sum_zero_iff
    ((List.finRange m).map (fun block => (q block).eval
      (joinAssignment (fun i => x (wire block i)) (quboBlockAuxSlice s block))))
    (by
      intro value hv
      obtain ⟨block,_,he⟩ := List.mem_map.mp hv
      subst value
      exact hn block _)
  constructor
  · intro h block
    exact hz.mp h _ (List.mem_map.mpr ⟨block,List.mem_finRange block,rfl⟩)
  · intro h
    apply hz.mpr
    intro value hv
    obtain ⟨block,_,he⟩ := List.mem_map.mp hv
    subst value
    exact h block

theorem qubo_block_qubo_encodes {n m k a : Nat} (wire : Fin m → Fin k → Fin n)
    (q : Fin m → Quadratic (k+a)) (relation : Fin m → Assignment k → Prop)
    (he : ∀ block, Encodes
      (fun (x : Assignment k) (s : Assignment a) => (q block).eval (joinAssignment x s))
      (relation block)) :
    Encodes
      (fun (x : Assignment n) (s : Assignment (a*m)) =>
        (quboBlockQubo wire q).eval (joinAssignment x s))
      (fun x => ∀ block, relation block (fun i => x (wire block i))) := by
  have hn : ∀ block z, 0≤(q block).eval z := by
    intro block z
    let x : Assignment k := fun i => z (inputIndex k a i)
    let s : Assignment a := fun i => z (auxIndex k a i)
    have hz : joinAssignment x s=z := join_assignment_split k a z
    rw [←hz]
    exact (he block).nonnegative x s
  refine ⟨qubo_block_qubo_nonnegative wire q hn,?_⟩
  intro x
  constructor
  · rintro ⟨s,hz⟩ block
    have hb := (qubo_block_qubo_zero_iff wire q hn x s).mp hz block
    exact ((he block).zero_iff _).mp ⟨quboBlockAuxSlice s block,hb⟩
  · intro hr
    classical
    have hw : ∀ block, ∃ s : Assignment a,
        (q block).eval (joinAssignment (fun i => x (wire block i)) s)=0 :=
      fun block => ((he block).zero_iff _).mpr (hr block)
    let s : Fin m → Assignment a := fun block => Classical.choose (hw block)
    refine ⟨quboBlockAuxPack s,(qubo_block_qubo_zero_iff wire q hn x _).mpr ?_⟩
    intro block
    rw [qubo_block_aux_slice_pack]
    exact Classical.choose_spec (hw block)

def orOutputFlags (k : Nat) : Assignment (k+1) := Fin.cases true (fun _ => false)

abbrev xorOutputAuxiliaryCount (k : Nat) := registerWidth (k/2)

def xorOutputQubo (k : Nat) : Quadratic ((k+1)+xorOutputAuxiliaryCount k) :=
  flipInputQubo (k+1) (xorOutputAuxiliaryCount k) (orOutputFlags k)
    (parityBitsQubo (k+1) (k/2) 1)

structure CompiledConstraint (n : Nat) where
  auxiliaryCount : Nat
  qubo : Quadratic (n+auxiliaryCount)
  relation : Assignment n → Prop
  certificate : Encodes
    (fun (x : Assignment n) (s : Assignment auxiliaryCount) =>
      qubo.eval (joinAssignment x s)) relation

theorem pullbackPrimaryWires._proof_2 {arity aux : Nat} (i : Fin (arity + aux))
    (h : ¬ i.val < arity) : i.val - arity < aux := by
  have hi := i.isLt
  omega

def pullbackPrimaryWires (n k m : Nat) (w : Fin k → Fin n) :
    Fin (k+m) → Fin (n+m) :=
  fun i => if h : i.val < k then inputIndex n m (w ⟨i.val,h⟩)
    else auxIndex n m ⟨i.val-k,pullbackPrimaryWires._proof_2 i h⟩

def pullbackPrimaryQubo (n k m : Nat) (w : Fin k → Fin n)
    (q : Quadratic (k+m)) : Quadratic (n+m) :=
  termsCompile (reindexTerms (pullbackPrimaryWires n k m w) (quadraticTermList q))

theorem md5_gate_join_assignment (x : Assignment 4) (s : Assignment 1) :
    joinAssignment x s = currentSelectionAssignment (x 0) (x 1) (x 2) (x 3) (s 0) := by
  funext i
  have hi : i.val = 0 ∨ i.val = 1 ∨ i.val = 2 ∨ i.val = 3 ∨ i.val = 4 := by omega
  rcases hi with h | h | h | h | h
  · have he : i = (0 : Fin 5) := Fin.ext h
    subst i
    rfl
  · have he : i = (1 : Fin 5) := Fin.ext h
    subst i
    rfl
  · have he : i = (2 : Fin 5) := Fin.ext h
    subst i
    rfl
  · have he : i = (3 : Fin 5) := Fin.ext h
    subst i
    rfl
  · have he : i = (4 : Fin 5) := Fin.ext h
    subst i
    rfl

def md5GPrimaryMap (i : Fin 4) : Fin 4 :=
  match i.val with | 0 => 2 | 1 => 0 | 2 => 1 | _ => 3

def md5HPrimaryMap (i : Fin 4) : Fin 4 :=
  match i.val with | 0 => 3 | 1 => 0 | 2 => 1 | _ => 2

def md5IPrimaryMap (i : Fin 4) : Fin 4 :=
  match i.val with | 0 => 1 | 1 => 0 | 2 => 2 | _ => 3

def md5FunctionBitQubo : Md5Kind → Quadratic (4+1)
  | .f => currentSelectionQubo
  | .g => pullbackPrimaryQubo 4 4 1 md5GPrimaryMap currentSelectionQubo
  | .h => pullbackPrimaryQubo 4 4 1 md5HPrimaryMap (xorOutputQubo 3)
  | .i => pullbackPrimaryQubo 4 4 1 md5IPrimaryMap currentMd5GateQubo

theorem md5_function_bit_qubo_encodes (kind : Md5Kind) :
    Encodes (fun (x : Assignment 4) (s : Assignment 1) =>
      (md5FunctionBitQubo kind).eval (joinAssignment x s))
      (fun x => x 3 = md5BitFunction kind (x 0) (x 1) (x 2)) := by
  have checked : ∀ b c d out : Bool,
      let E := fun s => (md5FunctionBitQubo kind).eval (currentSelectionAssignment b c d out s)
      0 ≤ E false ∧ 0 ≤ E true ∧
        ((E false = 0 ∨ E true = 0) ↔ out = md5BitFunction kind b c d) := by
    cases kind <;> decide +kernel
  refine ⟨?_, ?_⟩
  · intro x s
    change 0 ≤ (md5FunctionBitQubo kind).eval (joinAssignment x s)
    rw [md5_gate_join_assignment]
    have h := checked (x 0) (x 1) (x 2) (x 3)
    cases hs : s 0
    · exact h.1
    · exact h.2.1
  · intro x
    simp only [md5_gate_join_assignment]
    have h := (checked (x 0) (x 1) (x 2) (x 3)).2.2
    constructor
    · rintro ⟨s, hs⟩
      apply h.mp
      cases hw : s 0
      · left
        simpa only [hw] using hs
      · right
        simpa only [hw] using hs
    · intro hx
      rcases h.mpr hx with hs | hs
      · exact ⟨fun _ => false, hs⟩
      · exact ⟨fun _ => true, hs⟩

def md5FunctionBitWires {P : Nat} (b c d out : Fin 32 → Fin P)
    (i : Fin 32) (j : Fin 4) : Fin P :=
  match j.val with | 0 => b i | 1 => c i | 2 => d i | _ => out i

def md5FunctionWordQubo {P : Nat} (kind : Md5Kind) (b c d out : Fin 32 → Fin P) :
    Quadratic (P+32) :=
  quboBlockQubo (md5FunctionBitWires b c d out) (fun _ => md5FunctionBitQubo kind)

theorem md5_function_word_qubo_encodes {P : Nat} (kind : Md5Kind)
    (b c d out : Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment 32) =>
      (md5FunctionWordQubo kind b c d out).eval (joinAssignment x s))
      (fun x => hashFlatWord 32 (fun i => x (out i)) =
        md5ReferenceFunction kind (hashFlatWord 32 (fun i => x (b i)))
          (hashFlatWord 32 (fun i => x (c i))) (hashFlatWord 32 (fun i => x (d i)))) := by
  have he := qubo_block_qubo_encodes (md5FunctionBitWires b c d out)
    (fun _ : Fin 32 => md5FunctionBitQubo kind)
    (fun _ x => x 3 = md5BitFunction kind (x 0) (x 1) (x 2))
    (fun _ => md5_function_bit_qubo_encodes kind)
  have flatbit : ∀ (bits : Assignment 32) (i : Fin 32),
      (hashFlatWord 32 bits).getLsbD i.val = bits i :=
    fun bits i => congrFun (hash_flat_word_bits 32 bits) i
  refine ⟨he.nonnegative, ?_⟩
  intro x
  change (∃ s, (quboBlockQubo (md5FunctionBitWires b c d out)
    (fun _ => md5FunctionBitQubo kind)).eval (joinAssignment x s) = 0) ↔ _
  rw [he.zero_iff]
  constructor
  · intro hx
    apply BitVec.eq_of_getLsbD_eq_iff.mpr
    intro i hi
    rw [flatbit _ ⟨i, hi⟩, md5_reference_function_bit kind _ _ _ ⟨i, hi⟩,
      flatbit, flatbit, flatbit]
    simpa [md5FunctionBitWires] using hx ⟨i, hi⟩
  · intro hx i
    have hb := congrArg (fun word : Md5Word => word.getLsbD i.val) hx
    rw [flatbit, md5_reference_function_bit kind _ _ _ i, flatbit, flatbit, flatbit] at hb
    simpa [md5FunctionBitWires] using hb

def md5FunctionWordConstraint {P : Nat} (kind : Md5Kind) (b c d out : Fin 32 → Fin P) :
    CompiledConstraint P where
  auxiliaryCount := 32
  qubo := md5FunctionWordQubo kind b c d out
  relation := fun x => hashFlatWord 32 (fun i => x (out i)) =
    md5ReferenceFunction kind (hashFlatWord 32 (fun i => x (b i)))
      (hashFlatWord 32 (fun i => x (c i))) (hashFlatWord 32 (fun i => x (d i)))
  certificate := md5_function_word_qubo_encodes kind b c d out

end CryptoQUBO
