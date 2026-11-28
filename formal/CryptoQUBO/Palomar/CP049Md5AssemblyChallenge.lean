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

theorem termsEval_append {n : Nat} (a b : List (QTerm n)) (x : Assignment n) :
    termsEval (a ++ b) x = termsEval a x + termsEval b x := by
  simp [termsEval, List.sum_append]

def hashAdditionColumnSum : (m : Nat) → (Fin m → Nat) → Nat
  | 0, _ => 0
  | m+1, a => a 0 + hashAdditionColumnSum m (fun i => a i.succ)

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

abbrev Md5Word := BitVec 32

inductive Md5Kind where | f | g | h | i deriving DecidableEq

inductive Md5Phase where | abcd | dabc | cdab | bcda deriving DecidableEq

structure Md5Operation where
  kind : Md5Kind
  phase : Md5Phase
  word : Fin 16
  shift : Nat
  addConstant : Nat
  deriving DecidableEq

def md5ReferenceFunction : Md5Kind → Md5Word → Md5Word → Md5Word → Md5Word
  | .f, x,y,z => (x &&& y) ||| ((~~~x) &&& z)
  | .g, x,y,z => (x &&& z) ||| (y &&& (~~~z))
  | .h, x,y,z => (x ^^^ y) ^^^ z
  | .i, x,y,z => y ^^^ (x ||| (~~~z))

def md5SourceFunction : Md5Kind → Md5Word → Md5Word → Md5Word → Md5Word
  | .f, b,c,d => (b &&& c) ||| ((~~~b) &&& d)
  | .g, b,c,d => (d &&& b) ||| ((~~~d) &&& c)
  | .h, b,c,d => (b ^^^ c) ^^^ d
  | .i, b,c,d => c ^^^ (b ||| (~~~d))

theorem md5_source_function (kind : Md5Kind) (b c d : Md5Word) :
    md5SourceFunction kind b c d = md5ReferenceFunction kind b c d := by
  cases kind <;> simp only [md5SourceFunction,md5ReferenceFunction,BitVec.and_comm]

def md5SourceRotate (x : Md5Word) (s : Nat) : Md5Word :=
  (x <<< s) ||| (x >>> (32-s))

theorem md5_source_rotate (x : Md5Word) (s : Nat) (hs : s<32) :
    md5SourceRotate x s = x.rotateLeft s := by
  rw [BitVec.rotateLeft_def,Nat.mod_eq_of_lt hs]
  rfl

theorem md5_word_sum_order (f a k m : Md5Word) :
    ((f+a)+k)+m = ((a+f)+m)+k := by
  apply BitVec.eq_of_toNat_eq
  simp only [BitVec.toNat_add,Nat.mod_add_mod]
  congr 1
  omega

def md5SourceUpdate (op : Md5Operation) (a b c d message : Md5Word) : Md5Word :=
  b + md5SourceRotate (((md5SourceFunction op.kind b c d + a) +
    BitVec.ofNat 32 op.addConstant) + message) op.shift

def md5ReferenceUpdate (op : Md5Operation) (a b c d message : Md5Word) : Md5Word :=
  b + (((a + md5ReferenceFunction op.kind b c d) + message) +
    BitVec.ofNat 32 op.addConstant).rotateLeft op.shift

theorem md5_source_update (op : Md5Operation) (hs : op.shift<32)
    (a b c d message : Md5Word) :
    md5SourceUpdate op a b c d message = md5ReferenceUpdate op a b c d message := by
  rw [md5SourceUpdate,md5ReferenceUpdate,md5_source_function,md5_word_sum_order,
    md5_source_rotate _ _ hs]

def hashWordSum (W : Nat) : (m : Nat) → (Fin m → BitVec W) → BitVec W
  | 0, _ => 0
  | m+1, a => a 0 + hashWordSum W m (fun j => a j.succ)

theorem hash_word_sum_toNat (W m : Nat) (a : Fin m → BitVec W) :
    (hashWordSum W m a).toNat = hashAdditionColumnSum m (fun j => (a j).toNat) % 2^W := by
  induction m with
  | zero => simp [hashWordSum, hashAdditionColumnSum]
  | succ m ih =>
    simp only [hashWordSum, BitVec.toNat_add, ih, hashAdditionColumnSum, Nat.add_mod_mod]

theorem hash_word_sum_two (W : Nat) (a : Fin 2 → BitVec W) :
    hashWordSum W 2 a = a 0 + a 1 := by
  apply BitVec.eq_of_toNat_eq
  simp only [hash_word_sum_toNat, hashAdditionColumnSum, Nat.add_zero, BitVec.toNat_add]
  rfl

theorem hash_word_sum_four (W : Nat) (a : Fin 4 → BitVec W) :
    hashWordSum W 4 a = ((a 0 + a 1) + a 2) + a 3 := by
  apply BitVec.eq_of_toNat_eq
  simp only [hash_word_sum_toNat, hashAdditionColumnSum, Nat.add_zero, BitVec.toNat_add,
    Nat.mod_add_mod, Nat.add_assoc]
  rfl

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

inductive QWire (n : Nat) where
  | constant (value : Bool)
  | variable (index : Fin n)

def wireEval {n : Nat} (x : Assignment n) : QWire n → Bool
  | .constant b => b
  | .variable i => x i

abbrev specializeTerm.match_3.{u_1} {n : Nat}
    (motive : QTerm n → Sort u_1) (term : QTerm n)
    (constant : (v : Int) → motive (.constant v))
    (linear : (v : Int) → (i : Fin n) → motive (.linear v i))
    (product : (v : Int) → (i j : Fin n) → motive (.product v i j)) : motive term :=
  QTerm.casesOn term (fun v => constant v) (fun v i => linear v i) (fun v i j => product v i j)
def specializeTerm {n m : Nat} (wire : Fin n → QWire m) (term : QTerm n) : QTerm m :=
  specializeTerm.match_3 (fun _ => QTerm m) term
    (fun v => .constant v)
    (fun v i =>
      match wire i with
      | .constant b => .constant (v * bit b)
      | .variable j => .linear v j)
    (fun v i j =>
      match wire i, wire j with
      | .constant a,.constant b => .constant (v * bit a * bit b)
      | .constant a,.variable k => .linear (v * bit a) k
      | .variable k,.constant b => .linear (v * bit b) k
      | .variable k,.variable l => .product v k l)

def specializeTerms {n m : Nat} (wire : Fin n → QWire m)
    (ts : List (QTerm n)) : List (QTerm m) := ts.map (specializeTerm wire)

theorem specialize_term_eval {n m : Nat} (wire : Fin n → QWire m)
    (t : QTerm n) (x : Assignment m) :
    termEval x (specializeTerm wire t) = termEval (fun i => wireEval x (wire i)) t := by
  cases t with
  | constant v => rfl
  | linear v i => cases hi : wire i <;> simp [specializeTerm,specializeTerm.match_3,termEval,wireEval,hi]
  | product v i j =>
    cases hi : wire i <;> cases hj : wire j <;>
      simp [specializeTerm,specializeTerm.match_3,termEval,wireEval,hi,hj,Int.mul_comm,Int.mul_left_comm]

theorem specialize_terms_eval {n m : Nat} (wire : Fin n → QWire m)
    (ts : List (QTerm n)) (x : Assignment m) :
    termsEval (specializeTerms wire ts) x = termsEval ts (fun i => wireEval x (wire i)) := by
  unfold termsEval specializeTerms
  rw [List.map_map]
  congr 1
  apply List.map_congr_left
  intro t _
  exact specialize_term_eval wire t x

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

theorem covering_binary_value_source_bits (m j : Nat) (hj : j < 2^m) :
    binaryValue m (coveringSourceBits m j) = j := by
  obtain ⟨s,hs⟩ := binaryValue_covers m j hj
  rw [← hs,covering_source_bits_binary_value]

def hashFlatWord (W : Nat) (bits : Assignment W) : BitVec W :=
  BitVec.ofNat W (binaryValue W bits)

def hashWordBits (W : Nat) (word : BitVec W) : Assignment W :=
  fun i => word.getLsbD i.val

theorem hash_word_bits_value (W : Nat) (word : BitVec W) :
    binaryValue W (hashWordBits W word) = word.toNat :=
  covering_binary_value_source_bits W word.toNat word.isLt

theorem hash_word_bits_flat_word (W : Nat) (word : BitVec W) :
    hashFlatWord W (hashWordBits W word) = word := by
  apply BitVec.eq_of_toNat_eq
  rw [hashFlatWord, BitVec.toNat_ofNat, hash_word_bits_value, Nat.mod_eq_of_lt word.isLt]

def familyLeftWires (n m k : Nat) : Fin (n+m) → Fin (n+(m+k)) :=
  fun i => ⟨i.val,by have hi := i.isLt; omega⟩

def familyTailWires (n m k : Nat) : Fin (n+k) → Fin (n+(m+k)) :=
  fun i => if h : i.val < n then ⟨i.val,by omega⟩ else
    ⟨i.val+m,by have hi := i.isLt; omega⟩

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

theorem family_left_wires_assignment (n m k : Nat) (x : Assignment n)
    (s : Assignment m) (t : Assignment k) :
    (fun i => joinAssignment x (joinAssignment s t) (familyLeftWires n m k i)) =
      joinAssignment x s := by
  funext i
  by_cases hi : i.val < n
  · simp [familyLeftWires,joinAssignment,hi]
  · have hin : i.val-n < m := by have hb := i.isLt; omega
    simp [familyLeftWires,joinAssignment,hi,hin]

theorem family_tail_wires_assignment (n m k : Nat) (x : Assignment n)
    (s : Assignment m) (t : Assignment k) :
    (fun i => joinAssignment x (joinAssignment s t) (familyTailWires n m k i)) =
      joinAssignment x t := by
  funext i
  by_cases hi : i.val < n
  · simp [familyTailWires,joinAssignment,hi]
  · have hg : ¬ i.val+m < n := by omega
    have hin : ¬ i.val+m-n < m := by omega
    have he : i.val+m-n-m = i.val-n := by omega
    simp [familyTailWires,joinAssignment,hi,hg,hin,he]

def restrictPrimaryWires (r k m : Nat) (fixed : Assignment k) :
    Fin ((r+k)+m) → QWire (r+m) :=
  fun i => if h1 : i.val < r then .variable ⟨i.val,by omega⟩
    else if h2 : i.val < r+k then .constant (fixed ⟨i.val-r,by omega⟩)
    else .variable ⟨i.val-k,by have ht := i.isLt; omega⟩

theorem restrict_primary_wires_eval (r k m : Nat) (fixed : Assignment k)
    (x : Assignment r) (s : Assignment m) :
    (fun i => wireEval (joinAssignment x s) (restrictPrimaryWires r k m fixed i)) =
      joinAssignment (joinAssignment x fixed) s := by
  funext i
  by_cases h1 : i.val < r
  · have h2 : i.val < r+k := by omega
    simp [restrictPrimaryWires,wireEval,joinAssignment,h1,h2]
  · by_cases h2 : i.val < r+k
    · simp [restrictPrimaryWires,wireEval,joinAssignment,h1,h2]
    · have h3 : ¬ i.val-k < r := by omega
      simp [restrictPrimaryWires,wireEval,joinAssignment,h1,h2,h3]
      congr 1
      apply Fin.ext
      change i.val-k-r = i.val-(r+k)
      omega

def restrictPrimaryQubo (r k m : Nat) (fixed : Assignment k)
    (q : Quadratic ((r+k)+m)) : Quadratic (r+m) :=
  termsCompile (specializeTerms (restrictPrimaryWires r k m fixed) (quadraticTermList q))

theorem restrict_primary_qubo_eval (r k m : Nat) (fixed : Assignment k)
    (q : Quadratic ((r+k)+m)) (x : Assignment r) (s : Assignment m) :
    (restrictPrimaryQubo r k m fixed q).eval (joinAssignment x s) =
      q.eval (joinAssignment (joinAssignment x fixed) s) := by
  rw [restrictPrimaryQubo,termsCompile_correct,specialize_terms_eval,
    restrict_primary_wires_eval,quadratic_term_list_eval]

theorem restrict_primary_encodes (r k m : Nat) (fixed : Assignment k)
    (q : Quadratic ((r+k)+m)) (relation : Assignment (r+k) → Prop)
    (he : Encodes (fun (x : Assignment (r+k)) (s : Assignment m) =>
      q.eval (joinAssignment x s)) relation) :
    Encodes (fun (x : Assignment r) (s : Assignment m) =>
      (restrictPrimaryQubo r k m fixed q).eval (joinAssignment x s))
      (fun x => relation (joinAssignment x fixed)) := by
  refine ⟨?_,?_⟩
  · intro x s
    change 0 ≤ (restrictPrimaryQubo r k m fixed q).eval (joinAssignment x s)
    rw [restrict_primary_qubo_eval]
    exact he.nonnegative (joinAssignment x fixed) s
  · intro x
    simp only [restrict_primary_qubo_eval]
    exact he.zero_iff (joinAssignment x fixed)

structure CompiledConstraint (n : Nat) where
  auxiliaryCount : Nat
  qubo : Quadratic (n+auxiliaryCount)
  relation : Assignment n → Prop
  certificate : Encodes
    (fun (x : Assignment n) (s : Assignment auxiliaryCount) =>
      qubo.eval (joinAssignment x s)) relation

abbrev constraintFamilyAuxiliaryCount {n : Nat} :
    List (CompiledConstraint n) → Nat
  | [] => 0
  | c::cs => c.auxiliaryCount + constraintFamilyAuxiliaryCount cs

def constraintFamilyTerms {n : Nat} :
    (cs : List (CompiledConstraint n)) →
      List (QTerm (n+constraintFamilyAuxiliaryCount cs))
  | [] => []
  | c::cs =>
    reindexTerms
      (familyLeftWires n c.auxiliaryCount (constraintFamilyAuxiliaryCount cs))
      (quadraticTermList c.qubo) ++
    reindexTerms
      (familyTailWires n c.auxiliaryCount (constraintFamilyAuxiliaryCount cs))
      (constraintFamilyTerms cs)

def constraintFamilyQubo {n : Nat} (cs : List (CompiledConstraint n)) :
    Quadratic (n+constraintFamilyAuxiliaryCount cs) :=
  termsCompile (constraintFamilyTerms cs)

theorem constraint_family_qubo_join {n : Nat} (c : CompiledConstraint n)
    (cs : List (CompiledConstraint n)) (x : Assignment n)
    (s : Assignment c.auxiliaryCount)
    (t : Assignment (constraintFamilyAuxiliaryCount cs)) :
    (constraintFamilyQubo (c::cs)).eval
        (joinAssignment x (joinAssignment s t)) =
      c.qubo.eval (joinAssignment x s) +
      (constraintFamilyQubo cs).eval (joinAssignment x t) := by
  simp only [constraintFamilyQubo,termsCompile_correct]
  rw [constraintFamilyTerms,termsEval_append,reindex_terms_eval,reindex_terms_eval,
    family_left_wires_assignment,family_tail_wires_assignment,
    quadratic_term_list_eval]

theorem constraint_family_encodes {n : Nat} (cs : List (CompiledConstraint n)) :
    Encodes
      (fun (x : Assignment n) (s : Assignment (constraintFamilyAuxiliaryCount cs)) =>
        (constraintFamilyQubo cs).eval (joinAssignment x s))
      (fun x => ∀ c ∈ cs, c.relation x) := by
  induction cs with
  | nil =>
    refine ⟨?_,?_⟩
    · intro x s
      simp [constraintFamilyQubo,constraintFamilyTerms,termsCompile_correct,termsEval]
    · intro x
      constructor
      · intro _ c hc
        cases hc
      · intro _
        exact ⟨fun _ => false,by
          simp [constraintFamilyQubo,constraintFamilyTerms,termsCompile_correct,termsEval]⟩
  | cons c cs ih =>
    refine ⟨?_,?_⟩
    · intro x s
      change 0 ≤ (constraintFamilyQubo (c::cs)).eval (joinAssignment x s)
      let a : Assignment c.auxiliaryCount :=
        fun i => s (inputIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) i)
      let b : Assignment (constraintFamilyAuxiliaryCount cs) :=
        fun i => s (auxIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) i)
      have hs : joinAssignment a b = s := join_assignment_split _ _ s
      have ha := c.certificate.nonnegative x a
      have hb := ih.nonnegative x b
      rw [← hs,constraint_family_qubo_join]
      omega
    · intro x
      constructor
      · rintro ⟨s,hs⟩
        let a : Assignment c.auxiliaryCount :=
          fun i => s (inputIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) i)
        let b : Assignment (constraintFamilyAuxiliaryCount cs) :=
          fun i => s (auxIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) i)
        have hs' : joinAssignment a b = s := join_assignment_split _ _ s
        rw [← hs',constraint_family_qubo_join] at hs
        have ha := c.certificate.nonnegative x a
        have hb := ih.nonnegative x b
        have hca := (c.certificate.zero_iff x).mp ⟨a,by omega⟩
        have hcb := (ih.zero_iff x).mp ⟨b,by omega⟩
        intro d hd
        rcases List.mem_cons.mp hd with he | ht
        · subst d; exact hca
        · exact hcb d ht
      · intro hx
        obtain ⟨a,ha⟩ := (c.certificate.zero_iff x).mpr (hx c (by simp))
        obtain ⟨b,hb⟩ := (ih.zero_iff x).mpr
          (by intro d hd; exact hx d (by simp [hd]))
        exact ⟨joinAssignment a b,by rw [constraint_family_qubo_join,ha,hb]; rfl⟩

def reassociatePrimaryWires (n k m : Nat) : Fin ((n+k)+m) → Fin (n+(k+m)) :=
  fun i => ⟨i.val,by have hi := i.isLt; omega⟩

theorem reassociate_primary_assignment (n k m : Nat) (x : Assignment n)
    (r : Assignment k) (s : Assignment m) :
    (fun i => joinAssignment x (joinAssignment r s) (reassociatePrimaryWires n k m i)) =
      joinAssignment (joinAssignment x r) s := by
  funext i
  by_cases hn : i.val < n
  · have hnk : i.val < n+k := by omega
    simp [reassociatePrimaryWires,joinAssignment,hn,hnk]
  · by_cases hnk : i.val < n+k
    · have hk : i.val-n < k := by omega
      simp [reassociatePrimaryWires,joinAssignment,hn,hnk,hk]
    · have hk : ¬ i.val-n < k := by omega
      simp [reassociatePrimaryWires,joinAssignment,hn,hnk,hk]
      apply congrArg s
      apply Fin.ext
      change i.val-n-k = i.val-(n+k)
      omega

def existentialPrimaryQubo (n k m : Nat) (q : Quadratic ((n+k)+m)) :
    Quadratic (n+(k+m)) :=
  termsCompile (reindexTerms (reassociatePrimaryWires n k m) (quadraticTermList q))

theorem existential_primary_qubo_eval (n k m : Nat) (q : Quadratic ((n+k)+m))
    (x : Assignment n) (r : Assignment k) (s : Assignment m) :
    (existentialPrimaryQubo n k m q).eval
      (joinAssignment x (joinAssignment r s)) =
      q.eval (joinAssignment (joinAssignment x r) s) := by
  rw [existentialPrimaryQubo,termsCompile_correct,reindex_terms_eval,
    reassociate_primary_assignment,quadratic_term_list_eval]

theorem existential_primary_encodes (n k m : Nat)
    (q : Quadratic ((n+k)+m)) (relation : Assignment (n+k) → Prop)
    (he : Encodes
      (fun (z : Assignment (n+k)) (s : Assignment m) =>
        q.eval (joinAssignment z s)) relation) :
    Encodes
      (fun (x : Assignment n) (a : Assignment (k+m)) =>
        (existentialPrimaryQubo n k m q).eval (joinAssignment x a))
      (fun x => ∃ r : Assignment k, relation (joinAssignment x r)) := by
  refine ⟨?_,?_⟩
  · intro x a
    change 0 ≤ (existentialPrimaryQubo n k m q).eval (joinAssignment x a)
    let r : Assignment k := fun i => a (inputIndex k m i)
    let s : Assignment m := fun i => a (auxIndex k m i)
    have ha : joinAssignment r s = a := join_assignment_split _ _ a
    rw [← ha,existential_primary_qubo_eval]
    exact he.nonnegative (joinAssignment x r) s
  · intro x
    constructor
    · rintro ⟨a,ha⟩
      let r : Assignment k := fun i => a (inputIndex k m i)
      let s : Assignment m := fun i => a (auxIndex k m i)
      have heq : joinAssignment r s = a := join_assignment_split _ _ a
      rw [← heq,existential_primary_qubo_eval] at ha
      exact ⟨r,(he.zero_iff (joinAssignment x r)).mp ⟨s,ha⟩⟩
    · rintro ⟨r,hr⟩
      obtain ⟨s,hs⟩ := (he.zero_iff (joinAssignment x r)).mpr hr
      exact ⟨joinAssignment r s,by rw [existential_primary_qubo_eval]; exact hs⟩

def md5InternalBitIndex : Fin 3 → Fin 32 → Fin 96 :=
  Fin.cases (inputIndex 32 64)
    (Fin.cases (fun i => auxIndex 32 64 (inputIndex 32 32 i))
      (fun _ i => auxIndex 32 64 (auxIndex 32 32 i)))

def md5OperationWord (r : Assignment 96) (j : Fin 3) : Md5Word :=
  hashFlatWord 32 (fun i => r (md5InternalBitIndex j i))

def md5LiftExternal {P : Nat} (wire : Fin 32 → Fin P) : Fin 32 → Fin ((P+96)+32) :=
  fun i => inputIndex (P+96) 32 (inputIndex P 96 (wire i))

def md5LiftInternal (P : Nat) (j : Fin 3) : Fin 32 → Fin ((P+96)+32) :=
  fun i => inputIndex (P+96) 32 (auxIndex P 96 (md5InternalBitIndex j i))

def md5FourWords {P : Nat} (f a k m : Fin 32 → Fin P) : Fin 4 → Fin 32 → Fin P :=
  Fin.cases f (Fin.cases a (Fin.cases k (fun _ => m)))

def md5OperationWordsRelation {P : Nat} (op : Md5Operation)
    (a b c d message out : Fin 32 → Fin P) (x : Assignment P) (f s r : Md5Word) : Prop :=
  f = md5ReferenceFunction op.kind (hashFlatWord 32 (fun i => x (b i)))
      (hashFlatWord 32 (fun i => x (c i))) (hashFlatWord 32 (fun i => x (d i))) ∧
  ((f + hashFlatWord 32 (fun i => x (a i))) + BitVec.ofNat 32 op.addConstant) +
      hashFlatWord 32 (fun i => x (message i)) = s ∧
  r = s.rotateLeft op.shift ∧
  hashFlatWord 32 (fun i => x (b i)) + r = hashFlatWord 32 (fun i => x (out i))

theorem md5_operation_internal_witnesses {P : Nat} (op : Md5Operation)
    (a b c d message out : Fin 32 → Fin P) (x : Assignment P) :
    (∃ r : Assignment 96, md5OperationWordsRelation op a b c d message out x
      (md5OperationWord r 0) (md5OperationWord r 1) (md5OperationWord r 2)) ↔
      hashFlatWord 32 (fun i => x (out i)) = md5ReferenceUpdate op
        (hashFlatWord 32 (fun i => x (a i))) (hashFlatWord 32 (fun i => x (b i)))
        (hashFlatWord 32 (fun i => x (c i))) (hashFlatWord 32 (fun i => x (d i)))
        (hashFlatWord 32 (fun i => x (message i))) := by
  constructor
  · rintro ⟨r, hf, hsum, hrot, hout⟩
    rw [hrot, ← hsum, hf, md5_word_sum_order] at hout
    exact hout.symm
  · intro hx
    let f := md5ReferenceFunction op.kind (hashFlatWord 32 (fun i => x (b i)))
      (hashFlatWord 32 (fun i => x (c i))) (hashFlatWord 32 (fun i => x (d i)))
    let s := ((f + hashFlatWord 32 (fun i => x (a i))) + BitVec.ofNat 32 op.addConstant) +
      hashFlatWord 32 (fun i => x (message i))
    let r := s.rotateLeft op.shift
    let bits := joinAssignment (hashWordBits 32 f)
      (joinAssignment (hashWordBits 32 s) (hashWordBits 32 r))
    have hf : md5OperationWord bits 0 = f := by
      change hashFlatWord 32 (fun i => bits (inputIndex 32 64 i)) = f
      simpa only [bits, joinAssignment_input] using hash_word_bits_flat_word 32 f
    have hsum : md5OperationWord bits 1 = s := by
      change hashFlatWord 32 (fun i => bits (auxIndex 32 64 (inputIndex 32 32 i))) = s
      simpa only [bits, joinAssignment_aux, joinAssignment_input] using hash_word_bits_flat_word 32 s
    have hrot : md5OperationWord bits 2 = r := by
      change hashFlatWord 32 (fun i => bits (auxIndex 32 64 (auxIndex 32 32 i))) = r
      simpa only [bits, joinAssignment_aux] using hash_word_bits_flat_word 32 r
    refine ⟨bits, ?_⟩
    rw [hf, hsum, hrot]
    refine ⟨rfl, rfl, rfl, ?_⟩
    change hashFlatWord 32 (fun i => x (b i)) +
      (((f + hashFlatWord 32 (fun i => x (a i))) + BitVec.ofNat 32 op.addConstant) +
        hashFlatWord 32 (fun i => x (message i))).rotateLeft op.shift = _
    rw [md5_word_sum_order]
    exact hx.symm

structure Md5OperationComponents where
  wordFunction : {P : Nat} → Md5Kind → (Fin 32 → Fin P) → (Fin 32 → Fin P) →
    (Fin 32 → Fin P) → (Fin 32 → Fin P) → CompiledConstraint P
  wordAddition : {P : Nat} → Bool → (m k : Nat) → 0 < m → m ≤ 2^k →
    (Fin m → Fin 32 → Fin P) → (Fin 32 → Fin P) → CompiledConstraint P
  wordRotation : {P : Nat} → (s : Nat) → s < 32 →
    (Fin 32 → Fin P) → (Fin 32 → Fin P) → CompiledConstraint P
  function_relation : ∀ {P : Nat} (kind : Md5Kind) (b c d out : Fin 32 → Fin P)
      (x : Assignment P),
    (wordFunction kind b c d out).relation x ↔
      hashFlatWord 32 (fun i => x (out i)) =
        md5ReferenceFunction kind (hashFlatWord 32 (fun i => x (b i)))
          (hashFlatWord 32 (fun i => x (c i))) (hashFlatWord 32 (fun i => x (d i)))
  addition_relation : ∀ {P : Nat} (b6 : Bool) (m k : Nat)
      (hm : 0 < m) (hk : m ≤ 2^k) (a : Fin m → Fin 32 → Fin P)
      (out : Fin 32 → Fin P) (x : Assignment P),
    (wordAddition b6 m k hm hk a out).relation x ↔
      hashWordSum 32 m (fun j => hashFlatWord 32 (fun i => x (a j i))) =
        hashFlatWord 32 (fun i => x (out i))
  rotation_relation : ∀ {P : Nat} (s : Nat) (hs : s < 32) (input out : Fin 32 → Fin P)
      (x : Assignment P),
    (wordRotation s hs input out).relation x ↔
      hashFlatWord 32 (fun i => x (out i)) = (hashFlatWord 32 (fun i => x (input i))).rotateLeft s

def md5OperationConstraintsWith (parts : Md5OperationComponents) {P : Nat}
    (b6 : Bool) (op : Md5Operation) (hs : op.shift < 32)
    (a b c d message out : Fin 32 → Fin P) : List (CompiledConstraint ((P+96)+32)) :=
  [parts.wordFunction op.kind (md5LiftExternal b) (md5LiftExternal c)
      (md5LiftExternal d) (md5LiftInternal P 0),
   parts.wordAddition b6 4 2 (by omega) (by decide)
      (md5FourWords (md5LiftInternal P 0) (md5LiftExternal a)
        (auxIndex (P+96) 32) (md5LiftExternal message)) (md5LiftInternal P 1),
   parts.wordRotation op.shift hs (md5LiftInternal P 1) (md5LiftInternal P 2),
   parts.wordAddition b6 2 1 (by omega) (by decide)
      (Fin.cases (md5LiftExternal b) (fun _ => md5LiftInternal P 2)) (md5LiftExternal out)]

theorem md5_operation_constraints_relation_with (parts : Md5OperationComponents) {P : Nat} (b6 : Bool)
    (op : Md5Operation) (hs : op.shift < 32) (a b c d message out : Fin 32 → Fin P)
    (x : Assignment P) (r : Assignment 96) :
    (∀ q ∈ md5OperationConstraintsWith parts b6 op hs a b c d message out,
      q.relation (joinAssignment (joinAssignment x r)
        (hashWordBits 32 (BitVec.ofNat 32 op.addConstant)))) ↔
      md5OperationWordsRelation op a b c d message out x
        (md5OperationWord r 0) (md5OperationWord r 1) (md5OperationWord r 2) := by
  have h0 : ∀ (f a k m : Fin 32 → Fin ((P+96)+32)), md5FourWords f a k m 0 = f := fun _ _ _ _ => rfl
  have h1 : ∀ (f a k m : Fin 32 → Fin ((P+96)+32)), md5FourWords f a k m 1 = a := fun _ _ _ _ => rfl
  have h2 : ∀ (f a k m : Fin 32 → Fin ((P+96)+32)), md5FourWords f a k m 2 = k := fun _ _ _ _ => rfl
  have h3 : ∀ (f a k m : Fin 32 → Fin ((P+96)+32)), md5FourWords f a k m 3 = m := fun _ _ _ _ => rfl
  have ht : ∀ (b r : Fin 32 → Fin ((P+96)+32)),
      Fin.cases b (fun _ : Fin 1 => r) (1 : Fin 2) = r := fun _ _ => rfl
  simp only [md5OperationConstraintsWith, List.forall_mem_cons,
    parts.addition_relation, parts.function_relation,
    parts.rotation_relation, hash_word_sum_four, hash_word_sum_two,
    h0, h1, h2, h3, ht, Fin.cases_zero]
  simp only [md5LiftExternal, md5LiftInternal, joinAssignment_input,
    joinAssignment_aux, hash_word_bits_flat_word]
  constructor
  · rintro ⟨hf, hsum, hrot, hout, _⟩
    exact ⟨hf, hsum, hrot, hout⟩
  · rintro ⟨hf, hsum, hrot, hout⟩
    exact ⟨hf, hsum, hrot, hout, List.forall_mem_nil _⟩

def md5OperationAuxiliaryCountWith (parts : Md5OperationComponents) {P : Nat}
    (b6 : Bool) (op : Md5Operation) (hs : op.shift < 32)
    (a b c d message out : Fin 32 → Fin P) : Nat :=
  96 + constraintFamilyAuxiliaryCount (md5OperationConstraintsWith parts b6 op hs a b c d message out)

def md5OperationQuboWith (parts : Md5OperationComponents) {P : Nat}
    (b6 : Bool) (op : Md5Operation) (hs : op.shift < 32)
    (a b c d message out : Fin 32 → Fin P) :
    Quadratic (P + md5OperationAuxiliaryCountWith parts b6 op hs a b c d message out) :=
  existentialPrimaryQubo P 96 _
    (restrictPrimaryQubo (P+96) 32 _ (hashWordBits 32 (BitVec.ofNat 32 op.addConstant))
      (constraintFamilyQubo (md5OperationConstraintsWith parts b6 op hs a b c d message out)))

theorem md5_operation_qubo_encodes_with (parts : Md5OperationComponents) {P : Nat} (b6 : Bool) (op : Md5Operation)
    (hs : op.shift < 32) (a b c d message out : Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P)
      (s : Assignment (md5OperationAuxiliaryCountWith parts b6 op hs a b c d message out)) =>
        (md5OperationQuboWith parts b6 op hs a b c d message out).eval (joinAssignment x s))
      (fun x => hashFlatWord 32 (fun i => x (out i)) = md5ReferenceUpdate op
        (hashFlatWord 32 (fun i => x (a i))) (hashFlatWord 32 (fun i => x (b i)))
        (hashFlatWord 32 (fun i => x (c i))) (hashFlatWord 32 (fun i => x (d i)))
        (hashFlatWord 32 (fun i => x (message i)))) := by
  have family := constraint_family_encodes (md5OperationConstraintsWith parts b6 op hs a b c d message out)
  have restricted := restrict_primary_encodes (P+96) 32 _
    (hashWordBits 32 (BitVec.ofNat 32 op.addConstant)) _ _ family
  have hidden := existential_primary_encodes P 96 _ _ _ restricted
  refine ⟨hidden.nonnegative, ?_⟩
  intro x
  have relation := exists_congr
    (fun r => md5_operation_constraints_relation_with parts b6 op hs a b c d message out x r)
  exact (hidden.zero_iff x).trans
    (relation.trans (md5_operation_internal_witnesses op a b c d message out x))

theorem md5_operation_qubo_source_encodes_with (parts : Md5OperationComponents) {P : Nat} (b6 : Bool) (op : Md5Operation)
    (hs : op.shift < 32) (a b c d message out : Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P)
      (s : Assignment (md5OperationAuxiliaryCountWith parts b6 op hs a b c d message out)) =>
        (md5OperationQuboWith parts b6 op hs a b c d message out).eval (joinAssignment x s))
      (fun x => hashFlatWord 32 (fun i => x (out i)) = md5SourceUpdate op
        (hashFlatWord 32 (fun i => x (a i))) (hashFlatWord 32 (fun i => x (b i)))
        (hashFlatWord 32 (fun i => x (c i))) (hashFlatWord 32 (fun i => x (d i)))
        (hashFlatWord 32 (fun i => x (message i)))) := by
  simpa only [md5_source_update op hs] using md5_operation_qubo_encodes_with parts b6 op hs a b c d message out

end CryptoQUBO
