module
public import Std

/-!
# MD5 preimage composition

The initialized and padded encoders use the RFC block fold and exact bit and word
ports. The fixed-target encoder folds all 128 target bits into the polynomial.
The checked components expose the block-chain relation and polynomial restriction.
-/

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

def termCompile {n : Nat} : QTerm n → Quadratic n
  | .constant value => quadConstant n value
  | .linear value i => quadLinear value i
  | .product value i j =>
    if i = j then quadLinear value i
    else if i.val < j.val then quadPair value i j else quadPair value j i

def termsCompile {n : Nat} : List (QTerm n) → Quadratic n
  | [] => quadZero n
  | t :: ts => quadAdd (termCompile t) (termsCompile ts)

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

abbrev Md5Block := Fin 16 → Md5Word

structure Md5Registers where
  a : Md5Word
  b : Md5Word
  c : Md5Word
  d : Md5Word
  deriving DecidableEq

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

def md5SourceRotate (x : Md5Word) (s : Nat) : Md5Word :=
  (x <<< s) ||| (x >>> (32-s))

def md5SourceUpdate (op : Md5Operation) (a b c d message : Md5Word) : Md5Word :=
  b + md5SourceRotate (((md5SourceFunction op.kind b c d + a) +
    BitVec.ofNat 32 op.addConstant) + message) op.shift

def md5ReferenceUpdate (op : Md5Operation) (a b c d message : Md5Word) : Md5Word :=
  b + (((a + md5ReferenceFunction op.kind b c d) + message) +
    BitVec.ofNat 32 op.addConstant).rotateLeft op.shift

def md5NextPhase : Md5Phase → Md5Phase
  | .abcd => .dabc | .dabc => .cdab | .cdab => .bcda | .bcda => .abcd

def md5SourceStep (message : Md5Block) (op : Md5Operation) (r : Md5Registers) : Md5Registers :=
  ⟨r.d,md5SourceUpdate op r.a r.b r.c r.d (message op.word),r.b,r.c⟩

def md5ReferenceStep (message : Md5Block) (op : Md5Operation)
    (r : Md5Registers) : Md5Registers :=
  match op.phase with
  | .abcd => ⟨md5ReferenceUpdate op r.a r.b r.c r.d (message op.word),r.b,r.c,r.d⟩
  | .dabc => ⟨r.a,r.b,r.c,md5ReferenceUpdate op r.d r.a r.b r.c (message op.word)⟩
  | .cdab => ⟨r.a,r.b,md5ReferenceUpdate op r.c r.d r.a r.b (message op.word),r.d⟩
  | .bcda => ⟨r.a,md5ReferenceUpdate op r.b r.c r.d r.a (message op.word),r.c,r.d⟩

def md5SourceRun (message : Md5Block) : List Md5Operation → Md5Registers → Md5Registers
  | [],r => r
  | op::ops,r => md5SourceRun message ops (md5SourceStep message op r)

def md5ReferenceRun (message : Md5Block) : List Md5Operation → Md5Registers → Md5Registers
  | [],r => r
  | op::ops,r => md5ReferenceRun message ops (md5ReferenceStep message op r)

def md5FeedForward (initial result : Md5Registers) : Md5Registers :=
  ⟨initial.a+result.a,initial.b+result.b,initial.c+result.c,initial.d+result.d⟩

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

def quadraticTermList {n : Nat} (q : Quadratic n) : List (QTerm n) :=
  [.constant q.constant] ++
    (List.ofFn (fun i : Fin n => QTerm.linear (q.linear i) i)) ++
    (List.ofFn (fun i : Fin n => i)).flatMap
      (fun i => List.ofFn (fun j : Fin n =>
        QTerm.product (if i.val < j.val then q.pair i j else 0) i j))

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

theorem hash_flat_word_bits (W : Nat) (bits : Assignment W) :
    hashWordBits W (hashFlatWord W bits) = bits := by
  funext i
  change Nat.testBit (binaryValue W bits % 2^W) i.val = bits i
  rw [Nat.mod_eq_of_lt (binaryValue_bound W bits)]
  exact congrFun (covering_source_bits_binary_value W bits) i

theorem hash_word_bits_value (W : Nat) (word : BitVec W) :
    binaryValue W (hashWordBits W word) = word.toNat :=
  covering_binary_value_source_bits W word.toNat word.isLt

theorem hash_word_bits_flat_word (W : Nat) (word : BitVec W) :
    hashFlatWord W (hashWordBits W word) = word := by
  apply BitVec.eq_of_toNat_eq
  rw [hashFlatWord, BitVec.toNat_ofNat, hash_word_bits_value, Nat.mod_eq_of_lt word.isLt]

def restrictPrimaryWires (r k m : Nat) (fixed : Assignment k) :
    Fin ((r+k)+m) → QWire (r+m) :=
  fun i => if h1 : i.val < r then .variable ⟨i.val,by omega⟩
    else if h2 : i.val < r+k then .constant (fixed ⟨i.val-r,by omega⟩)
    else .variable ⟨i.val-k,by have ht := i.isLt; omega⟩

def restrictPrimaryQubo (r k m : Nat) (fixed : Assignment k)
    (q : Quadratic ((r+k)+m)) : Quadratic (r+m) :=
  termsCompile (specializeTerms (restrictPrimaryWires r k m fixed) (quadraticTermList q))

structure CompiledConstraint (n : Nat) where
  auxiliaryCount : Nat
  qubo : Quadratic (n+auxiliaryCount)
  relation : Assignment n → Prop
  certificate : Encodes
    (fun (x : Assignment n) (s : Assignment auxiliaryCount) =>
      qubo.eval (joinAssignment x s)) relation

def md5RunRegisters {P : Nat} (x : Assignment P) (a b c d : Fin 32 → Fin P) : Md5Registers :=
  ⟨hashFlatWord 32 (fun i => x (a i)), hashFlatWord 32 (fun i => x (b i)),
   hashFlatWord 32 (fun i => x (c i)), hashFlatWord 32 (fun i => x (d i))⟩

def md5RunMessage {P : Nat} (x : Assignment P) (message : Fin 16 → Fin 32 → Fin P) : Md5Block :=
  fun j => hashFlatWord 32 (fun i => x (message j i))

theorem md5PythonProgram._proof_1 : 0 < 16 := by decide
theorem md5PythonProgram._proof_2 : 1 < 16 := by decide
theorem md5PythonProgram._proof_3 : 2 < 16 := by decide
theorem md5PythonProgram._proof_4 : 3 < 16 := by decide
theorem md5PythonProgram._proof_5 : 4 < 16 := by decide
theorem md5PythonProgram._proof_6 : 11 < 16 := by decide
theorem md5PythonProgram._proof_7 : 9 < 16 := by decide
theorem md5PythonProgram._proof_8 : 8 < 16 := by decide
theorem md5PythonProgram._proof_9 : 15 < 16 := by decide
theorem md5PythonProgram._proof_10 : 6 < 16 := by decide
theorem md5PythonProgram._proof_11 : 13 < 16 := by decide
theorem md5PythonProgram._proof_12 : 12 < 16 := by decide
theorem md5PythonProgram._proof_13 : 10 < 16 := by decide
theorem md5PythonProgram._proof_14 : 7 < 16 := by decide
theorem md5PythonProgram._proof_15 : 14 < 16 := by decide
theorem md5PythonProgram._proof_16 : 5 < 16 := by decide

def md5RFCProgram : List Md5Operation :=
  [⟨.f, .abcd, ⟨0, md5PythonProgram._proof_1⟩, 7, 3614090360⟩,
   ⟨.f, .dabc, ⟨1, md5PythonProgram._proof_2⟩, 12, 3905402710⟩,
   ⟨.f, .cdab, ⟨2, md5PythonProgram._proof_3⟩, 17, 606105819⟩,
   ⟨.f, .bcda, ⟨3, md5PythonProgram._proof_4⟩, 22, 3250441966⟩,
   ⟨.f, .abcd, ⟨4, md5PythonProgram._proof_5⟩, 7, 4118548399⟩,
   ⟨.f, .dabc, ⟨5, md5PythonProgram._proof_16⟩, 12, 1200080426⟩,
   ⟨.f, .cdab, ⟨6, md5PythonProgram._proof_10⟩, 17, 2821735955⟩,
   ⟨.f, .bcda, ⟨7, md5PythonProgram._proof_14⟩, 22, 4249261313⟩,
   ⟨.f, .abcd, ⟨8, md5PythonProgram._proof_8⟩, 7, 1770035416⟩,
   ⟨.f, .dabc, ⟨9, md5PythonProgram._proof_7⟩, 12, 2336552879⟩,
   ⟨.f, .cdab, ⟨10, md5PythonProgram._proof_13⟩, 17, 4294925233⟩,
   ⟨.f, .bcda, ⟨11, md5PythonProgram._proof_6⟩, 22, 2304563134⟩,
   ⟨.f, .abcd, ⟨12, md5PythonProgram._proof_12⟩, 7, 1804603682⟩,
   ⟨.f, .dabc, ⟨13, md5PythonProgram._proof_11⟩, 12, 4254626195⟩,
   ⟨.f, .cdab, ⟨14, md5PythonProgram._proof_15⟩, 17, 2792965006⟩,
   ⟨.f, .bcda, ⟨15, md5PythonProgram._proof_9⟩, 22, 1236535329⟩,
   ⟨.g, .abcd, ⟨1, md5PythonProgram._proof_2⟩, 5, 4129170786⟩,
   ⟨.g, .dabc, ⟨6, md5PythonProgram._proof_10⟩, 9, 3225465664⟩,
   ⟨.g, .cdab, ⟨11, md5PythonProgram._proof_6⟩, 14, 643717713⟩,
   ⟨.g, .bcda, ⟨0, md5PythonProgram._proof_1⟩, 20, 3921069994⟩,
   ⟨.g, .abcd, ⟨5, md5PythonProgram._proof_16⟩, 5, 3593408605⟩,
   ⟨.g, .dabc, ⟨10, md5PythonProgram._proof_13⟩, 9, 38016083⟩,
   ⟨.g, .cdab, ⟨15, md5PythonProgram._proof_9⟩, 14, 3634488961⟩,
   ⟨.g, .bcda, ⟨4, md5PythonProgram._proof_5⟩, 20, 3889429448⟩,
   ⟨.g, .abcd, ⟨9, md5PythonProgram._proof_7⟩, 5, 568446438⟩,
   ⟨.g, .dabc, ⟨14, md5PythonProgram._proof_15⟩, 9, 3275163606⟩,
   ⟨.g, .cdab, ⟨3, md5PythonProgram._proof_4⟩, 14, 4107603335⟩,
   ⟨.g, .bcda, ⟨8, md5PythonProgram._proof_8⟩, 20, 1163531501⟩,
   ⟨.g, .abcd, ⟨13, md5PythonProgram._proof_11⟩, 5, 2850285829⟩,
   ⟨.g, .dabc, ⟨2, md5PythonProgram._proof_3⟩, 9, 4243563512⟩,
   ⟨.g, .cdab, ⟨7, md5PythonProgram._proof_14⟩, 14, 1735328473⟩,
   ⟨.g, .bcda, ⟨12, md5PythonProgram._proof_12⟩, 20, 2368359562⟩,
   ⟨.h, .abcd, ⟨5, md5PythonProgram._proof_16⟩, 4, 4294588738⟩,
   ⟨.h, .dabc, ⟨8, md5PythonProgram._proof_8⟩, 11, 2272392833⟩,
   ⟨.h, .cdab, ⟨11, md5PythonProgram._proof_6⟩, 16, 1839030562⟩,
   ⟨.h, .bcda, ⟨14, md5PythonProgram._proof_15⟩, 23, 4259657740⟩,
   ⟨.h, .abcd, ⟨1, md5PythonProgram._proof_2⟩, 4, 2763975236⟩,
   ⟨.h, .dabc, ⟨4, md5PythonProgram._proof_5⟩, 11, 1272893353⟩,
   ⟨.h, .cdab, ⟨7, md5PythonProgram._proof_14⟩, 16, 4139469664⟩,
   ⟨.h, .bcda, ⟨10, md5PythonProgram._proof_13⟩, 23, 3200236656⟩,
   ⟨.h, .abcd, ⟨13, md5PythonProgram._proof_11⟩, 4, 681279174⟩,
   ⟨.h, .dabc, ⟨0, md5PythonProgram._proof_1⟩, 11, 3936430074⟩,
   ⟨.h, .cdab, ⟨3, md5PythonProgram._proof_4⟩, 16, 3572445317⟩,
   ⟨.h, .bcda, ⟨6, md5PythonProgram._proof_10⟩, 23, 76029189⟩,
   ⟨.h, .abcd, ⟨9, md5PythonProgram._proof_7⟩, 4, 3654602809⟩,
   ⟨.h, .dabc, ⟨12, md5PythonProgram._proof_12⟩, 11, 3873151461⟩,
   ⟨.h, .cdab, ⟨15, md5PythonProgram._proof_9⟩, 16, 530742520⟩,
   ⟨.h, .bcda, ⟨2, md5PythonProgram._proof_3⟩, 23, 3299628645⟩,
   ⟨.i, .abcd, ⟨0, md5PythonProgram._proof_1⟩, 6, 4096336452⟩,
   ⟨.i, .dabc, ⟨7, md5PythonProgram._proof_14⟩, 10, 1126891415⟩,
   ⟨.i, .cdab, ⟨14, md5PythonProgram._proof_15⟩, 15, 2878612391⟩,
   ⟨.i, .bcda, ⟨5, md5PythonProgram._proof_16⟩, 21, 4237533241⟩,
   ⟨.i, .abcd, ⟨12, md5PythonProgram._proof_12⟩, 6, 1700485571⟩,
   ⟨.i, .dabc, ⟨3, md5PythonProgram._proof_4⟩, 10, 2399980690⟩,
   ⟨.i, .cdab, ⟨10, md5PythonProgram._proof_13⟩, 15, 4293915773⟩,
   ⟨.i, .bcda, ⟨1, md5PythonProgram._proof_2⟩, 21, 2240044497⟩,
   ⟨.i, .abcd, ⟨8, md5PythonProgram._proof_8⟩, 6, 1873313359⟩,
   ⟨.i, .dabc, ⟨15, md5PythonProgram._proof_9⟩, 10, 4264355552⟩,
   ⟨.i, .cdab, ⟨6, md5PythonProgram._proof_10⟩, 15, 2734768916⟩,
   ⟨.i, .bcda, ⟨13, md5PythonProgram._proof_11⟩, 21, 1309151649⟩,
   ⟨.i, .abcd, ⟨4, md5PythonProgram._proof_5⟩, 6, 4149444226⟩,
   ⟨.i, .dabc, ⟨11, md5PythonProgram._proof_6⟩, 10, 3174756917⟩,
   ⟨.i, .cdab, ⟨2, md5PythonProgram._proof_3⟩, 15, 718787259⟩,
   ⟨.i, .bcda, ⟨9, md5PythonProgram._proof_7⟩, 21, 3951481745⟩]

def md5RFCInitial : Md5Registers :=
  ⟨BitVec.ofNat 32 1732584193, BitVec.ofNat 32 4023233417, BitVec.ofNat 32 2562383102, BitVec.ofNat 32 271733878⟩

def md5RFCCompress (initial : Md5Registers) (block : Md5Block) : Md5Registers :=
  md5FeedForward initial (md5ReferenceRun block md5RFCProgram initial)

def md5RFCBlocks (blocks : List Md5Block) : Md5Registers :=
  blocks.foldl md5RFCCompress md5RFCInitial

def md5FourWordIndex : Fin 4 → Fin 32 → Fin 128 :=
  Fin.cases (inputIndex 32 96)
    (Fin.cases (fun i => auxIndex 32 96 (inputIndex 32 64 i))
      (Fin.cases (fun i => auxIndex 32 96 (auxIndex 32 64 (inputIndex 32 32 i)))
        (fun _ i => auxIndex 32 96 (auxIndex 32 64 (auxIndex 32 32 i)))))

def md5FourWordBits (words : Fin 4 → Md5Word) : Assignment 128 :=
  joinAssignment (hashWordBits 32 (words 0))
    (joinAssignment (hashWordBits 32 (words 1))
      (joinAssignment (hashWordBits 32 (words 2)) (hashWordBits 32 (words 3))))

theorem md5_four_word_bits_word (words : Fin 4 → Md5Word) (j : Fin 4) :
    hashFlatWord 32 (fun i => md5FourWordBits words (md5FourWordIndex j i)) = words j := by
  have hj : j = 0 ∨ j = 1 ∨ j = 2 ∨ j = 3 := by omega
  rcases hj with rfl | rfl | rfl | rfl
  · have hi : md5FourWordIndex (0 : Fin 4) = inputIndex 32 96 := rfl
    simp only [hi, md5FourWordBits, joinAssignment_input, hash_word_bits_flat_word]
  · have hi : md5FourWordIndex (1 : Fin 4) =
        fun i => auxIndex 32 96 (inputIndex 32 64 i) := rfl
    simp only [hi, md5FourWordBits, joinAssignment_aux, joinAssignment_input, hash_word_bits_flat_word]
  · have hi : md5FourWordIndex (2 : Fin 4) =
        fun i => auxIndex 32 96 (auxIndex 32 64 (inputIndex 32 32 i)) := rfl
    simp only [hi, md5FourWordBits, joinAssignment_aux, joinAssignment_input, hash_word_bits_flat_word]
  · have hi : md5FourWordIndex (3 : Fin 4) =
        fun i => auxIndex 32 96 (auxIndex 32 64 (auxIndex 32 32 i)) := rfl
    simp only [hi, md5FourWordBits, joinAssignment_aux, hash_word_bits_flat_word]

def md5InitialBits : Assignment 128 :=
  md5FourWordBits (Fin.cases md5RFCInitial.a
    (Fin.cases md5RFCInitial.b (Fin.cases md5RFCInitial.c (fun _ => md5RFCInitial.d))))

abbrev Md5Byte := BitVec 8

def md5LengthBytes (bits : Nat) : List Md5Byte :=
  List.ofFn (fun i : Fin 8 => BitVec.ofNat 8 ((BitVec.ofNat 64 bits).toNat >>> (8*i.val)))

def md5LittleEndianWord (message : List Md5Byte) (offset : Nat) : Md5Word :=
  BitVec.ofNat 32 ((message.getD offset 0).toNat +
    256*(message.getD (offset+1) 0).toNat +
    65536*(message.getD (offset+2) 0).toNat +
    16777216*(message.getD (offset+3) 0).toNat)

def md5ByteBlocks (message : List Md5Byte) : List Md5Block :=
  List.ofFn (fun chunk : Fin (message.length/64) =>
    fun word : Fin 16 => md5LittleEndianWord message (64*chunk.val+4*word.val))

def md5ZeroBitCount (n : Nat) : Nat := (959-n%512)%512

def md5RFCBitPadding (message : List Bool) : List Bool :=
  message ++ [true] ++ List.replicate (md5ZeroBitCount message.length) false

def md5WordBytes (word : Md5Word) : List Md5Byte :=
  List.ofFn (fun byte : Fin 4 => BitVec.ofNat 8 (word.toNat >>> (8*byte.val)))

def md5DigestBytes (state : Md5Registers) : List Md5Byte :=
  md5WordBytes state.a ++ md5WordBytes state.b ++ md5WordBytes state.c ++ md5WordBytes state.d

theorem md5_word_bytes_length (word : Md5Word) : (md5WordBytes word).length=4 := by
  simp only [md5WordBytes,List.length_ofFn]

theorem md5_word_bytes_decode (word : Md5Word) :
    md5LittleEndianWord (md5WordBytes word) 0=word := by
  apply BitVec.eq_of_toNat_eq
  simp [md5LittleEndianWord,md5WordBytes,List.ofFn_succ,List.getD,
    Nat.shiftRight_eq_div_pow,BitVec.toNat_ofNat]
  have h := word.isLt
  omega

theorem md5_word_bytes_injective (a b : Md5Word) : md5WordBytes a=md5WordBytes b ↔ a=b := by
  constructor
  · intro h
    have he := congrArg (fun bytes => md5LittleEndianWord bytes 0) h
    simpa only [md5_word_bytes_decode] using he
  · intro h;rw [h]

def md5HexDigit (digit : Fin 16) : Char :=
  ['0','1','2','3','4','5','6','7','8','9','a','b','c','d','e','f'].getD digit.val '0'

def md5ParseHexDigit (digit : Char) : Option (Fin 16) :=
  match digit with
  | '0' => some 0 | '1' => some 1 | '2' => some 2 | '3' => some 3
  | '4' => some 4 | '5' => some 5 | '6' => some 6 | '7' => some 7
  | '8' => some 8 | '9' => some 9 | 'a' => some 10 | 'b' => some 11
  | 'c' => some 12 | 'd' => some 13 | 'e' => some 14 | 'f' => some 15
  | _ => none

theorem md5_hex_digit_inverse : ∀ digit : Fin 16, md5ParseHexDigit (md5HexDigit digit)=some digit := by
  decide +kernel

def md5HexHigh (byte : Md5Byte) : Fin 16 := ⟨byte.toNat/16,by have h:=byte.isLt;omega⟩

theorem md5HexLow._proof_1 : 0 < 16 := by decide

theorem md5HexLow._proof_2 (byte : Md5Byte) : byte.toNat % 16 < 16 :=
  Nat.mod_lt byte.toNat md5HexLow._proof_1

def md5HexLow (byte : Md5Byte) : Fin 16 := ⟨byte.toNat % 16, md5HexLow._proof_2 byte⟩

def md5NatFromBytes (bytes : List Md5Byte) : Nat :=
  match bytes with
  | [] => 0
  | b::bytes => b.toNat+256*md5NatFromBytes bytes

def md5HexBytes : List Md5Byte → List Char
  | [] => []
  | byte::bytes => md5HexDigit (md5HexHigh byte)::md5HexDigit (md5HexLow byte)::md5HexBytes bytes

def md5ParseHexBytes : List Char → Option (List Md5Byte)
  | [] => some []
  | [_] => none
  | hi::lo::chars => do
    let high ← md5ParseHexDigit hi
    let low ← md5ParseHexDigit lo
    let bytes ← md5ParseHexBytes chars
    pure (BitVec.ofNat 8 (16*high.val+low.val)::bytes)

theorem md5_hex_byte_reconstruction (byte : Md5Byte) :
    BitVec.ofNat 8 (16*(md5HexHigh byte).val+(md5HexLow byte).val)=byte := by
  apply BitVec.eq_of_toNat_eq
  simp only [md5HexHigh,md5HexLow,BitVec.toNat_ofNat]
  have h := byte.isLt
  omega

theorem md5_hex_bytes_inverse (bytes : List Md5Byte) :
    md5ParseHexBytes (md5HexBytes bytes)=some bytes := by
  induction bytes with
  | nil => rfl
  | cons byte bytes ih =>
    simp only [md5HexBytes,md5ParseHexBytes,md5_hex_digit_inverse,ih,
      Option.pure_def,md5_hex_byte_reconstruction,Bind.bind,Option.bind]

theorem md5_hex_bytes_injective (a b : List Md5Byte) : md5HexBytes a=md5HexBytes b ↔ a=b := by
  constructor
  · intro h
    have he := congrArg md5ParseHexBytes h
    simpa only [md5_hex_bytes_inverse,Option.some.injEq] using he
  · intro h;rw [h]

abbrev ShaByte := BitVec 8

def shaVectorBits {width : Nat} (word : BitVec width) : List Bool :=
  List.ofFn (fun i : Fin width => word.getMsbD i.val)

def shaBitsVector (width : Nat) (bits : List Bool) (offset : Nat) : BitVec width :=
  (BitVec.ofBoolListBE (List.ofFn (fun i : Fin width => bits.getD (offset+i.val) false))).cast (by simp)

theorem sha_bits_vector_bit (width : Nat) (bits : List Bool) (offset : Nat) (i : Fin width) :
    (shaBitsVector width bits offset).getMsbD i.val=bits.getD (offset+i.val) false := by
  unfold shaBitsVector
  rw [BitVec.getMsbD_cast,BitVec.getMsbD_ofBoolListBE]
  simp [List.getD,i.isLt]

def hashByteBits (bytes : List ShaByte) : List Bool := bytes.flatMap shaVectorBits

theorem hash_bitvec_append_nat {n m : Nat} (a : BitVec n) (b : BitVec m) :
    (a ++ b).toNat = a.toNat * 2^m + b.toNat := by
  rw [BitVec.toNat_append, ← Nat.shiftLeft_add_eq_or_of_lt b.isLt, Nat.shiftLeft_eq]

def hashBitsBytes (bits : List Bool) : List ShaByte :=
  List.ofFn (fun i : Fin (bits.length / 8) => shaBitsVector 8 bits (8 * i.val))

theorem hash_bits_bytes_length (bits : List Bool) :
    (hashBitsBytes bits).length = bits.length / 8 := by
  simp only [hashBitsBytes, List.length_ofFn]

def md5RFCFullBitPadding (message : List Bool) : List Bool :=
  md5RFCBitPadding message ++ hashByteBits (md5LengthBytes message.length)

def md5BitBlocks (bits : List Bool) : List (Fin 16 → Md5Word) :=
  md5ByteBlocks (hashBitsBytes bits)

def md5RFCBitDigest (message : List Bool) : List Char :=
  md5HexBytes (md5DigestBytes (md5RFCBlocks (md5BitBlocks (md5RFCFullBitPadding message))))

theorem md5_little_endian_word_bit (bytes : List Md5Byte) (offset : Nat) (i : Fin 32) :
    (md5LittleEndianWord bytes offset).getLsbD i.val =
      (bytes.getD (offset + i.val / 8) 0).getLsbD (i.val % 8) := by
  let a := bytes.getD offset 0
  let b := bytes.getD (offset+1) 0
  let c := bytes.getD (offset+2) 0
  let d := bytes.getD (offset+3) 0
  have hp : md5LittleEndianWord bytes offset = ((d ++ c) ++ b) ++ a := by
    apply BitVec.eq_of_toNat_eq
    simp only [md5LittleEndianWord, BitVec.toNat_ofNat, hash_bitvec_append_nat, Nat.reducePow]
    have ha := a.isLt
    have hb := b.isLt
    have hc := c.isLt
    have hd := d.isLt
    change (a.toNat+256*b.toNat+65536*c.toNat+16777216*d.toNat)%4294967296 = _
    omega
  rw [hp]
  simp only [BitVec.getLsbD_append]
  by_cases h8 : i.val < 8
  · have hq : i.val / 8 = 0 := by omega
    have hr : i.val % 8 = i.val := by omega
    simp only [h8, ↓reduceIte, hq, hr, Nat.add_zero, a]
  · by_cases h16 : i.val - 8 < 8
    · have hq : i.val / 8 = 1 := by omega
      have hr : i.val % 8 = i.val - 8 := by omega
      simp only [h8, h16, ↓reduceIte, hq, hr, b]
    · have h32 := i.isLt
      by_cases h24 : i.val - 8 - 8 < 8
      · have hq : i.val / 8 = 2 := by omega
        have hr : i.val % 8 = i.val - 8 - 8 := by omega
        simp only [h8, h16, h24, ↓reduceIte, hq, hr, c]
      · have hq : i.val / 8 = 3 := by omega
        have hr : i.val % 8 = i.val - 8 - 8 - 8 := by omega
        simp only [h8, h16, h24, ↓reduceIte, hq, hr, d]

theorem md5_packed_byte_bit (bits : List Bool) (k : Nat) (hk : k < bits.length / 8)
    (i : Fin 8) :
    ((hashBitsBytes bits).getD k 0).getLsbD i.val =
      bits.getD (8*k+(7-i.val)) false := by
  simp only [hashBitsBytes, List.getD, List.getElem?_ofFn, hk, ↓reduceDIte, Option.getD_some]
  rw [BitVec.getLsbD_eq_getMsbD]
  have hi := i.isLt
  have hm : 8-1-i.val = 7-i.val := by omega
  have hj : 7-i.val < 8 := by omega
  simp only [hi, decide_true, Bool.true_and, hm]
  exact sha_bits_vector_bit 8 bits (8*k) ⟨7-i.val,hj⟩

theorem md5_packed_little_endian_bit (bits : List Bool) (offset : Nat)
    (h : offset+4 ≤ bits.length / 8) (i : Fin 32) :
    (md5LittleEndianWord (hashBitsBytes bits) offset).getLsbD i.val =
      bits.getD (8*(offset+i.val/8)+(7-i.val%8)) false := by
  rw [md5_little_endian_word_bit]
  have hi := i.isLt
  exact md5_packed_byte_bit bits (offset+i.val/8) (by omega) ⟨i.val%8,by omega⟩

def md5WireBlocks {P : Nat} (bits : List (Fin P)) (fallback : Fin P) :
    List (Fin 16 → Fin 32 → Fin P) :=
  List.ofFn (fun chunk : Fin (bits.length/8/64) => fun word : Fin 16 => fun bit : Fin 32 =>
    bits.getD (8*(64*chunk.val+4*word.val+bit.val/8)+(7-bit.val%8)) fallback)

theorem md5_wire_blocks_eval {P : Nat} (bits : List (Fin P)) (fallback : Fin P)
    (x : Assignment P) :
    (md5WireBlocks bits fallback).map (md5RunMessage x) = md5BitBlocks (bits.map x) := by
  unfold md5WireBlocks md5BitBlocks md5ByteBlocks
  apply List.ext_getElem
  · simp only [List.length_map, List.length_ofFn, hash_bits_bytes_length]
  · intro k hk hj
    have hchunk : k < bits.length/8/64 := by
      simpa only [List.length_map, List.length_ofFn] using hk
    simp only [List.getElem_map, List.getElem_ofFn]
    funext word
    apply BitVec.eq_of_getLsbD_eq
    intro i hi
    change (hashFlatWord 32 (fun j => x (bits.getD
      (8*(64*k+4*word.val+j.val/8)+(7-j.val%8)) fallback))).getLsbD i = _
    rw [show (hashFlatWord 32 (fun j => x (bits.getD
      (8*(64*k+4*word.val+j.val/8)+(7-j.val%8)) fallback))).getLsbD i =
        x (bits.getD (8*(64*k+4*word.val+i/8)+(7-i%8)) fallback) from
      congrFun (hash_flat_word_bits 32 _) ⟨i,hi⟩]
    have hw := word.isLt
    have hoff : 64*k+4*word.val+4 ≤ (bits.map x).length/8 := by
      simp only [List.length_map]
      omega
    rw [md5_packed_little_endian_bit (bits.map x) (64*k+4*word.val) hoff ⟨i,hi⟩]
    have hp : 8*(64*k+4*word.val+i/8)+(7-i%8) < bits.length := by omega
    have hp' : 8*(64*k+4*word.val+i/8)+(7-i%8) < (bits.map x).length := by
      simpa only [List.length_map] using hp
    simp only [List.getD, List.getElem?_eq_getElem hp, List.getElem?_eq_getElem hp',
      Option.getD_some, List.getElem_map]

def md5PaddingBits : Assignment 2 := fun i => decide (i.val = 1)

def md5PaddedWires {P : Nat} (message : List (Fin P)) : List (Fin (P+2)) :=
  message.map (inputIndex P 2) ++ [auxIndex P 2 1] ++
    List.replicate (md5ZeroBitCount message.length) (auxIndex P 2 0) ++
    (hashByteBits (md5LengthBytes message.length)).map
      (fun b => if b then auxIndex P 2 1 else auxIndex P 2 0)

theorem md5_padded_wires_eval {P : Nat} (message : List (Fin P)) (x : Assignment P) :
    (md5PaddedWires message).map (joinAssignment x md5PaddingBits) =
      md5RFCFullBitPadding (message.map x) := by
  have hc : ∀ b : Bool, joinAssignment x md5PaddingBits
      (if b then auxIndex P 2 1 else auxIndex P 2 0) = b := by
    intro b
    cases b <;> simp [joinAssignment_aux, md5PaddingBits]
  simp only [md5PaddedWires, List.map_append, List.map_map, List.map_cons,
    List.map_nil, List.map_replicate, Function.comp_def, joinAssignment_input,
    joinAssignment_aux, hc, md5PaddingBits, Fin.val_one, Fin.val_zero, decide_true]
  simp [md5RFCFullBitPadding, md5RFCBitPadding]

theorem md5_digest_bytes_injective (a b : Md5Registers) :
    md5DigestBytes a = md5DigestBytes b ↔ a = b := by
  constructor
  · intro h
    change (md5WordBytes a.a ++ md5WordBytes a.b ++ md5WordBytes a.c) ++ md5WordBytes a.d =
      (md5WordBytes b.a ++ md5WordBytes b.b ++ md5WordBytes b.c) ++ md5WordBytes b.d at h
    have hd := List.append_inj' h (by simp only [md5_word_bytes_length])
    have hc := List.append_inj' hd.1 (by simp only [md5_word_bytes_length])
    have hb := List.append_inj' hc.1 (by simp only [md5_word_bytes_length])
    have ha' := (md5_word_bytes_injective a.a b.a).mp hb.1
    have hb' := (md5_word_bytes_injective a.b b.b).mp hb.2
    have hc' := (md5_word_bytes_injective a.c b.c).mp hc.2
    have hd' := (md5_word_bytes_injective a.d b.d).mp hd.2
    cases a
    cases b
    simp only [Md5Registers.mk.injEq] at *
    exact ⟨ha',hb',hc',hd'⟩
  · intro h
    rw [h]

theorem md5_state_hex_injective (a b : Md5Registers) :
    md5HexBytes (md5DigestBytes a) = md5HexBytes (md5DigestBytes b) ↔ a = b := by
  rw [md5_hex_bytes_injective, md5_digest_bytes_injective]

-- Preserve the index proof names used in the canonical exported definitions.
theorem md5SymbolicDigestConstraint._proof_1 : NeZero (3+1) := ⟨by decide⟩

def md5TargetState (target : Assignment 128) : Md5Registers :=
  md5RunRegisters target
    (md5FourWordIndex (@OfNat.ofNat (Fin 4) (nat_lit 0)
      (@Fin.instOfNat 4 md5SymbolicDigestConstraint._proof_1 (nat_lit 0))))
    (md5FourWordIndex (@OfNat.ofNat (Fin 4) (nat_lit 1)
      (@Fin.instOfNat 4 md5SymbolicDigestConstraint._proof_1 (nat_lit 1))))

    (md5FourWordIndex (@OfNat.ofNat (Fin 4) (nat_lit 2)
      (@Fin.instOfNat 4 md5SymbolicDigestConstraint._proof_1 (nat_lit 2))))
    (md5FourWordIndex (@OfNat.ofNat (Fin 4) (nat_lit 3)
      (@Fin.instOfNat 4 md5SymbolicDigestConstraint._proof_1 (nat_lit 3))))

structure Md5PreimageComposition where
  blockChain : {P : Nat} → Bool → List (Fin 16 → Fin 32 → Fin P) →
    (Fin 4 → Fin 32 → Fin P) → (Fin 4 → Fin 32 → Fin P) → CompiledConstraint P
  block_relation : ∀ {P : Nat} (b6 : Bool) (blocks : List (Fin 16 → Fin 32 → Fin P))
      (input out : Fin 4 → Fin 32 → Fin P) (x : Assignment P),
    (blockChain b6 blocks input out).relation x ↔
      md5RunRegisters x (out 0) (out 1) (out 2) (out 3) =
        (blocks.map (md5RunMessage x)).foldl md5RFCCompress
          (md5RunRegisters x (input 0) (input 1) (input 2) (input 3))
  restrict_encodes : ∀ (r k m : Nat) (fixed : Assignment k)
      (q : Quadratic ((r+k)+m)) (relation : Assignment (r+k) → Prop),
    Encodes (fun (x : Assignment (r+k)) (s : Assignment m) => q.eval (joinAssignment x s)) relation →
    Encodes (fun (x : Assignment r) (s : Assignment m) =>
      (restrictPrimaryQubo r k m fixed q).eval (joinAssignment x s))
      (fun x => relation (joinAssignment x fixed))

def md5InitialChainWith (parts : Md5PreimageComposition) {P : Nat} (b6 : Bool)
    (blocks : List (Fin 16 → Fin 32 → Fin P)) (out : Fin 4 → Fin 32 → Fin P) :
    CompiledConstraint (P+128) :=
  parts.blockChain b6
    (blocks.map (fun msg j i => inputIndex P 128 (msg j i)))
    (fun j i => auxIndex P 128 (md5FourWordIndex j i))
    (fun j i => inputIndex P 128 (out j i))

def md5InitialBlocksQuboWith (parts : Md5PreimageComposition) {P : Nat} (b6 : Bool)
    (blocks : List (Fin 16 → Fin 32 → Fin P)) (out : Fin 4 → Fin 32 → Fin P) :
    Quadratic (P + (md5InitialChainWith parts b6 blocks out).auxiliaryCount) :=
  restrictPrimaryQubo P 128 _ md5InitialBits (md5InitialChainWith parts b6 blocks out).qubo

theorem md5_initial_blocks_qubo_encodes_with (parts : Md5PreimageComposition) {P : Nat} (b6 : Bool)
    (blocks : List (Fin 16 → Fin 32 → Fin P)) (out : Fin 4 → Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P)
      (s : Assignment (md5InitialChainWith parts b6 blocks out).auxiliaryCount) =>
        (md5InitialBlocksQuboWith parts b6 blocks out).eval (joinAssignment x s))
      (fun x => md5RunRegisters x (out 0) (out 1) (out 2) (out 3) =
        md5RFCBlocks (blocks.map (md5RunMessage x))) := by
  have he := parts.restrict_encodes P 128 _ md5InitialBits _ _
    (md5InitialChainWith parts b6 blocks out).certificate
  refine ⟨he.nonnegative, ?_⟩
  intro x
  have hmsg : ∀ msg : Fin 16 → Fin 32 → Fin P,
      md5RunMessage (joinAssignment x md5InitialBits)
        (fun j i => inputIndex P 128 (msg j i)) = md5RunMessage x msg := by
    intro msg
    funext j
    change hashFlatWord 32 (fun i => joinAssignment x md5InitialBits (inputIndex P 128 (msg j i))) =
      hashFlatWord 32 (fun i => x (msg j i))
    simp only [joinAssignment_input]
  have hm : (blocks.map (fun msg j i => inputIndex P 128 (msg j i))).map
      (md5RunMessage (joinAssignment x md5InitialBits)) = blocks.map (md5RunMessage x) := by
    simp only [List.map_map, Function.comp_def, hmsg]
  have hiv : md5RunRegisters (joinAssignment x md5InitialBits)
      (fun i => auxIndex P 128 (md5FourWordIndex 0 i))
      (fun i => auxIndex P 128 (md5FourWordIndex 1 i))
      (fun i => auxIndex P 128 (md5FourWordIndex 2 i))
      (fun i => auxIndex P 128 (md5FourWordIndex 3 i)) = md5RFCInitial := by
    simp only [md5RunRegisters, joinAssignment_aux, md5InitialBits, md5_four_word_bits_word]
    rfl
  have hout : md5RunRegisters (joinAssignment x md5InitialBits)
      (fun i => inputIndex P 128 (out 0 i)) (fun i => inputIndex P 128 (out 1 i))
      (fun i => inputIndex P 128 (out 2 i)) (fun i => inputIndex P 128 (out 3 i)) =
      md5RunRegisters x (out 0) (out 1) (out 2) (out 3) := by
    simp only [md5RunRegisters, joinAssignment_input]
  exact (he.zero_iff x).trans (by
    rw [md5InitialChainWith, parts.block_relation]
    rw [hout, hm, hiv]
    rfl)

theorem md5InitialBlocksConstraintWith._proof_1 : NeZero (3+1) := ⟨by decide⟩

def md5InitialBlocksConstraintWith (parts : Md5PreimageComposition) {P : Nat} (b6 : Bool)
    (blocks : List (Fin 16 → Fin 32 → Fin P)) (out : Fin 4 → Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := (md5InitialChainWith parts b6 blocks out).auxiliaryCount
  qubo := md5InitialBlocksQuboWith parts b6 blocks out
  relation := fun x => md5RunRegisters x
      (out (@OfNat.ofNat (Fin 4) (nat_lit 0)
        (@Fin.instOfNat 4 md5InitialBlocksConstraintWith._proof_1 (nat_lit 0))))
      (out (@OfNat.ofNat (Fin 4) (nat_lit 1)
        (@Fin.instOfNat 4 md5InitialBlocksConstraintWith._proof_1 (nat_lit 1))))
      (out (@OfNat.ofNat (Fin 4) (nat_lit 2)
        (@Fin.instOfNat 4 md5InitialBlocksConstraintWith._proof_1 (nat_lit 2))))
      (out (@OfNat.ofNat (Fin 4) (nat_lit 3)
        (@Fin.instOfNat 4 md5InitialBlocksConstraintWith._proof_1 (nat_lit 3)))) =
    md5RFCBlocks (blocks.map (md5RunMessage x))
  certificate := md5_initial_blocks_qubo_encodes_with parts b6 blocks out

theorem md5PaddedChainWith._proof_1 : NeZero (1+1) := ⟨by decide⟩

def md5PaddedChainWith (parts : Md5PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 4 → Fin 32 → Fin P) : CompiledConstraint (P+2) :=
  md5InitialBlocksConstraintWith parts b6 (md5WireBlocks (md5PaddedWires message)
    (auxIndex P 2 (@OfNat.ofNat (Fin 2) (nat_lit 0)
      (@Fin.instOfNat 2 md5PaddedChainWith._proof_1 (nat_lit 0)))))
    (fun j i => inputIndex P 2 (out j i))

def md5PaddedQuboWith (parts : Md5PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 4 → Fin 32 → Fin P) : Quadratic (P+(md5PaddedChainWith parts b6 message out).auxiliaryCount) :=
  restrictPrimaryQubo P 2 _ md5PaddingBits (md5PaddedChainWith parts b6 message out).qubo

theorem md5_padded_qubo_encodes_with (parts : Md5PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 4 → Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment (md5PaddedChainWith parts b6 message out).auxiliaryCount) =>
      (md5PaddedQuboWith parts b6 message out).eval (joinAssignment x s))
      (fun x => md5RunRegisters x (out 0) (out 1) (out 2) (out 3) =
        md5RFCBlocks (md5BitBlocks (md5RFCFullBitPadding (message.map x)))) := by
  have he := parts.restrict_encodes P 2 _ md5PaddingBits _ _
    (md5PaddedChainWith parts b6 message out).certificate
  refine ⟨he.nonnegative, ?_⟩
  intro x
  have hout : md5RunRegisters (joinAssignment x md5PaddingBits)
      (fun i => inputIndex P 2 (out 0 i)) (fun i => inputIndex P 2 (out 1 i))
      (fun i => inputIndex P 2 (out 2 i)) (fun i => inputIndex P 2 (out 3 i)) =
      md5RunRegisters x (out 0) (out 1) (out 2) (out 3) := by
    simp only [md5RunRegisters, joinAssignment_input]
  exact (he.zero_iff x).trans (by
    change md5RunRegisters (joinAssignment x md5PaddingBits) _ _ _ _ =
      md5RFCBlocks ((md5WireBlocks (md5PaddedWires message) (auxIndex P 2 0)).map
        (md5RunMessage (joinAssignment x md5PaddingBits))) ↔ _
    rw [hout, md5_wire_blocks_eval, md5_padded_wires_eval])

theorem md5_symbolic_digest_qubo_encodes_with (parts : Md5PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 4 → Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment (md5PaddedChainWith parts b6 message out).auxiliaryCount) =>
      (md5PaddedQuboWith parts b6 message out).eval (joinAssignment x s))
      (fun x => md5HexBytes (md5DigestBytes (md5RunRegisters x (out 0) (out 1) (out 2) (out 3))) =
        md5RFCBitDigest (message.map x)) := by
  have he := md5_padded_qubo_encodes_with parts b6 message out
  refine ⟨he.nonnegative, ?_⟩
  intro x
  exact (he.zero_iff x).trans (md5_state_hex_injective _ _).symm

def md5SymbolicDigestConstraintWith (parts : Md5PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 4 → Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := (md5PaddedChainWith parts b6 message out).auxiliaryCount
  qubo := md5PaddedQuboWith parts b6 message out
  relation := fun x => md5HexBytes (md5DigestBytes (md5RunRegisters x
      (out (@OfNat.ofNat (Fin 4) (nat_lit 0)
        (@Fin.instOfNat 4 md5InitialBlocksConstraintWith._proof_1 (nat_lit 0))))
      (out (@OfNat.ofNat (Fin 4) (nat_lit 1)
        (@Fin.instOfNat 4 md5InitialBlocksConstraintWith._proof_1 (nat_lit 1))))
      (out (@OfNat.ofNat (Fin 4) (nat_lit 2)
        (@Fin.instOfNat 4 md5InitialBlocksConstraintWith._proof_1 (nat_lit 2))))
      (out (@OfNat.ofNat (Fin 4) (nat_lit 3)
        (@Fin.instOfNat 4 md5InitialBlocksConstraintWith._proof_1 (nat_lit 3)))))) =
    md5RFCBitDigest (message.map x)
  certificate := md5_symbolic_digest_qubo_encodes_with parts b6 message out

def md5PreimageChainWith (parts : Md5PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P)) : CompiledConstraint (P+128) :=
  md5SymbolicDigestConstraintWith parts b6 (message.map (inputIndex P 128))
    (fun j i => auxIndex P 128 (md5FourWordIndex j i))

def md5PreimageQuboWith (parts : Md5PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P)) (target : Assignment 128) :
    Quadratic (P+(md5PreimageChainWith parts b6 message).auxiliaryCount) :=
  restrictPrimaryQubo P 128 _ target (md5PreimageChainWith parts b6 message).qubo

theorem md5_fixed_digest_qubo_encodes_with (parts : Md5PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (target : Assignment 128) :
    Encodes (fun (x : Assignment P) (s : Assignment (md5PreimageChainWith parts b6 message).auxiliaryCount) =>
      (md5PreimageQuboWith parts b6 message target).eval (joinAssignment x s))
      (fun x => md5RFCBitDigest (message.map x) = md5HexBytes (md5DigestBytes (md5TargetState target))) := by
  have he := parts.restrict_encodes P 128 _ target _ _ (md5PreimageChainWith parts b6 message).certificate
  refine ⟨he.nonnegative, ?_⟩
  intro x
  have hout : md5RunRegisters (joinAssignment x target)
      (fun i => auxIndex P 128 (md5FourWordIndex 0 i))
      (fun i => auxIndex P 128 (md5FourWordIndex 1 i))
      (fun i => auxIndex P 128 (md5FourWordIndex 2 i))
      (fun i => auxIndex P 128 (md5FourWordIndex 3 i)) = md5TargetState target := by
    simp only [md5RunRegisters, joinAssignment_aux, md5TargetState]
  have hm : (message.map (inputIndex P 128)).map (joinAssignment x target) = message.map x := by
    simp only [List.map_map, Function.comp_def, joinAssignment_input]
  exact (he.zero_iff x).trans (by
    change md5HexBytes (md5DigestBytes (md5RunRegisters (joinAssignment x target) _ _ _ _)) =
      md5RFCBitDigest ((message.map (inputIndex P 128)).map (joinAssignment x target)) ↔ _
    rw [hout, hm]
    exact eq_comm)

theorem md5_preimage_empty_with (parts : Md5PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P)) (target : Assignment 128)
    (none : ∀ x : Assignment P,
      md5RFCBitDigest (message.map x) ≠ md5HexBytes (md5DigestBytes (md5TargetState target))) :
    ∀ (x : Assignment P) (s : Assignment (md5PreimageChainWith parts b6 message).auxiliaryCount),
      0 < (md5PreimageQuboWith parts b6 message target).eval (joinAssignment x s) := by
  intro x s
  have he := md5_fixed_digest_qubo_encodes_with parts b6 message target
  have hn := he.nonnegative x s
  have hz : (md5PreimageQuboWith parts b6 message target).eval (joinAssignment x s) ≠ 0 := by
    intro h
    exact none x ((he.zero_iff x).mp ⟨s,h⟩)
  omega

end CryptoQUBO
