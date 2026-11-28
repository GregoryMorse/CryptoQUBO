module
public import Std
public import Mathlib.Algebra.Group.Nat.Defs

/-!
# SHA-256 preimage composition

The encoder retains the exact big-endian padding, complete initial and target
states, and positive offset past the FIPS bit-length boundary.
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

def quadZero (n : Nat) : Quadratic n := ⟨0, fun _ => 0, fun _ _ => 0⟩

def quadAdd {n : Nat} (a b : Quadratic n) : Quadratic n :=
  ⟨a.constant + b.constant, fun i => a.linear i + b.linear i,
    fun i j => a.pair i j + b.pair i j⟩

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

inductive QWire (n : Nat) where
  | constant (value : Bool)
  | variable (index : Fin n)

def wireEval {n : Nat} (x : Assignment n) : QWire n → Bool
  | .constant b => b
  | .variable i => x i

-- Reproduce the exact matcher name used in the exported restriction polynomial.
set_option linter.auxLemma false in
abbrev specializeTerm.match_3.{u_1} {n : Nat}
    (motive : QTerm n → Sort u_1) (term : QTerm n)
    (constant : (v : Int) → motive (.constant v))
    (linear : (v : Int) → (i : Fin n) → motive (.linear v i))
    (product : (v : Int) → (i j : Fin n) → motive (.product v i j)) : motive term :=
  QTerm.casesOn term (fun v => constant v) (fun v i => linear v i) (fun v i j => product v i j)
set_option linter.auxLemma false in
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

abbrev ShaWord := BitVec 32

abbrev ShaBlock := Fin 16 → ShaWord

def shaFipsChoice (b c d : ShaWord) : ShaWord := (b &&& c) ^^^ ((~~~b) &&& d)

def shaFipsMajority (b c d : ShaWord) : ShaWord := ((b &&& c) ^^^ (b &&& d)) ^^^ (c &&& d)

def sha256FipsSmall0 (x : ShaWord) : ShaWord := (x.rotateRight 7 ^^^ x.rotateRight 18) ^^^ (x >>> 3)

def sha256FipsSmall1 (x : ShaWord) : ShaWord := (x.rotateRight 17 ^^^ x.rotateRight 19) ^^^ (x >>> 10)

def sha256FipsBig0 (x : ShaWord) : ShaWord := (x.rotateRight 2 ^^^ x.rotateRight 13) ^^^ x.rotateRight 22

def sha256FipsBig1 (x : ShaWord) : ShaWord := (x.rotateRight 6 ^^^ x.rotateRight 11) ^^^ x.rotateRight 25

def sha256FipsNext (words : List ShaWord) : ShaWord :=
  ((sha256FipsSmall1 (words.getD (words.length-2) 0)+words.getD (words.length-7) 0)+
    sha256FipsSmall0 (words.getD (words.length-15) 0))+words.getD (words.length-16) 0

def shaScheduleExtend (next : List ShaWord → ShaWord) : Nat → List ShaWord → List ShaWord
  | 0,words => words
  | n+1,words => shaScheduleExtend next n (words++[next words])

def sha256FipsSchedule (block : ShaBlock) : List ShaWord := shaScheduleExtend sha256FipsNext 48 (List.ofFn block)

structure Sha256Registers where
  a : ShaWord
  b : ShaWord
  c : ShaWord
  d : ShaWord
  e : ShaWord
  f : ShaWord
  g : ShaWord
  h : ShaWord

def sha256FipsT1 (key message : ShaWord) (r : Sha256Registers) : ShaWord :=
  (((r.h+sha256FipsBig1 r.e)+shaFipsChoice r.e r.f r.g)+key)+message

def sha256FipsStep (key message : ShaWord) (r : Sha256Registers) : Sha256Registers :=
  let t1 := sha256FipsT1 key message r
  let t2 := sha256FipsBig0 r.a+shaFipsMajority r.a r.b r.c
  ⟨t1+t2,r.a,r.b,r.c,r.d+t1,r.e,r.f,r.g⟩

def sha256Run (step : ShaWord → ShaWord → Sha256Registers → Sha256Registers)
    (keys words : List ShaWord) : Nat → Nat → Sha256Registers → Sha256Registers
  | 0,_,r => r
  | n+1,index,r => sha256Run step keys words n (index+1) (step (keys.getD index 0) (words.getD index 0) r)

def md5RunMessage {P : Nat} (x : Assignment P) (message : Fin 16 → Fin 32 → Fin P) : Md5Block :=
  fun j => hashFlatWord 32 (fun i => x (message j i))

def sha256WireState {P : Nat} (x : Assignment P) (state : Fin 8 → Fin 32 → Fin P) : Sha256Registers :=
  ⟨hashFlatWord 32 (fun i => x (state 0 i)),hashFlatWord 32 (fun i => x (state 1 i)),
   hashFlatWord 32 (fun i => x (state 2 i)),hashFlatWord 32 (fun i => x (state 3 i)),
   hashFlatWord 32 (fun i => x (state 4 i)),hashFlatWord 32 (fun i => x (state 5 i)),
   hashFlatWord 32 (fun i => x (state 6 i)),hashFlatWord 32 (fun i => x (state 7 i))⟩

def sha256FipsKeys : List ShaWord :=
  [BitVec.ofNat 32 1116352408, BitVec.ofNat 32 1899447441, BitVec.ofNat 32 3049323471, BitVec.ofNat 32 3921009573, BitVec.ofNat 32 961987163, BitVec.ofNat 32 1508970993, BitVec.ofNat 32 2453635748, BitVec.ofNat 32 2870763221, BitVec.ofNat 32 3624381080, BitVec.ofNat 32 310598401, BitVec.ofNat 32 607225278, BitVec.ofNat 32 1426881987, BitVec.ofNat 32 1925078388, BitVec.ofNat 32 2162078206, BitVec.ofNat 32 2614888103, BitVec.ofNat 32 3248222580, BitVec.ofNat 32 3835390401, BitVec.ofNat 32 4022224774, BitVec.ofNat 32 264347078, BitVec.ofNat 32 604807628, BitVec.ofNat 32 770255983, BitVec.ofNat 32 1249150122, BitVec.ofNat 32 1555081692, BitVec.ofNat 32 1996064986, BitVec.ofNat 32 2554220882, BitVec.ofNat 32 2821834349, BitVec.ofNat 32 2952996808, BitVec.ofNat 32 3210313671, BitVec.ofNat 32 3336571891, BitVec.ofNat 32 3584528711, BitVec.ofNat 32 113926993, BitVec.ofNat 32 338241895, BitVec.ofNat 32 666307205, BitVec.ofNat 32 773529912, BitVec.ofNat 32 1294757372, BitVec.ofNat 32 1396182291, BitVec.ofNat 32 1695183700, BitVec.ofNat 32 1986661051, BitVec.ofNat 32 2177026350, BitVec.ofNat 32 2456956037, BitVec.ofNat 32 2730485921, BitVec.ofNat 32 2820302411, BitVec.ofNat 32 3259730800, BitVec.ofNat 32 3345764771, BitVec.ofNat 32 3516065817, BitVec.ofNat 32 3600352804, BitVec.ofNat 32 4094571909, BitVec.ofNat 32 275423344, BitVec.ofNat 32 430227734, BitVec.ofNat 32 506948616, BitVec.ofNat 32 659060556, BitVec.ofNat 32 883997877, BitVec.ofNat 32 958139571, BitVec.ofNat 32 1322822218, BitVec.ofNat 32 1537002063, BitVec.ofNat 32 1747873779, BitVec.ofNat 32 1955562222, BitVec.ofNat 32 2024104815, BitVec.ofNat 32 2227730452, BitVec.ofNat 32 2361852424, BitVec.ofNat 32 2428436474, BitVec.ofNat 32 2756734187, BitVec.ofNat 32 3204031479, BitVec.ofNat 32 3329325298]

def sha256FipsInitial : Sha256Registers :=
  ⟨BitVec.ofNat 32 1779033703, BitVec.ofNat 32 3144134277, BitVec.ofNat 32 1013904242, BitVec.ofNat 32 2773480762, BitVec.ofNat 32 1359893119, BitVec.ofNat 32 2600822924, BitVec.ofNat 32 528734635, BitVec.ofNat 32 1541459225⟩

theorem sha256_wire_state_lift {P K : Nat} (state : Fin 8 → Fin 32 → Fin P)
    (x : Assignment P) (r : Assignment K) :
    sha256WireState (joinAssignment x r) (fun j i => inputIndex P K (state j i)) = sha256WireState x state := by
  simp only [sha256WireState,joinAssignment_input]

def sha256FipsFeedForward (initial result : Sha256Registers) : Sha256Registers :=
  ⟨result.a+initial.a,result.b+initial.b,result.c+initial.c,result.d+initial.d,
    result.e+initial.e,result.f+initial.f,result.g+initial.g,result.h+initial.h⟩

def sha256FipsCompress (initial : Sha256Registers) (block : ShaBlock) : Sha256Registers :=
  sha256FipsFeedForward initial (sha256Run sha256FipsStep sha256FipsKeys (sha256FipsSchedule block) 64 0 initial)

def sha256FipsBlocks (blocks : List ShaBlock) : Sha256Registers := blocks.foldl sha256FipsCompress sha256FipsInitial

theorem sha_packed_word {m : Nat} (words : Fin m → ShaWord) (j : Fin m) :
    hashFlatWord 32 (fun i => quboBlockAuxPack (fun k => hashWordBits 32 (words k))
      (quboBlockAuxIndex j i)) = words j := by
  change hashFlatWord 32 (quboBlockAuxSlice (quboBlockAuxPack (fun k => hashWordBits 32 (words k))) j) = words j
  rw [qubo_block_aux_slice_pack,hash_word_bits_flat_word]

def sha256RegisterWords (state : Sha256Registers) : Fin 8 → ShaWord :=
  (Fin.cases (state.a) (Fin.cases (state.b) (Fin.cases (state.c) (Fin.cases (state.d) (Fin.cases (state.e) (Fin.cases (state.f) (Fin.cases (state.g) (fun _ => state.h))))))))

theorem sha256_packed_registers (state : Sha256Registers) :
    sha256WireState (quboBlockAuxPack (fun j => hashWordBits 32 (sha256RegisterWords state j)))
      (fun j => quboBlockAuxIndex j) = state := by
  simp only [sha256WireState,sha_packed_word]
  rfl

def sha256InitialBits : Assignment (32*8) :=
  quboBlockAuxPack (fun j : Fin 8 => hashWordBits 32 (sha256RegisterWords sha256FipsInitial j))

abbrev Md5Byte := BitVec 8

def md5LittleEndianWord (message : List Md5Byte) (offset : Nat) : Md5Word :=
  BitVec.ofNat 32 ((message.getD offset 0).toNat +
    256*(message.getD (offset+1) 0).toNat +
    65536*(message.getD (offset+2) 0).toNat +
    16777216*(message.getD (offset+3) 0).toNat)

def md5ZeroBitCount (n : Nat) : Nat := (959-n%512)%512

def md5WordBytes (word : Md5Word) : List Md5Byte :=
  List.ofFn (fun byte : Fin 4 => BitVec.ofNat 8 (word.toNat >>> (8*byte.val)))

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

def md5NatFromBytes (bytes : List Md5Byte) : Nat :=
  match bytes with
  | [] => 0
  | b::bytes => b.toNat+256*md5NatFromBytes bytes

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

def md5HexLow (byte : Md5Byte) : Fin 16 := ⟨byte.toNat%16,Nat.mod_lt _ (by decide)⟩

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

def shaBigEndianWordBytes (word : ShaWord) : List ShaByte := (md5WordBytes word).reverse

theorem sha_big_endian_word_bytes_length (word : ShaWord) : (shaBigEndianWordBytes word).length=4 := by
  simp only [shaBigEndianWordBytes,List.length_reverse,md5_word_bytes_length]

theorem sha_big_endian_word_injective (a b : ShaWord) : shaBigEndianWordBytes a=shaBigEndianWordBytes b ↔ a=b := by
  simp only [shaBigEndianWordBytes,List.reverse_inj,md5_word_bytes_injective]

def shaFipsLengthBits (bits : Nat) : List Bool :=
  List.ofFn (fun i : Fin 64 => (BitVec.ofNat 64 bits).getMsbD i.val)

def shaFipsBitPadding (message : List Bool) : List Bool :=
  message ++ [true] ++ List.replicate (md5ZeroBitCount message.length) false ++ shaFipsLengthBits message.length

def sha256DigestBytes (state : Sha256Registers) : List ShaByte :=
  shaBigEndianWordBytes state.a ++ shaBigEndianWordBytes state.b ++ shaBigEndianWordBytes state.c ++
    shaBigEndianWordBytes state.d ++ shaBigEndianWordBytes state.e ++ shaBigEndianWordBytes state.f ++
    shaBigEndianWordBytes state.g ++ shaBigEndianWordBytes state.h

def shaBitsVector (width : Nat) (bits : List Bool) (offset : Nat) : BitVec width :=
  (BitVec.ofBoolListBE (List.ofFn (fun i : Fin width => bits.getD (offset+i.val) false))).cast (by simp)

theorem sha_bits_vector_bit (width : Nat) (bits : List Bool) (offset : Nat) (i : Fin width) :
    (shaBitsVector width bits offset).getMsbD i.val=bits.getD (offset+i.val) false := by
  unfold shaBitsVector
  rw [BitVec.getMsbD_cast,BitVec.getMsbD_ofBoolListBE]
  simp [List.getD,i.isLt]

def shaBitBlocks (bits : List Bool) : List ShaBlock :=
  List.ofFn (fun chunk : Fin (bits.length/512) =>
    fun word : Fin 16 => shaBitsVector 32 bits (512*chunk.val+32*word.val))

def sha256FipsBitDigest (message : List Bool) : Option (List Char) :=
  if message.length<2^64 then some (md5HexBytes
    (sha256DigestBytes (sha256FipsBlocks (shaBitBlocks (shaFipsBitPadding message))))) else none

def shaWireBlocks {P : Nat} (bits : List (Fin P)) (fallback : Fin P) :
    List (Fin 16 → Fin 32 → Fin P) :=
  List.ofFn (fun chunk : Fin (bits.length/512) => fun word : Fin 16 => fun bit : Fin 32 =>
    bits.getD (512*chunk.val+32*word.val+(31-bit.val)) fallback)

theorem sha_wire_blocks_eval {P : Nat} (bits : List (Fin P)) (fallback : Fin P)
    (x : Assignment P) :
    (shaWireBlocks bits fallback).map (md5RunMessage x) = shaBitBlocks (bits.map x) := by
  unfold shaWireBlocks shaBitBlocks
  apply List.ext_getElem
  · simp only [List.length_map, List.length_ofFn]
  · intro k hk hj
    have hchunk : k < bits.length/512 := by
      simpa only [List.length_map, List.length_ofFn] using hk
    simp only [List.getElem_map, List.getElem_ofFn]
    funext word
    apply BitVec.eq_of_getLsbD_eq
    intro i hi
    change (hashFlatWord 32 (fun j => x (bits.getD
      (512*k+32*word.val+(31-j.val)) fallback))).getLsbD i = _
    rw [show (hashFlatWord 32 (fun j => x (bits.getD
      (512*k+32*word.val+(31-j.val)) fallback))).getLsbD i =
        x (bits.getD (512*k+32*word.val+(31-i)) fallback) from
      congrFun (hash_flat_word_bits 32 _) ⟨i,hi⟩]
    rw [BitVec.getLsbD_eq_getMsbD]
    simp only [hi, decide_true, Bool.true_and]
    rw [sha_bits_vector_bit 32 _ (512*k+32*word.val) ⟨31-i,by omega⟩]
    have hw := word.isLt
    have hp : 512*k+32*word.val+(31-i) < bits.length := by omega
    have hp' : 512*k+32*word.val+(31-i) < (bits.map x).length := by
      simpa only [List.length_map] using hp
    simp only [List.getD, List.getElem?_eq_getElem hp, List.getElem?_eq_getElem hp',
      Option.getD_some, List.getElem_map]

def shaPaddingBits : Assignment 2 := fun i => decide (i.val = 1)

def shaPaddedWires {P : Nat} (message : List (Fin P)) : List (Fin (P+2)) :=
  message.map (inputIndex P 2) ++ [auxIndex P 2 1] ++
    List.replicate (md5ZeroBitCount message.length) (auxIndex P 2 0) ++
    (shaFipsLengthBits message.length).map
      (fun b => if b then auxIndex P 2 1 else auxIndex P 2 0)

theorem sha_padded_wires_eval {P : Nat} (message : List (Fin P)) (x : Assignment P) :
    (shaPaddedWires message).map (joinAssignment x shaPaddingBits) =
      shaFipsBitPadding (message.map x) := by
  have hc : ∀ b : Bool, joinAssignment x shaPaddingBits
      (if b then auxIndex P 2 1 else auxIndex P 2 0) = b := by
    intro b
    cases b <;> simp [joinAssignment_aux, shaPaddingBits]
  simp only [shaPaddedWires, List.map_append, List.map_map, List.map_cons,
    List.map_nil, List.map_replicate, Function.comp_def, joinAssignment_input,
    joinAssignment_aux, hc, shaPaddingBits, Fin.val_one, Fin.val_zero, decide_true]
  simp [shaFipsBitPadding]

theorem sha256_digest_bytes_injective (a b : Sha256Registers) :
    sha256DigestBytes a = sha256DigestBytes b ↔ a = b := by
  constructor
  · intro h
    change sha256DigestBytes a = sha256DigestBytes b at h
    unfold sha256DigestBytes at h
    have hh := List.append_inj' h (by simp only [sha_big_endian_word_bytes_length])
    have hg := List.append_inj' hh.1 (by simp only [sha_big_endian_word_bytes_length])
    have hf := List.append_inj' hg.1 (by simp only [sha_big_endian_word_bytes_length])
    have he := List.append_inj' hf.1 (by simp only [sha_big_endian_word_bytes_length])
    have hd := List.append_inj' he.1 (by simp only [sha_big_endian_word_bytes_length])
    have hc := List.append_inj' hd.1 (by simp only [sha_big_endian_word_bytes_length])
    have hb := List.append_inj' hc.1 (by simp only [sha_big_endian_word_bytes_length])
    have ha' := (sha_big_endian_word_injective a.a b.a).mp hb.1
    have hb' := (sha_big_endian_word_injective a.b b.b).mp hb.2
    have hc' := (sha_big_endian_word_injective a.c b.c).mp hc.2
    have hd' := (sha_big_endian_word_injective a.d b.d).mp hd.2
    have he' := (sha_big_endian_word_injective a.e b.e).mp he.2
    have hf' := (sha_big_endian_word_injective a.f b.f).mp hf.2
    have hg' := (sha_big_endian_word_injective a.g b.g).mp hg.2
    have hh' := (sha_big_endian_word_injective a.h b.h).mp hh.2
    cases a
    cases b
    simp only [Sha256Registers.mk.injEq] at *
    exact ⟨ha',hb',hc',hd',he',hf',hg',hh'⟩
  · intro h
    rw [h]

theorem sha256_state_hex_injective (a b : Sha256Registers) :
    md5HexBytes (sha256DigestBytes a) = md5HexBytes (sha256DigestBytes b) ↔ a = b := by
  rw [md5_hex_bytes_injective, sha256_digest_bytes_injective]

def sha256TargetState (target : Assignment 256) : Sha256Registers :=
  sha256WireState target (fun j => quboBlockAuxIndex j)

structure Sha256PreimageComposition where
  blockChain : {P : Nat} → Bool → List (Fin 16 → Fin 32 → Fin P) →
    (Fin 8 → Fin 32 → Fin P) → (Fin 8 → Fin 32 → Fin P) → CompiledConstraint P
  block_relation : ∀ {P : Nat} (b6 : Bool) (blocks : List (Fin 16 → Fin 32 → Fin P))
      (input out : Fin 8 → Fin 32 → Fin P) (x : Assignment P),
    (blockChain b6 blocks input out).relation x ↔
      sha256WireState x out = (blocks.map (md5RunMessage x)).foldl sha256FipsCompress
        (sha256WireState x input)
  restrict_encodes : ∀ (r k m : Nat) (fixed : Assignment k)
      (q : Quadratic ((r+k)+m)) (relation : Assignment (r+k) → Prop),
    Encodes (fun (x : Assignment (r+k)) (s : Assignment m) => q.eval (joinAssignment x s)) relation →
    Encodes (fun (x : Assignment r) (s : Assignment m) =>
      (restrictPrimaryQubo r k m fixed q).eval (joinAssignment x s))
      (fun x => relation (joinAssignment x fixed))

def sha256InitialChainWith (parts : Sha256PreimageComposition) {P : Nat} (b6 : Bool) (blocks : List (Fin 16 → Fin 32 → Fin P))
    (out : Fin 8 → Fin 32 → Fin P) : CompiledConstraint (P+(32*8)) :=
  parts.blockChain b6 (blocks.map (fun msg j i => inputIndex P (32*8) (msg j i)))
    (fun j i => auxIndex P (32*8) (quboBlockAuxIndex j i)) (fun j i => inputIndex P (32*8) (out j i))

def sha256InitialBlocksQuboWith (parts : Sha256PreimageComposition) {P : Nat} (b6 : Bool) (blocks : List (Fin 16 → Fin 32 → Fin P))
    (out : Fin 8 → Fin 32 → Fin P) : Quadratic (P+(sha256InitialChainWith parts b6 blocks out).auxiliaryCount) :=
  restrictPrimaryQubo P (32*8) _ sha256InitialBits (sha256InitialChainWith parts b6 blocks out).qubo

theorem sha256_initial_blocks_qubo_encodes_with (parts : Sha256PreimageComposition) {P : Nat} (b6 : Bool)
    (blocks : List (Fin 16 → Fin 32 → Fin P)) (out : Fin 8 → Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment (sha256InitialChainWith parts b6 blocks out).auxiliaryCount) =>
      (sha256InitialBlocksQuboWith parts b6 blocks out).eval (joinAssignment x s))
      (fun x => sha256WireState x out = sha256FipsBlocks (blocks.map (md5RunMessage x))) := by
  have he := parts.restrict_encodes P (32*8) _ sha256InitialBits _ _ (sha256InitialChainWith parts b6 blocks out).certificate
  refine ⟨he.nonnegative,?_⟩
  intro x
  have hmsg : ∀ msg : Fin 16 → Fin 32 → Fin P,
      md5RunMessage (joinAssignment x sha256InitialBits) (fun j i => inputIndex P (32*8) (msg j i)) = md5RunMessage x msg := by
    intro msg
    funext j
    simp only [md5RunMessage,joinAssignment_input]
  have hm : (blocks.map (fun msg j i => inputIndex P (32*8) (msg j i))).map
      (md5RunMessage (joinAssignment x sha256InitialBits)) = blocks.map (md5RunMessage x) := by
    simp only [List.map_map,Function.comp_def,hmsg]
  have hiv : sha256WireState (joinAssignment x sha256InitialBits)
      (fun j i => auxIndex P (32*8) (quboBlockAuxIndex j i)) = sha256FipsInitial := by
    simpa only [sha256WireState,joinAssignment_aux,sha256InitialBits] using (sha256_packed_registers sha256FipsInitial)
  exact (he.zero_iff x).trans (by
    rw [sha256InitialChainWith, parts.block_relation]
    rw [sha256_wire_state_lift,hm,hiv]
    rfl)

def sha256InitialBlocksConstraintWith (parts : Sha256PreimageComposition) {P : Nat} (b6 : Bool) (blocks : List (Fin 16 → Fin 32 → Fin P))
    (out : Fin 8 → Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := (sha256InitialChainWith parts b6 blocks out).auxiliaryCount
  qubo := sha256InitialBlocksQuboWith parts b6 blocks out
  relation := fun x => sha256WireState x out = sha256FipsBlocks (blocks.map (md5RunMessage x))
  certificate := sha256_initial_blocks_qubo_encodes_with parts b6 blocks out

-- Match the canonical fallback-port numeral proof inside the exported polynomial.
set_option linter.auxLemma false in
theorem sha256PaddedChainWith._proof_1 :
    @NeZero Nat (@Zero.ofOfNat0 Nat (instOfNatNat (nat_lit 0))) (1+1 : Nat) := @Nat.instNeZeroSucc 1

set_option linter.auxLemma false in
def sha256PaddedChainWith (parts : Sha256PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 8 → Fin 32 → Fin P) : CompiledConstraint (P+2) :=
  sha256InitialBlocksConstraintWith parts b6 (shaWireBlocks (shaPaddedWires message)
    (auxIndex P 2 (@OfNat.ofNat (Fin 2) (nat_lit 0) (@Fin.instOfNat 2 sha256PaddedChainWith._proof_1 (nat_lit 0)))))
    (fun j i => inputIndex P 2 (out j i))

def sha256PaddedQuboWith (parts : Sha256PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 8 → Fin 32 → Fin P) : Quadratic (P+(sha256PaddedChainWith parts b6 message out).auxiliaryCount) :=
  restrictPrimaryQubo P 2 _ shaPaddingBits (sha256PaddedChainWith parts b6 message out).qubo

theorem sha256_padded_qubo_encodes_with (parts : Sha256PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 8 → Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment (sha256PaddedChainWith parts b6 message out).auxiliaryCount) =>
      (sha256PaddedQuboWith parts b6 message out).eval (joinAssignment x s))
      (fun x => sha256WireState x out =
        sha256FipsBlocks (shaBitBlocks (shaFipsBitPadding (message.map x)))) := by
  have he := parts.restrict_encodes P 2 _ shaPaddingBits _ _
    (sha256PaddedChainWith parts b6 message out).certificate
  refine ⟨he.nonnegative, ?_⟩
  intro x
  have hout : sha256WireState (joinAssignment x shaPaddingBits)
      (fun j i => inputIndex P 2 (out j i)) = sha256WireState x out := by
    simp only [sha256WireState, joinAssignment_input]
  exact (he.zero_iff x).trans (by
    change sha256WireState (joinAssignment x shaPaddingBits) _ =
      sha256FipsBlocks ((shaWireBlocks (shaPaddedWires message) (auxIndex P 2 0)).map
        (md5RunMessage (joinAssignment x shaPaddingBits))) ↔ _
    rw [hout, sha_wire_blocks_eval, sha_padded_wires_eval])

def sha256SymbolicDigestQuboWith (parts : Sha256PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 8 → Fin 32 → Fin P) : Quadratic (P+(sha256PaddedChainWith parts b6 message out).auxiliaryCount) :=
  quadAdd (sha256PaddedQuboWith parts b6 message out)
    (quadConstant _ (if message.length < 2^64 then 0 else 1))

theorem sha256_symbolic_digest_qubo_encodes_with (parts : Sha256PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 8 → Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment (sha256PaddedChainWith parts b6 message out).auxiliaryCount) =>
      (sha256SymbolicDigestQuboWith parts b6 message out).eval (joinAssignment x s))
      (fun x => some (md5HexBytes (sha256DigestBytes (sha256WireState x out))) =
        sha256FipsBitDigest (message.map x)) := by
  have he := sha256_padded_qubo_encodes_with parts b6 message out
  have hev : ∀ (x : Assignment P) (s : Assignment (sha256PaddedChainWith parts b6 message out).auxiliaryCount),
      (sha256SymbolicDigestQuboWith parts b6 message out).eval (joinAssignment x s) =
        (sha256PaddedQuboWith parts b6 message out).eval (joinAssignment x s) +
          (if message.length < 2^64 then 0 else 1) := by
    intro x s
    simp only [sha256SymbolicDigestQuboWith, quadAdd_eval, quadConstant_eval]
  refine ⟨?_, ?_⟩
  · intro x s
    have hn := he.nonnegative x s
    change 0 ≤ (sha256SymbolicDigestQuboWith parts b6 message out).eval (joinAssignment x s)
    rw [hev]
    split <;> omega
  · intro x
    by_cases hd : message.length < 2^64
    · simpa only [hev, hd, ↓reduceIte, Int.add_zero, sha256FipsBitDigest,
        List.length_map, Option.some.injEq] using
        (he.zero_iff x).trans (sha256_state_hex_injective _ _).symm
    · simp only [sha256FipsBitDigest, List.length_map, hd, ↓reduceIte,
        Option.some_ne_none, iff_false]
      rintro ⟨s, hs⟩
      have hn := he.nonnegative x s
      simp only [hev, hd, ↓reduceIte] at hs
      omega

def sha256SymbolicDigestConstraintWith (parts : Sha256PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 8 → Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := (sha256PaddedChainWith parts b6 message out).auxiliaryCount
  qubo := sha256SymbolicDigestQuboWith parts b6 message out
  relation := fun x => some (md5HexBytes (sha256DigestBytes (sha256WireState x out))) =
    sha256FipsBitDigest (message.map x)
  certificate := sha256_symbolic_digest_qubo_encodes_with parts b6 message out

def sha256PreimageChainWith (parts : Sha256PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P)) : CompiledConstraint (P+256) :=
  sha256SymbolicDigestConstraintWith parts b6 (message.map (inputIndex P 256))
    (fun j i => auxIndex P 256 (quboBlockAuxIndex j i))

def sha256PreimageQuboWith (parts : Sha256PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P)) (target : Assignment 256) :
    Quadratic (P+(sha256PreimageChainWith parts b6 message).auxiliaryCount) :=
  restrictPrimaryQubo P 256 _ target (sha256PreimageChainWith parts b6 message).qubo

theorem sha256_fixed_digest_qubo_encodes_with (parts : Sha256PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (target : Assignment 256) :
    Encodes (fun (x : Assignment P) (s : Assignment (sha256PreimageChainWith parts b6 message).auxiliaryCount) =>
      (sha256PreimageQuboWith parts b6 message target).eval (joinAssignment x s))
      (fun x => sha256FipsBitDigest (message.map x) =
        some (md5HexBytes (sha256DigestBytes (sha256TargetState target)))) := by
  have he := parts.restrict_encodes P 256 _ target _ _ (sha256PreimageChainWith parts b6 message).certificate
  refine ⟨he.nonnegative, ?_⟩
  intro x
  have hout : sha256WireState (joinAssignment x target)
      (fun j i => auxIndex P 256 (quboBlockAuxIndex j i)) = sha256TargetState target := by
    simp only [sha256WireState, joinAssignment_aux, sha256TargetState]
  have hm : (message.map (inputIndex P 256)).map (joinAssignment x target) = message.map x := by
    simp only [List.map_map, Function.comp_def, joinAssignment_input]
  exact (he.zero_iff x).trans (by
    change some (md5HexBytes (sha256DigestBytes (sha256WireState (joinAssignment x target) _))) =
      sha256FipsBitDigest ((message.map (inputIndex P 256)).map (joinAssignment x target)) ↔ _
    rw [hout, hm]
    exact eq_comm)

theorem sha256_preimage_empty_with (parts : Sha256PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P)) (target : Assignment 256)
    (none : ∀ x : Assignment P, sha256FipsBitDigest (message.map x) ≠
      some (md5HexBytes (sha256DigestBytes (sha256TargetState target)))) :
    ∀ (x : Assignment P) (s : Assignment (sha256PreimageChainWith parts b6 message).auxiliaryCount),
      0 < (sha256PreimageQuboWith parts b6 message target).eval (joinAssignment x s) := by
  intro x s
  have he := sha256_fixed_digest_qubo_encodes_with parts b6 message target
  have hn := he.nonnegative x s
  have hz : (sha256PreimageQuboWith parts b6 message target).eval (joinAssignment x s) ≠ 0 := by
    intro h
    exact none x ((he.zero_iff x).mp ⟨s,h⟩)
  omega

theorem sha256_preimage_outside_domain_with (parts : Sha256PreimageComposition) {P : Nat} (b6 : Bool) (message : List (Fin P))
    (target : Assignment 256) (outside : ¬ message.length < 2^64) :
    ∀ (x : Assignment P) (s : Assignment (sha256PreimageChainWith parts b6 message).auxiliaryCount),
      0 < (sha256PreimageQuboWith parts b6 message target).eval (joinAssignment x s) := by
  apply sha256_preimage_empty_with parts b6 message target
  intro x
  simp only [sha256FipsBitDigest, List.length_map, outside, ↓reduceIte]
  intro impossible
  cases impossible

end CryptoQUBO
