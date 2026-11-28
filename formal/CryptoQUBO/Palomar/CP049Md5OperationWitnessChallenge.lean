module
public import Std

@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO

abbrev Assignment (n : Nat) := Fin n → Bool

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

def md5InternalBitIndex : Fin 3 → Fin 32 → Fin 96 :=
  Fin.cases (inputIndex 32 64)
    (Fin.cases (fun i => auxIndex 32 64 (inputIndex 32 32 i))
      (fun _ i => auxIndex 32 64 (auxIndex 32 32 i)))

def md5OperationWord (r : Assignment 96) (j : Fin 3) : Md5Word :=
  hashFlatWord 32 (fun i => r (md5InternalBitIndex j i))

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

end CryptoQUBO
