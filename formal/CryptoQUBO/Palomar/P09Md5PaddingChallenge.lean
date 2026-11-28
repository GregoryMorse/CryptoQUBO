module
public import Std

@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def bit (b : Bool) : Int := if b then 1 else 0

abbrev Assignment (n : Nat) := Fin n → Bool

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

def md5RunMessage {P : Nat} (x : Assignment P) (message : Fin 16 → Fin 32 → Fin P) : Md5Block :=
  fun j => hashFlatWord 32 (fun i => x (message j i))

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

end CryptoQUBO
