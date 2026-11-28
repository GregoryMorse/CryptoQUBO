module
public import CryptoQUBO.Md5InitialQubo
public import CryptoQUBO.Md5BitDigestBridge
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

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

/-- Complete 512-bit blocks, with network bit order per byte and MD5 little-endian words. -/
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

def md5PaddedChain {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 4 → Fin 32 → Fin P) : CompiledConstraint (P+2) :=
  md5InitialBlocksConstraint b6 (md5WireBlocks (md5PaddedWires message) (auxIndex P 2 0))
    (fun j i => inputIndex P 2 (out j i))

def md5PaddedQubo {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 4 → Fin 32 → Fin P) : Quadratic (P+(md5PaddedChain b6 message out).auxiliaryCount) :=
  restrictPrimaryQubo P 2 _ md5PaddingBits (md5PaddedChain b6 message out).qubo

theorem md5_padded_qubo_encodes {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 4 → Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment (md5PaddedChain b6 message out).auxiliaryCount) =>
      (md5PaddedQubo b6 message out).eval (joinAssignment x s))
      (fun x => md5RunRegisters x (out 0) (out 1) (out 2) (out 3) =
        md5RFCBlocks (md5BitBlocks (md5RFCFullBitPadding (message.map x)))) := by
  have he := restrict_primary_encodes P 2 _ md5PaddingBits _ _
    (md5PaddedChain b6 message out).certificate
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

def md5PaddedConstraint {P : Nat} (b6 : Bool) (message : List (Fin P))
    (out : Fin 4 → Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := (md5PaddedChain b6 message out).auxiliaryCount
  qubo := md5PaddedQubo b6 message out
  relation := fun x => md5RunRegisters x (out 0) (out 1) (out 2) (out 3) =
    md5RFCBlocks (md5BitBlocks (md5RFCFullBitPadding (message.map x)))
  certificate := md5_padded_qubo_encodes b6 message out

end CryptoQUBO
