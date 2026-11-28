module
public import CryptoQUBO.AesSourceWordCoordinates
public import CryptoQUBO.AesGenericSboxLayerQubo
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

theorem aes_source_word_assignment_at (word : AesWord) (slot : Fin 4) (b : Fin 8) :
    aesSourceWordAssignment word (aesSourceStoredIndex slot b)=
      aesLsbAssignment (word (aesSourceByteReverse slot)) b := by
  simp only [aesSourceWordAssignment,aes_source_stored_slot_index,
    aes_source_stored_bit_index]

def aesWordSboxWires (slot : Fin 4) : Fin 16 → Fin 64 :=
  fun i => if hi : i.val<8 then inputIndex 32 32
    (aesSourceStoredIndex slot ⟨7-i.val,by omega⟩)
  else auxIndex 32 32
    (aesSourceStoredIndex slot ⟨15-i.val,by have h := i.isLt; omega⟩)

theorem aes_word_sbox_wires_assignment (input output : AesWord) (slot : Fin 4) :
    (fun i => joinAssignment (aesSourceWordAssignment input)
      (aesSourceWordAssignment output) (aesWordSboxWires slot i)) =
        joinAssignment (aesMsbAssignment (input (aesSourceByteReverse slot)))
          (aesMsbAssignment (output (aesSourceByteReverse slot))) := by
  funext i
  by_cases hi : i.val<8
  · simp only [aesWordSboxWires,dite_eq_left hi]
    change joinAssignment (arity:=32) (aux:=32)
      (aesSourceWordAssignment input) (aesSourceWordAssignment output)
        (inputIndex 32 32 (aesSourceStoredIndex slot ⟨7-i.val,by omega⟩))=_
    rw [joinAssignment_input,aes_source_word_assignment_at]
    simp only [joinAssignment,dite_eq_left hi,aesMsbAssignment,aesLsbAssignment]
  · simp only [aesWordSboxWires,dite_eq_right hi]
    change joinAssignment (arity:=32) (aux:=32)
      (aesSourceWordAssignment input) (aesSourceWordAssignment output)
        (auxIndex 32 32 (aesSourceStoredIndex slot
          ⟨15-i.val,by have h := i.isLt; omega⟩))=_
    rw [joinAssignment_aux,aes_source_word_assignment_at]
    simp only [joinAssignment,dite_eq_right hi,aesMsbAssignment,aesLsbAssignment]
    have he : 7-(i.val-8)=15-i.val := by have h := i.isLt; omega
    rw [he]

def aesWordSboxReference (box : AesByte → AesByte) (input : AesWord) : AesWord :=
  fun row => box (input row)

theorem aes_word_sbox_logical_at (box : AesByte → AesByte)
    (input output : AesWord) (slot : Fin 4) :
    aesSboxLocalBitRelation box (fun i =>
      joinAssignment (aesSourceWordAssignment input) (aesSourceWordAssignment output)
        (aesWordSboxWires slot i)) ↔
      output (aesSourceByteReverse slot)=box (input (aesSourceByteReverse slot)) := by
  rw [aes_word_sbox_wires_assignment]
  simp only [aesSboxLocalBitRelation,joinAssignment_aux,joinAssignment_input,
    aes_msb_byte_assignment]

theorem aes_word_sbox_logical_relation (box : AesByte → AesByte) (input output : AesWord) :
    (∀ slot, aesSboxLocalBitRelation box (fun i =>
      joinAssignment (aesSourceWordAssignment input) (aesSourceWordAssignment output)
        (aesWordSboxWires slot i))) ↔ output=aesWordSboxReference box input := by
  constructor
  · intro h
    funext row
    have hr := (aes_word_sbox_logical_at box input output
      (aesSourceByteReverse row)).mp (h (aesSourceByteReverse row))
    simpa only [aes_source_byte_reverse_involution,aesWordSboxReference] using hr
  · intro h slot
    apply (aes_word_sbox_logical_at box input output slot).mpr
    rw [h]
    rfl

def aesWordSboxQubo {a : Nat} (q : Quadratic (16+a)) : Quadratic (64+a*4) :=
  quboBlockQubo aesWordSboxWires (fun _ : Fin 4 => q)

theorem aes_word_sbox_qubo_encodes_bytes {a : Nat} (q : Quadratic (16+a))
    (box : AesByte → AesByte)
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=box ab.1)) :
    Encodes
      (fun (words : AesWord × AesWord) (s : Assignment (a*4)) =>
        (aesWordSboxQubo q).eval (joinAssignment
          (joinAssignment (aesSourceWordAssignment words.1)
            (aesSourceWordAssignment words.2)) s))
      (fun words => words.2=aesWordSboxReference box words.1) := by
  have hb := qubo_block_qubo_encodes aesWordSboxWires (fun _ : Fin 4 => q)
    (fun _ => aesSboxLocalBitRelation box)
    (fun _ => aes_sbox_local_bit_qubo_encodes q box he)
  refine ⟨fun words s => hb.nonnegative
    (joinAssignment (aesSourceWordAssignment words.1) (aesSourceWordAssignment words.2)) s,?_⟩
  intro words
  have h := hb.zero_iff
    (joinAssignment (aesSourceWordAssignment words.1) (aesSourceWordAssignment words.2))
  rw [aes_word_sbox_logical_relation] at h
  exact h

theorem aes_word_sbox_qubo_global_nonnegative {a : Nat} (q : Quadratic (16+a))
    (hn : ∀ z, 0≤q.eval z) (z : Assignment (64+a*4)) :
    0≤(aesWordSboxQubo q).eval z :=
  qubo_block_qubo_global_nonnegative aesWordSboxWires (fun _ : Fin 4 => q)
    (fun _ => hn) z

def aesWordSboxBits (box : AesByte → AesByte) (input : Assignment 32) : Assignment 32 :=
  aesSourceWordAssignment (aesWordSboxReference box (aesSourceWordDecode input))

theorem aes_word_sbox_bits_graph (box : AesByte → AesByte)
    (input output : Assignment 32) :
    aesSourceWordDecode output=aesWordSboxReference box (aesSourceWordDecode input) ↔
      output=aesWordSboxBits box input := by
  constructor
  · intro h
    have he := congrArg aesSourceWordAssignment h
    simpa only [aes_source_word_assignment_decode,aesWordSboxBits] using he
  · intro h
    have hd := congrArg aesSourceWordDecode h
    simpa only [aesWordSboxBits,aes_source_word_decode_assignment] using hd

theorem aes_word_sbox_qubo_encodes_bits {a : Nat} (q : Quadratic (16+a))
    (box : AesByte → AesByte)
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=box ab.1)) :
    Encodes
      (fun (words : Assignment 32 × Assignment 32) (s : Assignment (a*4)) =>
        (aesWordSboxQubo q).eval
          (joinAssignment (joinAssignment words.1 words.2) s))
      (fun words => words.2=aesWordSboxBits box words.1) := by
  have hw := aes_word_sbox_qubo_encodes_bytes q box he
  refine ⟨?_,?_⟩
  · intro words s
    have h := hw.nonnegative (aesSourceWordDecode words.1,aesSourceWordDecode words.2) s
    simpa only [aes_source_word_assignment_decode] using h
  · intro words
    have h := hw.zero_iff (aesSourceWordDecode words.1,aesSourceWordDecode words.2)
    simpa only [aes_source_word_assignment_decode,aes_word_sbox_bits_graph] using h

theorem aes_word_sbox_bits_source_sub_word (input : Assignment 32) :
    aesWordSboxBits aesReferenceSbox input=aesSourceSubWord input := by
  have h := aes_source_sub_word_assignment (aesSourceWordDecode input)
  rw [aes_source_word_assignment_decode] at h
  exact h.symm

end CryptoQUBO
