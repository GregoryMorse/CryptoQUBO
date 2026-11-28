module
public import CryptoQUBO.AesGenericWordSboxQubo
public import CryptoQUBO.QuboSharedComposition
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def aesSourceRotWordBitIndex (i : Fin 32) : Fin 32 :=
  aesSourceStoredIndex (aesSourceRotSubSlot (aesSourceStoredSlot i)) (aesSourceStoredBit i)

def aesSourceRotWordBits (bits : Assignment 32) : Assignment 32 :=
  fun i => bits (aesSourceRotWordBitIndex i)

theorem aes_source_rot_word_bits_assignment (word : AesWord) :
    aesSourceRotWordBits (aesSourceWordAssignment word)=
      aesSourceWordAssignment (aesRotWordReference word) := by
  funext i
  simp only [aesSourceRotWordBits,aesSourceRotWordBitIndex,aesSourceWordAssignment,
    aes_source_stored_slot_index,aes_source_stored_bit_index,aes_source_rot_sub_slot,
    aesRotWordReference]

theorem aes_source_rot_word_stored_byte (bits : Assignment 32) (slot : Fin 4) :
    aesSourceStoredByte (aesSourceRotWordBits bits) slot=
      aesSourceStoredByte bits (aesSourceRotSubSlot slot) := by
  unfold aesSourceStoredByte
  congr 1
  funext b
  simp only [aesSourceRotWordBits,aesSourceRotWordBitIndex,
    aes_source_stored_slot_index,aes_source_stored_bit_index]

theorem aes_source_sub_word_rot_bits (bits : Assignment 32) :
    aesSourceSubWord (aesSourceRotWordBits bits)=aesSourceRotSubWord bits := by
  funext i
  simp only [aesSourceSubWord,aesSourceRotSubWord,aes_source_rot_word_stored_byte]

def aesRotWordSboxWires (i : Fin 64) : Fin 64 :=
  if hi : i.val<32 then inputIndex 32 32 (aesSourceRotWordBitIndex ⟨i.val,hi⟩)
  else i

theorem aes_rot_word_sbox_wires_join (input output : Assignment 32) :
    (fun i => joinAssignment input output (aesRotWordSboxWires i))=
      joinAssignment (aesSourceRotWordBits input) output := by
  funext i
  by_cases hi : i.val<32
  · simp only [aesRotWordSboxWires,dite_eq_left hi]
    rw [joinAssignment_input]
    simp only [joinAssignment,dite_eq_left hi,aesSourceRotWordBits]
  · simp only [aesRotWordSboxWires,dite_eq_right hi,joinAssignment]

def aesRotWordSboxQubo {a : Nat} (q : Quadratic (16+a)) : Quadratic (64+a*4) :=
  quboLiftQubo (a:=a*4) aesRotWordSboxWires (aesWordSboxQubo q)

theorem aes_rot_word_sbox_qubo_eval {a : Nat} (q : Quadratic (16+a))
    (input output : Assignment 32) (aux : Assignment (a*4)) :
    (aesRotWordSboxQubo q).eval (joinAssignment (joinAssignment input output) aux)=
      (aesWordSboxQubo q).eval
        (joinAssignment (joinAssignment (aesSourceRotWordBits input) output) aux) := by
  rw [aesRotWordSboxQubo,qubo_lift_qubo_eval,aes_rot_word_sbox_wires_join]

theorem aes_rot_word_sbox_qubo_global_nonnegative {a : Nat} (q : Quadratic (16+a))
    (hn : ∀ z, 0≤q.eval z) (z : Assignment (64+a*4)) :
    0≤(aesRotWordSboxQubo q).eval z :=
  qubo_lift_qubo_global_nonnegative (a:=a*4) aesRotWordSboxWires (aesWordSboxQubo q)
    (aes_word_sbox_qubo_global_nonnegative q hn) z

theorem aes_rot_word_sbox_qubo_encodes_bytes {a : Nat} (q : Quadratic (16+a))
    (box : AesByte → AesByte)
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=box ab.1)) :
    Encodes
      (fun (words : AesWord × AesWord) (s : Assignment (a*4)) =>
        (aesRotWordSboxQubo q).eval (joinAssignment
          (joinAssignment (aesSourceWordAssignment words.1)
            (aesSourceWordAssignment words.2)) s))
      (fun words => words.2=aesWordSboxReference box (aesRotWordReference words.1)) := by
  have hb := aes_word_sbox_qubo_encodes_bytes q box he
  refine ⟨?_,?_⟩
  · intro words s
    dsimp only
    rw [aes_rot_word_sbox_qubo_eval q,aes_source_rot_word_bits_assignment]
    exact hb.nonnegative (aesRotWordReference words.1,words.2) s
  · intro words
    have h := hb.zero_iff (aesRotWordReference words.1,words.2)
    simpa only [aes_rot_word_sbox_qubo_eval,aes_source_rot_word_bits_assignment] using h

theorem aes_rot_word_subword_qubo_encodes_bits {a : Nat} (q : Quadratic (16+a))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1)) :
    Encodes
      (fun (words : Assignment 32 × Assignment 32) (s : Assignment (a*4)) =>
        (aesRotWordSboxQubo q).eval
          (joinAssignment (joinAssignment words.1 words.2) s))
      (fun words => words.2=aesSourceRotSubWord words.1) := by
  have hb := aes_word_sbox_qubo_encodes_bits q aesReferenceSbox he
  refine ⟨?_,?_⟩
  · intro words s
    dsimp only
    rw [aes_rot_word_sbox_qubo_eval q]
    exact hb.nonnegative (aesSourceRotWordBits words.1,words.2) s
  · intro words
    have h := hb.zero_iff (aesSourceRotWordBits words.1,words.2)
    simpa only [aes_rot_word_sbox_qubo_eval,aes_word_sbox_bits_source_sub_word,
      aes_source_sub_word_rot_bits] using h

end CryptoQUBO
