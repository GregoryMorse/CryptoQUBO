module
public import CryptoQUBO.QuboRowEncoding
public import CryptoQUBO.AesSourceWordCoordinates
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def aesWordXorRowInput (row : Fin 32) (j : Fin 2) : Fin 64 :=
  if j.val=0 then inputIndex 32 32 row else auxIndex 32 32 row

theorem aes_word_xor_row_apply (input key : Assignment 32) :
    quboRowApply aesWordXorRowInput (joinAssignment input key)=
      aesSourceWordXor input key := by
  funext i
  change Bool.xor (joinAssignment input key (aesWordXorRowInput i 0))
    (Bool.xor (joinAssignment input key (aesWordXorRowInput i 1)) false)=_
  simp [aesWordXorRowInput,joinAssignment_input,joinAssignment_aux,aesSourceWordXor]

def aesWordXorQubo : Quadratic 128 :=
  quboRowQubo aesWordXorRowInput

theorem aes_word_xor_qubo_encodes_bits :
    Encodes
      (fun (words : Assignment 32 × Assignment 32 × Assignment 32)
        (s : Assignment 32) => aesWordXorQubo.eval
          (joinAssignment (joinAssignment (joinAssignment words.1 words.2.1) words.2.2) s))
      (fun words => words.2.2=aesSourceWordXor words.1 words.2.1) := by
  have he := qubo_row_qubo_encodes aesWordXorRowInput
  refine ⟨fun words s => he.nonnegative
    (joinAssignment words.1 words.2.1,words.2.2) s,?_⟩
  intro words
  have hz := he.zero_iff (joinAssignment words.1 words.2.1,words.2.2)
  dsimp only at hz
  rw [aes_word_xor_row_apply] at hz
  exact hz

theorem aes_word_xor_qubo_encodes_bytes :
    Encodes
      (fun (words : AesWord × AesWord × AesWord) (s : Assignment 32) =>
        aesWordXorQubo.eval (joinAssignment
          (joinAssignment (joinAssignment (aesSourceWordAssignment words.1)
            (aesSourceWordAssignment words.2.1)) (aesSourceWordAssignment words.2.2)) s))
      (fun words => words.2.2=aesWordXor words.1 words.2.1) := by
  refine ⟨fun words s => aes_word_xor_qubo_encodes_bits.nonnegative
    (aesSourceWordAssignment words.1,aesSourceWordAssignment words.2.1,
      aesSourceWordAssignment words.2.2) s,?_⟩
  intro words
  have hz := aes_word_xor_qubo_encodes_bits.zero_iff
    (aesSourceWordAssignment words.1,aesSourceWordAssignment words.2.1,
      aesSourceWordAssignment words.2.2)
  dsimp only at hz
  rw [aes_source_word_xor_assignment] at hz
  constructor
  · intro h
    exact aes_source_word_assignment_injective (hz.mp h)
  · intro h
    apply hz.mpr
    rw [h]

theorem aes_word_xor_qubo_global_nonnegative (z : Assignment 128) :
    0≤aesWordXorQubo.eval z :=
  qubo_row_qubo_global_nonnegative aesWordXorRowInput z

end CryptoQUBO
