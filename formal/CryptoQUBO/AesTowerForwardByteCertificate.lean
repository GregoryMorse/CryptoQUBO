module
public import CryptoQUBO.AesTowerMsbQubos
public import CryptoQUBO.AesGenericWordSboxQubo
public import CryptoQUBO.AesGenericKeyScheduleCounts
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

structure AesTowerForwardByteCertificate where
  qubo : Quadratic 110
  encodes : Encodes
    (fun (ab : AesByte × AesByte) (s : Assignment 94) => qubo.eval
      (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
    (fun ab => ab.2=aesReferenceSbox ab.1)
  nonnegative : ∀ z, 0≤qubo.eval z

def towerForward0ByteCertificate : AesTowerForwardByteCertificate where
  qubo := towerForward0MsbQubo
  encodes := tower_forward0_msb_qubo_encodes_bytes
  nonnegative := tower_forward0_msb_qubo_global_nonnegative

def towerForward4ByteCertificate : AesTowerForwardByteCertificate where
  qubo := towerForward4MsbQubo
  encodes := tower_forward4_msb_qubo_encodes_bytes
  nonnegative := tower_forward4_msb_qubo_global_nonnegative

theorem aes_tower_source_sbox_layer_qubo_encodes (c : AesTowerForwardByteCertificate) :
    Encodes
      (fun (states : AesState × AesState) (s : Assignment 1504) =>
        (aesSboxLayerQubo (a:=94) c.qubo).eval (joinAssignment
          (joinAssignment (aesRectLsbAssignment states.1) (aesRectLsbAssignment states.2)) s))
      (fun states => states.2=aesSubBytesReference states.1) :=
  aes_sbox_layer_qubo_encodes (a:=94) c.qubo aesReferenceSbox c.encodes

theorem aes_tower_source_sbox_layer_nonnegative (c : AesTowerForwardByteCertificate)
    (z : Assignment 1760) : 0≤(aesSboxLayerQubo (a:=94) c.qubo).eval z :=
  aes_sbox_layer_qubo_global_nonnegative (a:=94) c.qubo c.nonnegative z

theorem aes_tower_source_subword_qubo_encodes_bytes (c : AesTowerForwardByteCertificate) :
    Encodes
      (fun (words : AesWord × AesWord) (s : Assignment 376) =>
        (aesWordSboxQubo (a:=94) c.qubo).eval (joinAssignment
          (joinAssignment (aesSourceWordAssignment words.1) (aesSourceWordAssignment words.2)) s))
      (fun words => words.2=aesSubWordReference words.1) :=
  aes_word_sbox_qubo_encodes_bytes (a:=94) c.qubo aesReferenceSbox c.encodes

theorem aes_tower_source_subword_qubo_encodes_bits (c : AesTowerForwardByteCertificate) :
    Encodes
      (fun (words : Assignment 32 × Assignment 32) (s : Assignment 376) =>
        (aesWordSboxQubo (a:=94) c.qubo).eval (joinAssignment (joinAssignment words.1 words.2) s))
      (fun words => words.2=aesSourceSubWord words.1) := by
  simpa only [aes_word_sbox_bits_source_sub_word] using
    aes_word_sbox_qubo_encodes_bits (a:=94) c.qubo aesReferenceSbox c.encodes

theorem aes_tower_source_subword_qubo_nonnegative (c : AesTowerForwardByteCertificate)
    (z : Assignment 440) : 0≤(aesWordSboxQubo (a:=94) c.qubo).eval z :=
  aes_word_sbox_qubo_global_nonnegative (a:=94) c.qubo c.nonnegative z

theorem aes_tower_key_schedule_qubo_encodes_expanded (c : AesTowerForwardByteCertificate)
    (size : AesKeySize) :
    Encodes
      (fun (v : Assignment (aesExpandedWordCount size*32))
        (s : Assignment (constraintFamilyAuxiliaryCount (aesKeyScheduleConstraints (a:=94) c.qubo c.encodes size))) =>
        (aesKeyScheduleQubo (a:=94) c.qubo c.encodes size).eval (joinAssignment v s))
      (AesKeyTraceExpanded size) :=
  aes_key_schedule_qubo_encodes_expanded (a:=94) c.qubo c.encodes size

theorem aes_tower_key_schedule_qubo_global_nonnegative (c : AesTowerForwardByteCertificate)
    (size : AesKeySize)
    (z : Assignment (aesExpandedWordCount size*32+
      constraintFamilyAuxiliaryCount (aesKeyScheduleConstraints (a:=94) c.qubo c.encodes size))) :
    0≤(aesKeyScheduleQubo (a:=94) c.qubo c.encodes size).eval z :=
  aes_key_schedule_qubo_global_nonnegative (a:=94) c.qubo c.encodes size z

theorem aes_tower_key_schedule_physical_counts (c : AesTowerForwardByteCertificate)
    (size : AesKeySize) :
    aesExpandedWordCount size*32+
      constraintFamilyAuxiliaryCount (aesKeyScheduleConstraints (a:=94) c.qubo c.encodes size) =
      match size with | .aes128 => 6768 | .aes192 => 6400 | .aes256 => 8888 := by
  rw [aes_key_schedule_auxiliary_count_formula]
  cases size <;> rfl

end CryptoQUBO
