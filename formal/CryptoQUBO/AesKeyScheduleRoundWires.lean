module
public import CryptoQUBO.AesKeyScheduleSemantics
public import CryptoQUBO.AesGenericWordSboxQubo
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

theorem aes_source_word_decode_lsb_at (bits : Assignment 32) (row : Fin 4) (bit : Fin 8) :
    bits (aesSourceStoredIndex (aesSourceByteReverse row) bit)=
      aesLsbAssignment (aesSourceWordDecode bits row) bit := by
  have h := aes_source_word_assignment_at (aesSourceWordDecode bits)
    (aesSourceByteReverse row) bit
  simpa only [aes_source_word_assignment_decode,aes_source_byte_reverse_involution] using h

def aesKeyScheduleRoundWires (size : AesKeySize) (round : Fin (aesRoundCount size+1)) :
    Fin 128 → Fin (aesExpandedWordCount size*32) :=
  fun bit => aesKeyTraceIndex size (4*round.val+(aesRectColumn (n:=4) bit).val)
    (aes_round_key_index_bound size round (aesRectColumn (n:=4) bit))
    (aesSourceStoredIndex (aesSourceByteReverse (aesRectRow (n:=4) bit)) (aesRectBit (n:=4) bit))

def aesKeyScheduleRoundBits (size : AesKeySize) (v : Assignment (aesExpandedWordCount size*32))
    (round : Fin (aesRoundCount size+1)) : Assignment 128 :=
  fun bit => v (aesKeyScheduleRoundWires size round bit)

theorem aes_key_schedule_round_bits_decode (size : AesKeySize)
    (v : Assignment (aesExpandedWordCount size*32)) (round : Fin (aesRoundCount size+1)) :
    aesKeyScheduleRoundBits size v round =
      aesRectLsbAssignment (fun c : Fin 4 =>
        aesSourceWordDecode (aesKeyTraceWord size v (4*round.val+c.val))) := by
  funext bit
  have hw := aes_round_key_index_bound size round (aesRectColumn (n:=4) bit)
  change v (aesKeyTraceIndex size (4*round.val+(aesRectColumn (n:=4) bit).val) hw
    (aesSourceStoredIndex (aesSourceByteReverse (aesRectRow (n:=4) bit)) (aesRectBit (n:=4) bit)))=_
  rw [←aes_key_trace_word_at size v _ hw]
  exact aes_source_word_decode_lsb_at
    (aesKeyTraceWord size v (4*round.val+(aesRectColumn (n:=4) bit).val))
    (aesRectRow (n:=4) bit) (aesRectBit (n:=4) bit)

theorem aes_key_schedule_round_bits_reference (size : AesKeySize)
    (v : Assignment (aesExpandedWordCount size*32)) (hr : AesKeyTraceRecurrence size v)
    (round : Fin (aesRoundCount size+1)) :
    aesKeyScheduleRoundBits size v round =
      aesRectLsbAssignment (aesRoundKeyReference size (aesKeyTraceOriginalKey size v) round.val) := by
  rw [aes_key_schedule_round_bits_decode,aes_key_trace_recurrence_round_key size v hr round]

end CryptoQUBO
