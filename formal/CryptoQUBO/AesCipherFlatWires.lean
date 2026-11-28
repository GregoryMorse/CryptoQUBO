module
public import CryptoQUBO.AesGenericCipherQuboPhysical
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

abbrev aesCipherExternalCount (size : AesKeySize) : Nat := aesKeyWords size*32+256

abbrev aesCipherIntermediateCount (size : AesKeySize) : Nat :=
  (aesExpandedWordCount size-aesKeyWords size)*32+aesRoundCount size*128

theorem aes_cipher_external_intermediate_dimension (size : AesKeySize) :
    aesCipherExternalCount size+aesCipherIntermediateCount size=aesCipherLogicalCount size := by
  cases size <;> rfl

def aesCipherFlatLogicalIndex (size : AesKeySize) (i : Nat) : Nat :=
  if i<aesExpandedWordCount size*32 then
    if i<aesKeyWords size*32 then i
    else aesCipherExternalCount size+(i-aesKeyWords size*32)
  else if i-aesExpandedWordCount size*32<128 then aesKeyWords size*32+(i-aesExpandedWordCount size*32)
  else if (aesRoundCount size+1)*128≤i-aesExpandedWordCount size*32 then
    aesKeyWords size*32+128+(i-aesExpandedWordCount size*32-(aesRoundCount size+1)*128)
  else aesCipherExternalCount size+(aesExpandedWordCount size-aesKeyWords size)*32+
    (i-aesExpandedWordCount size*32-128)

def aesCipherUnflatLogicalIndex (size : AesKeySize) (i : Nat) : Nat :=
  if i<aesCipherExternalCount size then
    if i<aesKeyWords size*32 then i
    else if i<aesKeyWords size*32+128 then aesExpandedWordCount size*32+(i-aesKeyWords size*32)
    else aesExpandedWordCount size*32+(aesRoundCount size+1)*128+(i-aesKeyWords size*32-128)
  else if i-aesCipherExternalCount size<(aesExpandedWordCount size-aesKeyWords size)*32 then
    aesKeyWords size*32+(i-aesCipherExternalCount size)
  else aesExpandedWordCount size*32+128+
    (i-aesCipherExternalCount size-(aesExpandedWordCount size-aesKeyWords size)*32)

theorem aes_cipher_flat_logical_index_bound (size : AesKeySize) (i : Nat)
    (hi : i<aesCipherLogicalCount size) :
    aesCipherFlatLogicalIndex size i<aesCipherExternalCount size+aesCipherIntermediateCount size := by
  unfold aesCipherFlatLogicalIndex
  cases size with
  | aes128 =>
    have hK : aesExpandedWordCount .aes128*32=1408 := rfl
    have hN : aesKeyWords .aes128*32=128 := rfl
    have hL : (aesRoundCount .aes128+1)*128=1408 := rfl
    have hV : aesCipherLogicalCount .aes128=2944 := rfl
    have hE : aesCipherExternalCount .aes128=384 := rfl
    have hG : (aesExpandedWordCount .aes128-aesKeyWords .aes128)*32=1280 := rfl
    have hI : aesCipherIntermediateCount .aes128=2560 := rfl
    simp only [hK,hN,hL,hV,hE,hG,hI] at *
    repeat (first | omega | split)
  | aes192 =>
    have hK : aesExpandedWordCount .aes192*32=1664 := rfl
    have hN : aesKeyWords .aes192*32=192 := rfl
    have hL : (aesRoundCount .aes192+1)*128=1664 := rfl
    have hV : aesCipherLogicalCount .aes192=3456 := rfl
    have hE : aesCipherExternalCount .aes192=448 := rfl
    have hG : (aesExpandedWordCount .aes192-aesKeyWords .aes192)*32=1472 := rfl
    have hI : aesCipherIntermediateCount .aes192=3008 := rfl
    simp only [hK,hN,hL,hV,hE,hG,hI] at *
    repeat (first | omega | split)
  | aes256 =>
    have hK : aesExpandedWordCount .aes256*32=1920 := rfl
    have hN : aesKeyWords .aes256*32=256 := rfl
    have hL : (aesRoundCount .aes256+1)*128=1920 := rfl
    have hV : aesCipherLogicalCount .aes256=3968 := rfl
    have hE : aesCipherExternalCount .aes256=512 := rfl
    have hG : (aesExpandedWordCount .aes256-aesKeyWords .aes256)*32=1664 := rfl
    have hI : aesCipherIntermediateCount .aes256=3456 := rfl
    simp only [hK,hN,hL,hV,hE,hG,hI] at *
    repeat (first | omega | split)

theorem aes_cipher_unflat_logical_index_bound (size : AesKeySize) (i : Nat)
    (hi : i<aesCipherExternalCount size+aesCipherIntermediateCount size) :
    aesCipherUnflatLogicalIndex size i<aesCipherLogicalCount size := by
  unfold aesCipherUnflatLogicalIndex
  cases size with
  | aes128 =>
    have hK : aesExpandedWordCount .aes128*32=1408 := rfl
    have hN : aesKeyWords .aes128*32=128 := rfl
    have hL : (aesRoundCount .aes128+1)*128=1408 := rfl
    have hV : aesCipherLogicalCount .aes128=2944 := rfl
    have hE : aesCipherExternalCount .aes128=384 := rfl
    have hG : (aesExpandedWordCount .aes128-aesKeyWords .aes128)*32=1280 := rfl
    have hI : aesCipherIntermediateCount .aes128=2560 := rfl
    simp only [hK,hN,hL,hV,hE,hG,hI] at *
    repeat (first | omega | split)
  | aes192 =>
    have hK : aesExpandedWordCount .aes192*32=1664 := rfl
    have hN : aesKeyWords .aes192*32=192 := rfl
    have hL : (aesRoundCount .aes192+1)*128=1664 := rfl
    have hV : aesCipherLogicalCount .aes192=3456 := rfl
    have hE : aesCipherExternalCount .aes192=448 := rfl
    have hG : (aesExpandedWordCount .aes192-aesKeyWords .aes192)*32=1472 := rfl
    have hI : aesCipherIntermediateCount .aes192=3008 := rfl
    simp only [hK,hN,hL,hV,hE,hG,hI] at *
    repeat (first | omega | split)
  | aes256 =>
    have hK : aesExpandedWordCount .aes256*32=1920 := rfl
    have hN : aesKeyWords .aes256*32=256 := rfl
    have hL : (aesRoundCount .aes256+1)*128=1920 := rfl
    have hV : aesCipherLogicalCount .aes256=3968 := rfl
    have hE : aesCipherExternalCount .aes256=512 := rfl
    have hG : (aesExpandedWordCount .aes256-aesKeyWords .aes256)*32=1664 := rfl
    have hI : aesCipherIntermediateCount .aes256=3456 := rfl
    simp only [hK,hN,hL,hV,hE,hG,hI] at *
    repeat (first | omega | split)

theorem aes_cipher_unflat_flat_logical_index (size : AesKeySize) (i : Nat)
    (hi : i<aesCipherLogicalCount size) :
    aesCipherUnflatLogicalIndex size (aesCipherFlatLogicalIndex size i)=i := by
  unfold aesCipherFlatLogicalIndex aesCipherUnflatLogicalIndex
  cases size with
  | aes128 =>
    have hK : aesExpandedWordCount .aes128*32=1408 := rfl
    have hN : aesKeyWords .aes128*32=128 := rfl
    have hL : (aesRoundCount .aes128+1)*128=1408 := rfl
    have hV : aesCipherLogicalCount .aes128=2944 := rfl
    have hE : aesCipherExternalCount .aes128=384 := rfl
    have hG : (aesExpandedWordCount .aes128-aesKeyWords .aes128)*32=1280 := rfl
    have hI : aesCipherIntermediateCount .aes128=2560 := rfl
    simp only [hK,hN,hL,hV,hE,hG,hI] at *
    repeat (first | omega | split)
  | aes192 =>
    have hK : aesExpandedWordCount .aes192*32=1664 := rfl
    have hN : aesKeyWords .aes192*32=192 := rfl
    have hL : (aesRoundCount .aes192+1)*128=1664 := rfl
    have hV : aesCipherLogicalCount .aes192=3456 := rfl
    have hE : aesCipherExternalCount .aes192=448 := rfl
    have hG : (aesExpandedWordCount .aes192-aesKeyWords .aes192)*32=1472 := rfl
    have hI : aesCipherIntermediateCount .aes192=3008 := rfl
    simp only [hK,hN,hL,hV,hE,hG,hI] at *
    repeat (first | omega | split)
  | aes256 =>
    have hK : aesExpandedWordCount .aes256*32=1920 := rfl
    have hN : aesKeyWords .aes256*32=256 := rfl
    have hL : (aesRoundCount .aes256+1)*128=1920 := rfl
    have hV : aesCipherLogicalCount .aes256=3968 := rfl
    have hE : aesCipherExternalCount .aes256=512 := rfl
    have hG : (aesExpandedWordCount .aes256-aesKeyWords .aes256)*32=1664 := rfl
    have hI : aesCipherIntermediateCount .aes256=3456 := rfl
    simp only [hK,hN,hL,hV,hE,hG,hI] at *
    repeat (first | omega | split)

theorem aes_cipher_flat_unflat_logical_index (size : AesKeySize) (i : Nat)
    (hi : i<aesCipherExternalCount size+aesCipherIntermediateCount size) :
    aesCipherFlatLogicalIndex size (aesCipherUnflatLogicalIndex size i)=i := by
  unfold aesCipherFlatLogicalIndex aesCipherUnflatLogicalIndex
  cases size with
  | aes128 =>
    have hK : aesExpandedWordCount .aes128*32=1408 := rfl
    have hN : aesKeyWords .aes128*32=128 := rfl
    have hL : (aesRoundCount .aes128+1)*128=1408 := rfl
    have hV : aesCipherLogicalCount .aes128=2944 := rfl
    have hE : aesCipherExternalCount .aes128=384 := rfl
    have hG : (aesExpandedWordCount .aes128-aesKeyWords .aes128)*32=1280 := rfl
    have hI : aesCipherIntermediateCount .aes128=2560 := rfl
    simp only [hK,hN,hL,hV,hE,hG,hI] at *
    repeat (first | omega | split)
  | aes192 =>
    have hK : aesExpandedWordCount .aes192*32=1664 := rfl
    have hN : aesKeyWords .aes192*32=192 := rfl
    have hL : (aesRoundCount .aes192+1)*128=1664 := rfl
    have hV : aesCipherLogicalCount .aes192=3456 := rfl
    have hE : aesCipherExternalCount .aes192=448 := rfl
    have hG : (aesExpandedWordCount .aes192-aesKeyWords .aes192)*32=1472 := rfl
    have hI : aesCipherIntermediateCount .aes192=3008 := rfl
    simp only [hK,hN,hL,hV,hE,hG,hI] at *
    repeat (first | omega | split)
  | aes256 =>
    have hK : aesExpandedWordCount .aes256*32=1920 := rfl
    have hN : aesKeyWords .aes256*32=256 := rfl
    have hL : (aesRoundCount .aes256+1)*128=1920 := rfl
    have hV : aesCipherLogicalCount .aes256=3968 := rfl
    have hE : aesCipherExternalCount .aes256=512 := rfl
    have hG : (aesExpandedWordCount .aes256-aesKeyWords .aes256)*32=1664 := rfl
    have hI : aesCipherIntermediateCount .aes256=3456 := rfl
    simp only [hK,hN,hL,hV,hE,hG,hI] at *
    repeat (first | omega | split)

def aesCipherFlatLogicalWires (size : AesKeySize) :
    Fin (aesCipherLogicalCount size) → Fin (aesCipherExternalCount size+aesCipherIntermediateCount size) :=
  fun i => ⟨aesCipherFlatLogicalIndex size i.val,aes_cipher_flat_logical_index_bound size i.val i.isLt⟩

def aesCipherUnflatLogicalWires (size : AesKeySize) :
    Fin (aesCipherExternalCount size+aesCipherIntermediateCount size) → Fin (aesCipherLogicalCount size) :=
  fun i => ⟨aesCipherUnflatLogicalIndex size i.val,aes_cipher_unflat_logical_index_bound size i.val i.isLt⟩

theorem aes_cipher_unflat_flat_logical_wires (size : AesKeySize)
    (i : Fin (aesCipherLogicalCount size)) :
    aesCipherUnflatLogicalWires size (aesCipherFlatLogicalWires size i)=i := by
  apply Fin.ext
  exact aes_cipher_unflat_flat_logical_index size i.val i.isLt

theorem aes_cipher_flat_unflat_logical_wires (size : AesKeySize)
    (i : Fin (aesCipherExternalCount size+aesCipherIntermediateCount size)) :
    aesCipherFlatLogicalWires size (aesCipherUnflatLogicalWires size i)=i := by
  apply Fin.ext
  exact aes_cipher_flat_unflat_logical_index size i.val i.isLt

theorem aes_cipher_flat_logical_wires_bijective (size : AesKeySize) :
    Function.Injective (aesCipherFlatLogicalWires size) ∧
      (∀ i, ∃ j, aesCipherFlatLogicalWires size j=i) := by
  constructor
  · intro i j he
    have h := congrArg (aesCipherUnflatLogicalWires size) he
    simpa only [aes_cipher_unflat_flat_logical_wires] using h
  · intro i
    exact ⟨aesCipherUnflatLogicalWires size i,aes_cipher_flat_unflat_logical_wires size i⟩

end CryptoQUBO
