module
public import CryptoQUBO.AesRoundsReference
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

inductive AesKeySize where
  | aes128
  | aes192
  | aes256
deriving DecidableEq, Repr

def aesKeyWords : AesKeySize → Nat
  | .aes128 => 4
  | .aes192 => 6
  | .aes256 => 8

def aesRoundCount : AesKeySize → Nat
  | .aes128 => 10
  | .aes192 => 12
  | .aes256 => 14

def aesExpandedWordCount (size : AesKeySize) : Nat :=
  4*(aesRoundCount size+1)

theorem aes_key_words_pos (size : AesKeySize) : 0<aesKeyWords size := by
  cases size <;> decide

theorem aes_round_count_pos (size : AesKeySize) : 0<aesRoundCount size := by
  cases size <;> decide

theorem aes_key_words_lt_expanded (size : AesKeySize) :
    aesKeyWords size<aesExpandedWordCount size := by
  cases size <;> decide

abbrev AesWord := Fin 4 → AesByte
abbrev AesOriginalKey (size : AesKeySize) := Fin (aesKeyWords size) → AesWord

def aesWordXor (a b : AesWord) : AesWord :=
  fun r => aesByteXor (a r) (b r)

def aesRotWordReference (word : AesWord) : AesWord :=
  fun r => word ⟨(r.val+1)%4,Nat.mod_lt _ (by decide)⟩

def aesSubWordReference (word : AesWord) : AesWord :=
  fun r => aesReferenceSbox (word r)

def aesRoundConstantByte (j : Nat) : AesByte :=
  if j=0 then 0 else aesPolynomialPow 2 (j-1)

def aesRoundConstantWord (j : Nat) : AesWord :=
  fun r => if r.val=0 then aesRoundConstantByte j else 0

def aesRoundConstantTable (j : Fin 10) : AesByte :=
  match j.val with
  | 0 => 1 | 1 => 2 | 2 => 4 | 3 => 8 | 4 => 16
  | 5 => 32 | 6 => 64 | 7 => 128 | 8 => 27 | _ => 54

theorem aes_round_constant_table :
    ∀ j : Fin 10, aesRoundConstantByte (j.val+1)=aesRoundConstantTable j := by
  decide +kernel

def aesKeyExpansionTemp (size : AesKeySize) (i : Nat) (previous : AesWord) : AesWord :=
  if i%aesKeyWords size=0 then
    aesWordXor (aesSubWordReference (aesRotWordReference previous))
      (aesRoundConstantWord (i/aesKeyWords size))
  else if 6<aesKeyWords size ∧ i%aesKeyWords size=4 then
    aesSubWordReference previous
  else previous

def aesKeyExpansionStep (size : AesKeySize) (key : AesOriginalKey size)
    (words : Nat → AesWord) (i : Nat) : AesWord :=
  if hi : i<aesKeyWords size then key ⟨i,hi⟩
  else aesWordXor (words (i-aesKeyWords size))
    (aesKeyExpansionTemp size i (words (i-1)))

def aesExpandedWord (size : AesKeySize) (key : AesOriginalKey size)
    (i : Nat) : AesWord :=
  if hi : i<aesKeyWords size then key ⟨i,hi⟩
  else aesWordXor (aesExpandedWord size key (i-aesKeyWords size))
    (aesKeyExpansionTemp size i (aesExpandedWord size key (i-1)))
termination_by i
decreasing_by
  all_goals
    have hn := aes_key_words_pos size
    omega

theorem aes_expanded_word_recurrence (size : AesKeySize) (key : AesOriginalKey size)
    (i : Nat) :
    aesExpandedWord size key i=aesKeyExpansionStep size key (aesExpandedWord size key) i := by
  rw [aesExpandedWord]
  rfl

theorem aes_expanded_word_initial (size : AesKeySize) (key : AesOriginalKey size)
    (i : Fin (aesKeyWords size)) :
    aesExpandedWord size key i.val=key i := by
  rw [aes_expanded_word_recurrence]
  simp only [aesKeyExpansionStep,dite_eq_left i.isLt]

theorem aes_expanded_word_noninitial (size : AesKeySize) (key : AesOriginalKey size)
    (i : Nat) (hi : aesKeyWords size≤i) :
    aesExpandedWord size key i =
      aesWordXor (aesExpandedWord size key (i-aesKeyWords size))
        (aesKeyExpansionTemp size i (aesExpandedWord size key (i-1))) := by
  rw [aes_expanded_word_recurrence]
  simp only [aesKeyExpansionStep,dite_eq_right (by omega : ¬i<aesKeyWords size)]

def AesKeyExpansionSchedule (size : AesKeySize) (key : AesOriginalKey size)
    (words : Nat → AesWord) : Prop :=
  ∀ i, i<aesExpandedWordCount size → words i=aesKeyExpansionStep size key words i

theorem aes_expanded_word_is_schedule (size : AesKeySize) (key : AesOriginalKey size) :
    AesKeyExpansionSchedule size key (aesExpandedWord size key) :=
  fun i _ => aes_expanded_word_recurrence size key i

theorem aes_key_expansion_schedule_unique (size : AesKeySize)
    (key : AesOriginalKey size) (words : Nat → AesWord)
    (h : AesKeyExpansionSchedule size key words) :
    ∀ i, i<aesExpandedWordCount size → words i=aesExpandedWord size key i := by
  intro i
  induction i using Nat.strongRecOn with
  | ind i ih =>
    intro hib
    rw [h i hib,aes_expanded_word_recurrence]
    by_cases hin : i<aesKeyWords size
    · simp only [aesKeyExpansionStep,dite_eq_left hin]
    · simp only [aesKeyExpansionStep,dite_eq_right hin]
      have hn := aes_key_words_pos size
      have hp : i-aesKeyWords size<i := by omega
      have hq : i-1<i := by omega
      rw [ih (i-aesKeyWords size) hp (by omega),ih (i-1) hq (by omega)]

theorem aes_key_expansion_schedules_agree (size : AesKeySize)
    (key : AesOriginalKey size) (a b : Nat → AesWord)
    (ha : AesKeyExpansionSchedule size key a) (hb : AesKeyExpansionSchedule size key b) :
    ∀ i, i<aesExpandedWordCount size → a i=b i := by
  intro i hi
  rw [aes_key_expansion_schedule_unique size key a ha i hi,
    aes_key_expansion_schedule_unique size key b hb i hi]

def aesExpandedKey (size : AesKeySize) (key : AesOriginalKey size) :
    Fin (aesExpandedWordCount size) → AesWord :=
  fun i => aesExpandedWord size key i.val

def aesRoundKeyReference (size : AesKeySize) (key : AesOriginalKey size)
    (round : Nat) : AesState :=
  fun c => aesExpandedWord size key (4*round+c.val)

theorem aes_round_key_index_bound (size : AesKeySize)
    (round : Fin (aesRoundCount size+1)) (c : Fin 4) :
    4*round.val+c.val<aesExpandedWordCount size := by
  have hr := round.isLt
  have hc := c.isLt
  unfold aesExpandedWordCount
  omega

theorem aes_round_key_from_expanded (size : AesKeySize) (key : AesOriginalKey size)
    (round : Fin (aesRoundCount size+1)) (c : Fin 4) :
    aesRoundKeyReference size key round.val c =
      aesExpandedKey size key ⟨4*round.val+c.val,aes_round_key_index_bound size round c⟩ := by
  rfl

theorem aes_key_expansion_schedule_round_key (size : AesKeySize)
    (key : AesOriginalKey size) (words : Nat → AesWord)
    (h : AesKeyExpansionSchedule size key words)
    (round : Fin (aesRoundCount size+1)) :
    (fun c : Fin 4 => words (4*round.val+c.val))=aesRoundKeyReference size key round.val := by
  funext c
  exact aes_key_expansion_schedule_unique size key words h _ (aes_round_key_index_bound size round c)

def aesMiddleRoundKeys (size : AesKeySize) (key : AesOriginalKey size) : List AesState :=
  (List.range (aesRoundCount size-1)).map (fun i => aesRoundKeyReference size key (i+1))

theorem aes_middle_round_keys_length (size : AesKeySize) (key : AesOriginalKey size) :
    (aesMiddleRoundKeys size key).length=aesRoundCount size-1 := by
  simp only [aesMiddleRoundKeys,List.length_map,List.length_range]

def aesEncryptReference (size : AesKeySize) (key : AesOriginalKey size)
    (state : AesState) : AesState :=
  aesCipherReference (aesRoundKeyReference size key 0)
    (aesMiddleRoundKeys size key) (aesRoundKeyReference size key (aesRoundCount size)) state

def aesDecryptReference (size : AesKeySize) (key : AesOriginalKey size)
    (state : AesState) : AesState :=
  aesInverseCipherReference (aesRoundKeyReference size key 0)
    (aesMiddleRoundKeys size key) (aesRoundKeyReference size key (aesRoundCount size)) state

theorem aes_decrypt_encrypt_reference (size : AesKeySize) (key : AesOriginalKey size)
    (state : AesState) :
    aesDecryptReference size key (aesEncryptReference size key state)=state := by
  exact aes_inverse_cipher_reference _ _ _ state

theorem aes_encrypt_decrypt_reference (size : AesKeySize) (key : AesOriginalKey size)
    (state : AesState) :
    aesEncryptReference size key (aesDecryptReference size key state)=state := by
  exact aes_cipher_inverse_reference _ _ _ state

theorem aes_encrypt_reference_injective (size : AesKeySize) (key : AesOriginalKey size) :
    Function.Injective (aesEncryptReference size key) := by
  intro a b h
  have hd := congrArg (aesDecryptReference size key) h
  simpa only [aes_decrypt_encrypt_reference] using hd

theorem aes_encrypt_reference_surjective (size : AesKeySize) (key : AesOriginalKey size) :
    ∀ output, ∃ input, aesEncryptReference size key input=output :=
  fun output => ⟨aesDecryptReference size key output,
    aes_encrypt_decrypt_reference size key output⟩

end CryptoQUBO
