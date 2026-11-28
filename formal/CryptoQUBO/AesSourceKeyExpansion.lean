module
public import CryptoQUBO.AesSourceWordCoordinates
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def aesSourceRoundConstantAt (j : Nat) : Assignment 32 :=
  if h : 0<j ∧ j≤10 then aesSourceRoundConstantBits ⟨j-1,by omega⟩
  else fun _ => false

theorem aes_source_round_constant_at (j : Nat) (hj : 0<j ∧ j≤10) :
    aesSourceRoundConstantAt j=aesSourceWordAssignment (aesRoundConstantWord j) := by
  funext i
  simp only [aesSourceRoundConstantAt,dite_eq_left hj]
  have h := aes_source_round_constant_bits ⟨j-1,by omega⟩ i
  simpa only [Fin.val_mk,show j-1+1=j by omega] using h

theorem aes_source_key_round_constant_bound (size : AesKeySize) (i : Nat)
    (hn : aesKeyWords size≤i) (hi : i<aesExpandedWordCount size) :
    0<i/aesKeyWords size ∧ i/aesKeyWords size≤10 := by
  cases size <;> simp only [aesKeyWords,aesExpandedWordCount,aesRoundCount] at * <;> omega

def aesSourceKeyExpansionTemp (size : AesKeySize) (i : Nat)
    (previous : Assignment 32) : Assignment 32 :=
  if i%aesKeyWords size=0 then
    aesSourceWordXor (aesSourceRotSubWord previous)
      (aesSourceRoundConstantAt (i/aesKeyWords size))
  else if 6<aesKeyWords size ∧ i%aesKeyWords size=4 then
    aesSourceSubWord previous
  else previous

theorem aes_source_key_expansion_temp (size : AesKeySize) (i : Nat)
    (previous : AesWord) (hn : aesKeyWords size≤i) (hi : i<aesExpandedWordCount size) :
    aesSourceKeyExpansionTemp size i (aesSourceWordAssignment previous)=
      aesSourceWordAssignment (aesKeyExpansionTemp size i previous) := by
  by_cases h0 : i%aesKeyWords size=0
  · simp only [aesSourceKeyExpansionTemp,aesKeyExpansionTemp,ite_eq_left h0,
      aes_source_rot_sub_word_assignment,
      aes_source_round_constant_at _ (aes_source_key_round_constant_bound size i hn hi),
      aes_source_word_xor_assignment]
  · by_cases h4 : 6<aesKeyWords size ∧ i%aesKeyWords size=4
    · simp only [aesSourceKeyExpansionTemp,aesKeyExpansionTemp,ite_eq_right h0,
        ite_eq_left h4,aes_source_sub_word_assignment]
    · simp only [aesSourceKeyExpansionTemp,aesKeyExpansionTemp,ite_eq_right h0,ite_eq_right h4]

def aesSourceKeyExpansionStep (size : AesKeySize)
    (key : Fin (aesKeyWords size) → Assignment 32)
    (words : Nat → Assignment 32) (i : Nat) : Assignment 32 :=
  if hi : i<aesKeyWords size then key ⟨i,hi⟩
  else aesSourceWordXor (words (i-aesKeyWords size))
    (aesSourceKeyExpansionTemp size i (words (i-1)))

theorem aes_source_key_expansion_step (size : AesKeySize) (key : AesOriginalKey size)
    (words : Nat → AesWord) (i : Nat) (hi : i<aesExpandedWordCount size) :
    aesSourceKeyExpansionStep size (fun j => aesSourceWordAssignment (key j))
      (fun j => aesSourceWordAssignment (words j)) i =
        aesSourceWordAssignment (aesKeyExpansionStep size key words i) := by
  by_cases hn : i<aesKeyWords size
  · simp only [aesSourceKeyExpansionStep,aesKeyExpansionStep,dite_eq_left hn]
  · simp only [aesSourceKeyExpansionStep,aesKeyExpansionStep,dite_eq_right hn,
      aes_source_key_expansion_temp _ _ _ (by omega) hi,aes_source_word_xor_assignment]

def AesSourceKeyPrefix (size : AesKeySize) (key : AesOriginalKey size)
    (words : Nat → Assignment 32) (n : Nat) : Prop :=
  ∀ i, i<n → words i=aesSourceWordAssignment (aesExpandedWord size key i)

theorem aes_source_key_step_from_prefix (size : AesKeySize) (key : AesOriginalKey size)
    (words : Nat → Assignment 32) (i : Nat) (hi : i<aesExpandedWordCount size)
    (h : AesSourceKeyPrefix size key words i) :
    aesSourceKeyExpansionStep size (fun j => aesSourceWordAssignment (key j)) words i=
      aesSourceWordAssignment (aesExpandedWord size key i) := by
  rw [aes_expanded_word_recurrence]
  by_cases hn : i<aesKeyWords size
  · simp only [aesSourceKeyExpansionStep,aesKeyExpansionStep,dite_eq_left hn]
  · have hp : i-aesKeyWords size<i := by
      have hk := aes_key_words_pos size
      omega
    have hq : i-1<i := by
      have hk := aes_key_words_pos size
      omega
    simp only [aesSourceKeyExpansionStep,aesKeyExpansionStep,dite_eq_right hn]
    rw [h _ hp,h _ hq,
      aes_source_key_expansion_temp _ _ _ (by omega) hi,aes_source_word_xor_assignment]

def aesSourceKeyWrite (size : AesKeySize) (key : AesOriginalKey size)
    (words : Nat → Assignment 32) (i : Nat) : Nat → Assignment 32 :=
  fun j => if j=i then
    aesSourceKeyExpansionStep size (fun k => aesSourceWordAssignment (key k)) words i
  else words j

theorem aes_source_key_write_other (size : AesKeySize) (key : AesOriginalKey size)
    (words : Nat → Assignment 32) (i j : Nat) (h : j≠i) :
    aesSourceKeyWrite size key words i j=words j := by
  simp only [aesSourceKeyWrite,ite_eq_right h]

theorem aes_source_key_write_prefix (size : AesKeySize) (key : AesOriginalKey size)
    (words : Nat → Assignment 32) (i : Nat) (hi : i<aesExpandedWordCount size)
    (h : AesSourceKeyPrefix size key words i) :
    AesSourceKeyPrefix size key (aesSourceKeyWrite size key words i) (i+1) := by
  intro j hj
  by_cases he : j=i
  · subst j
    simp only [aesSourceKeyWrite]
    exact aes_source_key_step_from_prefix size key words i hi h
  · rw [aes_source_key_write_other size key words i j he]
    exact h j (by omega)

def aesSourceKeyInitial (size : AesKeySize) (key : AesOriginalKey size) :
    Nat → Assignment 32 :=
  fun i => if hi : i<aesKeyWords size then aesSourceWordAssignment (key ⟨i,hi⟩)
    else fun _ => false

theorem aes_source_key_initial_prefix (size : AesKeySize) (key : AesOriginalKey size) :
    AesSourceKeyPrefix size key (aesSourceKeyInitial size key) (aesKeyWords size) := by
  intro i hi
  simp only [aesSourceKeyInitial,dite_eq_left hi]
  rw [aes_expanded_word_initial size key ⟨i,hi⟩]

def aesSourceKeyIterate (size : AesKeySize) (key : AesOriginalKey size) :
    Nat → (Nat → Assignment 32)
  | 0 => aesSourceKeyInitial size key
  | n+1 => aesSourceKeyWrite size key (aesSourceKeyIterate size key n)
      (aesKeyWords size+n)

theorem aes_source_key_iterate_prefix (size : AesKeySize) (key : AesOriginalKey size)
    (n : Nat) (hn : aesKeyWords size+n≤aesExpandedWordCount size) :
    AesSourceKeyPrefix size key (aesSourceKeyIterate size key n) (aesKeyWords size+n) := by
  induction n with
  | zero =>
    simpa only [Nat.add_zero,aesSourceKeyIterate] using aes_source_key_initial_prefix size key
  | succ n ih =>
    have hprefix := ih (by omega)
    have hwrite := aes_source_key_write_prefix size key (aesSourceKeyIterate size key n)
      (aesKeyWords size+n) (by omega) hprefix
    simpa only [aesSourceKeyIterate,Nat.add_succ] using hwrite

def aesSourceExpandedKeys (size : AesKeySize) (key : AesOriginalKey size) :
    Nat → Assignment 32 :=
  aesSourceKeyIterate size key (aesExpandedWordCount size-aesKeyWords size)

theorem aes_source_expanded_keys (size : AesKeySize) (key : AesOriginalKey size)
    (i : Nat) (hi : i<aesExpandedWordCount size) :
    aesSourceExpandedKeys size key i=
      aesSourceWordAssignment (aesExpandedWord size key i) := by
  have hk := aes_key_words_lt_expanded size
  have he : aesKeyWords size+(aesExpandedWordCount size-aesKeyWords size)=
      aesExpandedWordCount size := by omega
  have h := aes_source_key_iterate_prefix size key
    (aesExpandedWordCount size-aesKeyWords size) (by omega)
  rw [he] at h
  exact h i hi

theorem aes_source_expanded_keys_decode_schedule (size : AesKeySize)
    (key : AesOriginalKey size) :
    AesKeyExpansionSchedule size key (fun i => aesSourceWordDecode
      (aesSourceExpandedKeys size key i)) := by
  intro i hi
  dsimp only
  have hiword := aes_source_expanded_keys size key i hi
  rw [hiword,aes_source_word_decode_assignment,aes_expanded_word_recurrence]
  unfold aesKeyExpansionStep
  by_cases hn : i<aesKeyWords size
  · simp only [dite_eq_left hn]
  · simp only [dite_eq_right hn]
    have hk := aes_key_words_pos size
    rw [aes_source_expanded_keys size key (i-aesKeyWords size) (by omega),
      aes_source_expanded_keys size key (i-1) (by omega),
      aes_source_word_decode_assignment,aes_source_word_decode_assignment]

theorem aes_source_expanded_keys_round_key (size : AesKeySize)
    (key : AesOriginalKey size) (round : Fin (aesRoundCount size+1)) :
    (fun c : Fin 4 => aesSourceWordDecode
      (aesSourceExpandedKeys size key (4*round.val+c.val)))=
        aesRoundKeyReference size key round.val := by
  funext c
  rw [aes_source_expanded_keys _ _ _ (aes_round_key_index_bound size round c),
    aes_source_word_decode_assignment]
  rfl

end CryptoQUBO
