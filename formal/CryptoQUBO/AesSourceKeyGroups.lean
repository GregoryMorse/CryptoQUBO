module
public import CryptoQUBO.AesSourceKeyExpansion
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def aesSourceKeyGroupCount : AesKeySize → Nat
  | .aes128 => 10
  | .aes192 => 8
  | .aes256 => 7

def aesSourceKeyGroupWidth (size : AesKeySize)
    (group : Fin (aesSourceKeyGroupCount size)) : Nat :=
  match size with
  | .aes128 => 4
  | .aes192 => if group.val=7 then 4 else 6
  | .aes256 => if group.val=6 then 4 else 8

abbrev AesSourceKeyGroupEntry (size : AesKeySize) :=
  Sigma (fun group : Fin (aesSourceKeyGroupCount size) =>
    Fin (aesSourceKeyGroupWidth size group))

def aesSourceKeyGroupIndex (size : AesKeySize) (entry : AesSourceKeyGroupEntry size) : Nat :=
  aesKeyWords size*(entry.1.val+1)+entry.2.val

theorem aes_source_key_group_index_bounds (size : AesKeySize) :
    ∀ entry : AesSourceKeyGroupEntry size,
      aesKeyWords size≤aesSourceKeyGroupIndex size entry ∧
        aesSourceKeyGroupIndex size entry<aesExpandedWordCount size := by
  intro entry
  cases entry with
  | mk group offset =>
    cases size <;> revert group offset <;> decide +kernel

theorem aes_source_key_group_index_mod (size : AesKeySize) :
    ∀ entry : AesSourceKeyGroupEntry size,
      aesSourceKeyGroupIndex size entry%aesKeyWords size=entry.2.val := by
  intro entry
  cases entry with
  | mk group offset =>
    cases size <;> revert group offset <;> decide +kernel

theorem aes_source_key_group_index_div (size : AesKeySize) :
    ∀ entry : AesSourceKeyGroupEntry size,
      aesSourceKeyGroupIndex size entry/aesKeyWords size=entry.1.val+1 := by
  intro entry
  cases entry with
  | mk group offset =>
    cases size <;> revert group offset <;> decide +kernel

theorem aes_source_key_group_parent_index (size : AesKeySize) :
    ∀ entry : AesSourceKeyGroupEntry size,
      aesSourceKeyGroupIndex size entry-aesKeyWords size=
        aesKeyWords size*entry.1.val+entry.2.val := by
  intro entry
  cases entry with
  | mk group offset =>
    cases size <;> revert group offset <;> decide +kernel

theorem aes_source_key_group_subword_condition (size : AesKeySize) :
    ∀ entry : AesSourceKeyGroupEntry size,
      (6<aesKeyWords size ∧ entry.2.val=4) ↔ (size=.aes256 ∧ entry.2.val=4) := by
  intro entry
  cases entry with
  | mk group offset =>
    cases size <;> revert group offset <;> decide +kernel

def aesSourceKeyGroupedTemp (size : AesKeySize) (entry : AesSourceKeyGroupEntry size)
    (previous : Assignment 32) : Assignment 32 :=
  if entry.2.val=0 then
    aesSourceWordXor (aesSourceRotSubWord previous)
      (aesSourceRoundConstantAt (entry.1.val+1))
  else if size=.aes256 ∧ entry.2.val=4 then aesSourceSubWord previous
  else previous

theorem aes_source_key_grouped_temp_matches (size : AesKeySize)
    (entry : AesSourceKeyGroupEntry size) (previous : Assignment 32) :
    aesSourceKeyGroupedTemp size entry previous=
      aesSourceKeyExpansionTemp size (aesSourceKeyGroupIndex size entry) previous := by
  unfold aesSourceKeyGroupedTemp aesSourceKeyExpansionTemp
  simp only [aes_source_key_group_index_mod,aes_source_key_group_index_div,
    aes_source_key_group_subword_condition]

def aesSourceKeyGroupedStep (size : AesKeySize) (entry : AesSourceKeyGroupEntry size)
    (words : Nat → Assignment 32) : Assignment 32 :=
  aesSourceWordXor (words (aesKeyWords size*entry.1.val+entry.2.val))
    (aesSourceKeyGroupedTemp size entry (words (aesSourceKeyGroupIndex size entry-1)))

theorem aes_source_key_grouped_step_matches (size : AesKeySize)
    (entry : AesSourceKeyGroupEntry size)
    (key : Fin (aesKeyWords size) → Assignment 32) (words : Nat → Assignment 32) :
    aesSourceKeyGroupedStep size entry words=
      aesSourceKeyExpansionStep size key words (aesSourceKeyGroupIndex size entry) := by
  have hn := (aes_source_key_group_index_bounds size entry).1
  simp only [aesSourceKeyExpansionStep,dite_eq_right (by omega :
    ¬aesSourceKeyGroupIndex size entry<aesKeyWords size),
    aes_source_key_group_parent_index,aesSourceKeyGroupedStep,
    aes_source_key_grouped_temp_matches]

def aesSourceKeyGroupedWrite (size : AesKeySize) (words : Nat → Assignment 32)
    (entry : AesSourceKeyGroupEntry size) : Nat → Assignment 32 :=
  fun j => if j=aesSourceKeyGroupIndex size entry then
    aesSourceKeyGroupedStep size entry words
  else words j

theorem aes_source_key_grouped_write_matches (size : AesKeySize)
    (key : AesOriginalKey size) (words : Nat → Assignment 32)
    (entry : AesSourceKeyGroupEntry size) :
    aesSourceKeyGroupedWrite size words entry=
      aesSourceKeyWrite size key words (aesSourceKeyGroupIndex size entry) := by
  funext j
  simp only [aesSourceKeyGroupedWrite,aesSourceKeyWrite,
    aes_source_key_grouped_step_matches size entry
      (fun k => aesSourceWordAssignment (key k)) words]

def aesSourceKeyGroupedProgram (size : AesKeySize) : List (AesSourceKeyGroupEntry size) :=
  (List.finRange (aesSourceKeyGroupCount size)).flatMap (fun group =>
    (List.finRange (aesSourceKeyGroupWidth size group)).map (fun offset => ⟨group,offset⟩))

theorem aes_source_key_grouped_program_indices (size : AesKeySize) :
    (aesSourceKeyGroupedProgram size).map (aesSourceKeyGroupIndex size)=
      List.range' (aesKeyWords size) (aesExpandedWordCount size-aesKeyWords size) := by
  cases size <;> decide +kernel

theorem aes_source_key_fold_range_iterate (size : AesKeySize) (key : AesOriginalKey size)
    (n : Nat) :
    (List.range' (aesKeyWords size) n).foldl (aesSourceKeyWrite size key)
      (aesSourceKeyInitial size key)=aesSourceKeyIterate size key n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [List.range'_1_concat,List.foldl_append,ih]
    rfl

def aesSourceKeyGroupedResult (size : AesKeySize) (key : AesOriginalKey size) :
    Nat → Assignment 32 :=
  (aesSourceKeyGroupedProgram size).foldl (aesSourceKeyGroupedWrite size)
    (aesSourceKeyInitial size key)

theorem aes_source_key_grouped_result_matches (size : AesKeySize)
    (key : AesOriginalKey size) :
    aesSourceKeyGroupedResult size key=aesSourceExpandedKeys size key := by
  have hf : aesSourceKeyGroupedWrite size=
      fun words entry => aesSourceKeyWrite size key words (aesSourceKeyGroupIndex size entry) := by
    funext words entry
    exact aes_source_key_grouped_write_matches size key words entry
  unfold aesSourceKeyGroupedResult
  rw [hf,←List.foldl_map,aes_source_key_grouped_program_indices,
    aes_source_key_fold_range_iterate]
  rfl

theorem aes_source_key_grouped_result (size : AesKeySize) (key : AesOriginalKey size)
    (i : Nat) (hi : i<aesExpandedWordCount size) :
    aesSourceKeyGroupedResult size key i=
      aesSourceWordAssignment (aesExpandedWord size key i) := by
  rw [aes_source_key_grouped_result_matches]
  exact aes_source_expanded_keys size key i hi

theorem aes_source_key_grouped_round_key (size : AesKeySize)
    (key : AesOriginalKey size) (round : Fin (aesRoundCount size+1)) :
    (fun c : Fin 4 => aesSourceWordDecode
      (aesSourceKeyGroupedResult size key (4*round.val+c.val)))=
        aesRoundKeyReference size key round.val := by
  rw [aes_source_key_grouped_result_matches]
  exact aes_source_expanded_keys_round_key size key round

end CryptoQUBO
