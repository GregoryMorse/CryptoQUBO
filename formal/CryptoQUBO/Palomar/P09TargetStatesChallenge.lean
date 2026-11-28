module
public import Std
public import Init.Data.BitVec.Lemmas

@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-! Decode the exact fixed-width digest targets in register order. Each
register state supplies its own packed bit assignment. -/

abbrev Assignment (n : Nat) := Fin n → Bool

abbrev Md5Word := BitVec 32

structure Md5Registers where
  a : Md5Word
  b : Md5Word
  c : Md5Word
  d : Md5Word
  deriving DecidableEq

abbrev ShaWord := BitVec 32

structure Sha1Registers where
  a : ShaWord
  b : ShaWord
  c : ShaWord
  d : ShaWord
  e : ShaWord

structure Sha256Registers where
  a : ShaWord
  b : ShaWord
  c : ShaWord
  d : ShaWord
  e : ShaWord
  f : ShaWord
  g : ShaWord
  h : ShaWord

def natBit (b : Bool) : Nat := if b then 1 else 0

def binaryValue : (width : Nat) → Assignment width → Nat
  | 0, _ => 0
  | width + 1, x => natBit (x 0) + 2 * binaryValue width (fun i => x i.succ)

theorem binaryValue_covers (width value : Nat) (hv : value < 2 ^ width) :
    ∃ x : Assignment width, binaryValue width x = value := by
  induction width generalizing value with
  | zero =>
    have h : value = 0 := by simpa using hv
    exact ⟨Fin.elim0, by simp [binaryValue, h]⟩
  | succ width ih =>
    have hq : value / 2 < 2 ^ width := by
      simp only [Nat.pow_succ] at hv
      omega
    obtain ⟨tail, ht⟩ := ih (value / 2) hq
    by_cases hr : value % 2 = 0
    · refine ⟨Fin.cases false tail, ?_⟩
      simp [binaryValue, natBit, ht]
      omega
    · refine ⟨Fin.cases true tail, ?_⟩
      simp [binaryValue, natBit, ht]
      omega

def coveringSourceBits (m j : Nat) : Assignment m := fun i => Nat.testBit j i.val

theorem covering_source_bits_binary_value (m : Nat) (s : Assignment m) :
    coveringSourceBits m (binaryValue m s) = s := by
  induction m with
  | zero => funext i; exact Fin.elim0 i
  | succ m ih =>
    funext i
    refine Fin.cases ?_ (fun k => ?_) i
    · change Nat.testBit (natBit (s 0)+2*binaryValue m (fun j => s j.succ)) 0 = s 0
      cases s 0 <;> simp [Nat.testBit_zero,natBit]
    · change Nat.testBit (natBit (s 0)+2*binaryValue m (fun j => s j.succ)) (k.val+1) =
        s k.succ
      rw [Nat.testBit_add_one]
      have hquot : (natBit (s 0)+2*binaryValue m (fun j => s j.succ))/2 =
          binaryValue m (fun j => s j.succ) := by
        cases s 0 <;> simp [natBit] <;> omega
      rw [hquot]
      exact congrFun (ih (fun j => s j.succ)) k

theorem covering_binary_value_source_bits (m j : Nat) (hj : j < 2^m) :
    binaryValue m (coveringSourceBits m j) = j := by
  obtain ⟨s,hs⟩ := binaryValue_covers m j hj
  rw [← hs,covering_source_bits_binary_value]

def hashFlatWord (W : Nat) (bits : Assignment W) : BitVec W :=
  BitVec.ofNat W (binaryValue W bits)

def hashWordBits (W : Nat) (word : BitVec W) : Assignment W :=
  fun i => word.getLsbD i.val

theorem hash_word_bits_value (W : Nat) (word : BitVec W) :
    binaryValue W (hashWordBits W word) = word.toNat :=
  covering_binary_value_source_bits W word.toNat word.isLt

theorem hash_word_bits_flat_word (W : Nat) (word : BitVec W) :
    hashFlatWord W (hashWordBits W word) = word := by
  apply BitVec.eq_of_toNat_eq
  rw [hashFlatWord, BitVec.toNat_ofNat, hash_word_bits_value, Nat.mod_eq_of_lt word.isLt]

def inputIndex (arity aux : Nat) (i : Fin arity) : Fin (arity + aux) :=
  ⟨i.val, by omega⟩

def auxIndex (arity aux : Nat) (i : Fin aux) : Fin (arity + aux) :=
  ⟨arity + i.val, by omega⟩

def joinAssignment {arity aux : Nat} (x : Assignment arity) (s : Assignment aux) :
    Assignment (arity + aux) := fun i =>
  if h : i.val < arity then x ⟨i.val, h⟩ else
    s ⟨i.val - arity, by have hi := i.isLt; omega⟩

theorem joinAssignment_input {arity aux : Nat} (x : Assignment arity) (s : Assignment aux)
    (i : Fin arity) : joinAssignment x s (inputIndex arity aux i) = x i := by
  simp [joinAssignment, inputIndex, i.isLt]

theorem joinAssignment_aux {arity aux : Nat} (x : Assignment arity) (s : Assignment aux)
    (i : Fin aux) : joinAssignment x s (auxIndex arity aux i) = s i := by
  have h : ¬ arity + i.val < arity := by omega
  simp [joinAssignment, auxIndex, h]

def quboBlockAuxIndex {m a : Nat} (block : Fin m) (i : Fin a) : Fin (a*m) :=
  ⟨a*block.val+i.val,by
    have hi := i.isLt
    have hb := Nat.mul_le_mul_left a (show block.val+1≤m by have h := block.isLt; omega)
    simp only [Nat.mul_add,Nat.mul_one] at hb
    omega⟩

def quboBlockAuxSlice {m a : Nat} (s : Assignment (a*m)) (block : Fin m) : Assignment a :=
  fun i => s (quboBlockAuxIndex block i)

def quboBlockAuxPack {m a : Nat} (s : Fin m → Assignment a) : Assignment (a*m) :=
  fun j => if ha : 0<a then
    s ⟨j.val/a,by
      apply (Nat.div_lt_iff_lt_mul ha).mpr
      simpa only [Nat.mul_comm] using j.isLt⟩
      ⟨j.val%a,Nat.mod_lt _ ha⟩
  else false

theorem qubo_block_aux_slice_pack {m a : Nat} (s : Fin m → Assignment a)
    (block : Fin m) :
    quboBlockAuxSlice (quboBlockAuxPack s) block=s block := by
  funext i
  have ha : 0<a := by have hi := i.isLt; omega
  have hd : (quboBlockAuxIndex block i).val/a=block.val := by
    change (a*block.val+i.val)/a=block.val
    rw [Nat.add_comm,Nat.add_mul_div_left _ _ ha,Nat.div_eq_of_lt i.isLt,Nat.zero_add]
  have hm : (quboBlockAuxIndex block i).val%a=i.val := by
    change (a*block.val+i.val)%a=i.val
    rw [Nat.mul_add_mod_self_left,Nat.mod_eq_of_lt i.isLt]
  simp only [quboBlockAuxSlice,quboBlockAuxPack,dite_eq_left ha]
  congr 1 <;> apply Fin.ext
  · exact hd
  · exact hm

def md5RunRegisters {P : Nat} (x : Assignment P) (a b c d : Fin 32 → Fin P) : Md5Registers :=
  ⟨hashFlatWord 32 (fun i => x (a i)), hashFlatWord 32 (fun i => x (b i)),
   hashFlatWord 32 (fun i => x (c i)), hashFlatWord 32 (fun i => x (d i))⟩

def md5FourWordIndex : Fin 4 → Fin 32 → Fin 128 :=
  Fin.cases (inputIndex 32 96)
    (Fin.cases (fun i => auxIndex 32 96 (inputIndex 32 64 i))
      (Fin.cases (fun i => auxIndex 32 96 (auxIndex 32 64 (inputIndex 32 32 i)))
        (fun _ i => auxIndex 32 96 (auxIndex 32 64 (auxIndex 32 32 i)))))

def md5FourWordBits (words : Fin 4 → Md5Word) : Assignment 128 :=
  joinAssignment (hashWordBits 32 (words 0))
    (joinAssignment (hashWordBits 32 (words 1))
      (joinAssignment (hashWordBits 32 (words 2)) (hashWordBits 32 (words 3))))

theorem md5_four_word_bits_word (words : Fin 4 → Md5Word) (j : Fin 4) :
    hashFlatWord 32 (fun i => md5FourWordBits words (md5FourWordIndex j i)) = words j := by
  have hj : j = 0 ∨ j = 1 ∨ j = 2 ∨ j = 3 := by omega
  rcases hj with rfl | rfl | rfl | rfl
  · have hi : md5FourWordIndex (0 : Fin 4) = inputIndex 32 96 := rfl
    simp only [hi, md5FourWordBits, joinAssignment_input, hash_word_bits_flat_word]
  · have hi : md5FourWordIndex (1 : Fin 4) =
        fun i => auxIndex 32 96 (inputIndex 32 64 i) := rfl
    simp only [hi, md5FourWordBits, joinAssignment_aux, joinAssignment_input, hash_word_bits_flat_word]
  · have hi : md5FourWordIndex (2 : Fin 4) =
        fun i => auxIndex 32 96 (auxIndex 32 64 (inputIndex 32 32 i)) := rfl
    simp only [hi, md5FourWordBits, joinAssignment_aux, joinAssignment_input, hash_word_bits_flat_word]
  · have hi : md5FourWordIndex (3 : Fin 4) =
        fun i => auxIndex 32 96 (auxIndex 32 64 (auxIndex 32 32 i)) := rfl
    simp only [hi, md5FourWordBits, joinAssignment_aux, hash_word_bits_flat_word]

def sha1WireState {P : Nat} (x : Assignment P) (state : Fin 5 → Fin 32 → Fin P) : Sha1Registers :=
  ⟨hashFlatWord 32 (fun i => x (state 0 i)),hashFlatWord 32 (fun i => x (state 1 i)),
   hashFlatWord 32 (fun i => x (state 2 i)),hashFlatWord 32 (fun i => x (state 3 i)),
   hashFlatWord 32 (fun i => x (state 4 i))⟩

def sha256WireState {P : Nat} (x : Assignment P) (state : Fin 8 → Fin 32 → Fin P) : Sha256Registers :=
  ⟨hashFlatWord 32 (fun i => x (state 0 i)),hashFlatWord 32 (fun i => x (state 1 i)),
   hashFlatWord 32 (fun i => x (state 2 i)),hashFlatWord 32 (fun i => x (state 3 i)),
   hashFlatWord 32 (fun i => x (state 4 i)),hashFlatWord 32 (fun i => x (state 5 i)),
   hashFlatWord 32 (fun i => x (state 6 i)),hashFlatWord 32 (fun i => x (state 7 i))⟩

theorem sha_packed_word {m : Nat} (words : Fin m → ShaWord) (j : Fin m) :
    hashFlatWord 32 (fun i => quboBlockAuxPack (fun k => hashWordBits 32 (words k))
      (quboBlockAuxIndex j i)) = words j := by
  change hashFlatWord 32 (quboBlockAuxSlice (quboBlockAuxPack (fun k => hashWordBits 32 (words k))) j) = words j
  rw [qubo_block_aux_slice_pack,hash_word_bits_flat_word]

-- The canonical export shares this generated Fin nonzero proof with the target definition.
theorem md5SymbolicDigestConstraint._proof_1 : NeZero (3 + 1 : Nat) :=
  @Nat.instNeZeroSucc 3

def md5TargetState (target : Assignment 128) : Md5Registers :=
  md5RunRegisters target
    (md5FourWordIndex (@OfNat.ofNat (Fin 4) (nat_lit 0)
      (@Fin.instOfNat 4 md5SymbolicDigestConstraint._proof_1 (nat_lit 0))))
    (md5FourWordIndex (@OfNat.ofNat (Fin 4) (nat_lit 1)
      (@Fin.instOfNat 4 md5SymbolicDigestConstraint._proof_1 (nat_lit 1))))
    (md5FourWordIndex (@OfNat.ofNat (Fin 4) (nat_lit 2)
      (@Fin.instOfNat 4 md5SymbolicDigestConstraint._proof_1 (nat_lit 2))))
    (md5FourWordIndex (@OfNat.ofNat (Fin 4) (nat_lit 3)
      (@Fin.instOfNat 4 md5SymbolicDigestConstraint._proof_1 (nat_lit 3))))

def sha1TargetState (target : Assignment 160) : Sha1Registers :=
  sha1WireState target (fun j => quboBlockAuxIndex j)

def sha256TargetState (target : Assignment 256) : Sha256Registers :=
  sha256WireState target (fun j => quboBlockAuxIndex j)

theorem md5_target_state_surjective (state : Md5Registers) :
    ∃ target : Assignment 128, md5TargetState target = state := by
  let words (j : Fin 4) :=
    if j.val = 0 then state.a else if j.val = 1 then state.b
    else if j.val = 2 then state.c else state.d
  refine ⟨md5FourWordBits words, ?_⟩
  simp only [md5TargetState, md5RunRegisters, md5_four_word_bits_word]
  cases state
  rfl

theorem sha1_target_state_surjective (state : Sha1Registers) :
    ∃ target : Assignment 160, sha1TargetState target = state := by
  let words (j : Fin 5) :=
    if j.val = 0 then state.a else if j.val = 1 then state.b else if j.val = 2 then state.c
    else if j.val = 3 then state.d else state.e
  refine ⟨quboBlockAuxPack (fun j => hashWordBits 32 (words j)), ?_⟩
  simp only [sha1TargetState, sha1WireState, sha_packed_word]
  cases state
  rfl

theorem sha256_target_state_surjective (state : Sha256Registers) :
    ∃ target : Assignment 256, sha256TargetState target = state := by
  let words (j : Fin 8) :=
    if j.val = 0 then state.a else if j.val = 1 then state.b else if j.val = 2 then state.c
    else if j.val = 3 then state.d else if j.val = 4 then state.e else if j.val = 5 then state.f
    else if j.val = 6 then state.g else state.h
  refine ⟨quboBlockAuxPack (fun j => hashWordBits 32 (words j)), ?_⟩
  simp only [sha256TargetState, sha256WireState, sha_packed_word]
  cases state
  rfl

end CryptoQUBO
