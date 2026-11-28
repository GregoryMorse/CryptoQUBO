module
public import CryptoQUBO.HashMixedRadixWordSum
public import Mathlib.Basic.ExistsUnique
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- Division constructs every bounded mixed-radix numeral, including radix one. -/
theorem hash_mixed_value_covers (n : Nat) (q : Fin n → Nat)
    (hq : ∀ i, 0 < q i) (v : Nat) (hv : v < hashMixedModulus n q) :
    ∃ a : (i : Fin n) → Fin (q i), hashMixedValue n q (fun i => a i) = v := by
  induction n generalizing v with
  | zero =>
    have hz : v = 0 := by
      have hv1 : v < 1 := hv
      omega
    exact ⟨fun i => Fin.elim0 i, by simpa only [hashMixedValue] using hz.symm⟩
  | succ n ih =>
    have hquot : v / q 0 < hashMixedModulus n (fun i => q i.succ) := by
      apply (Nat.div_lt_iff_lt_mul (hq 0)).mpr
      simpa only [hashMixedModulus, Nat.mul_comm] using hv
    obtain ⟨tail, ht⟩ := ih (fun i => q i.succ) (fun i => hq i.succ) (v / q 0) hquot
    refine ⟨Fin.cases ⟨v % q 0, Nat.mod_lt _ (hq 0)⟩ tail, ?_⟩
    change v % q 0 + q 0 * hashMixedValue n (fun i => q i.succ) (fun i => tail i) = v
    rw [ht]
    exact Nat.mod_add_div v (q 0)

/-- All finite words have simultaneous Boolean block witnesses, without padding. -/
theorem hash_block_word_surjective (n : Nat) (w : Fin n → Nat)
    (word : BitVec (hashTotalWidth n w)) :
    ∃ bits : (i : Fin n) → Assignment (w i), hashBlockWord n w bits = word := by
  classical
  have hv : word.toNat < hashMixedModulus n (fun i => 2^(w i)) := by
    rw [hash_mixed_power_modulus]
    exact word.isLt
  obtain ⟨digits, hd⟩ := hash_mixed_value_covers n (fun i => 2^(w i))
    (fun i => Nat.two_pow_pos _) word.toNat hv
  have exists_bits : ∀ i, ∃ bits : Assignment (w i), binaryValue (w i) bits = (digits i).val :=
    fun i => binaryValue_covers (w i) (digits i).val (digits i).isLt
  let bits : (i : Fin n) → Assignment (w i) := fun i => Classical.choose (exists_bits i)
  have hb : (fun i => binaryValue (w i) (bits i)) = (fun i => (digits i).val) := by
    funext i
    exact Classical.choose_spec (exists_bits i)
  refine ⟨bits, BitVec.eq_of_toNat_eq ?_⟩
  rw [hash_block_word_toNat, hb]
  exact hd

/-- A represented word determines every block bit, including zero-width blocks. -/
theorem hash_block_word_injective (n : Nat) (w : Fin n → Nat)
    (a b : (i : Fin n) → Assignment (w i))
    (h : hashBlockWord n w a = hashBlockWord n w b) : a = b := by
  have hn := congrArg BitVec.toNat h
  simp only [hash_block_word_toNat] at hn
  let da : (i : Fin n) → Fin (2^(w i)) := fun i => ⟨binaryValue (w i) (a i), binaryValue_bound _ _⟩
  let db : (i : Fin n) → Fin (2^(w i)) := fun i => ⟨binaryValue (w i) (b i), binaryValue_bound _ _⟩
  have hd := hash_mixed_value_injective n (fun i => 2^(w i)) (fun i => Nat.two_pow_pos _) da db hn
  funext i
  exact binaryValue_injective (w i) (a i) (b i) (congrArg Fin.val (congrFun hd i))

theorem hash_block_word_unique (n : Nat) (w : Fin n → Nat)
    (word : BitVec (hashTotalWidth n w)) :
    ∃! bits : (i : Fin n) → Assignment (w i), hashBlockWord n w bits = word := by
  obtain ⟨bits, hb⟩ := hash_block_word_surjective n w word
  exact ⟨bits, hb, fun other ho => hash_block_word_injective n w other bits (ho.trans hb.symm)⟩

/-- The selected MD5a representation covers every 32-bit value exactly once. -/
theorem md5_b6_word_blocks (word : Md5Word) :
    ∃! bits : (i : Fin 6) → Assignment (md5B6BlockWidth i),
      hashBlockWord 6 md5B6BlockWidth bits = word :=
  hash_block_word_unique 6 md5B6BlockWidth word

/-- The selected MD5b representation covers the same independent word domain. -/
theorem md5_b1_word_blocks (word : Md5Word) :
    ∃! bits : (i : Fin 32) → Assignment 1,
      hashBlockWord 32 (fun _ => 1) bits = word :=
  hash_block_word_unique 32 (fun _ => 1) word

end CryptoQUBO
