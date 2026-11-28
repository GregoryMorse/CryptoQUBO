module
public import CryptoQUBO.HashMixedRadixAllocated
public import CryptoQUBO.Md5SourceCore
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- Total number of physical bits;the last block can be partial. -/
def hashTotalWidth : (n : Nat) → (Fin n → Nat) → Nat
  | 0, _ => 0
  | n+1, w => w 0 + hashTotalWidth n (fun i => w i.succ)

theorem hash_mixed_power_modulus (n : Nat) (w : Fin n → Nat) :
    hashMixedModulus n (fun i => 2^(w i)) = 2^(hashTotalWidth n w) := by
  induction n with
  | zero => rfl
  | succ n ih => simp only [hashMixedModulus, hashTotalWidth, ih, Nat.pow_add]

theorem hash_mixed_value_zero (n : Nat) (q : Fin n → Nat) :
    hashMixedValue n q (fun _ => 0) = 0 := by
  induction n with
  | zero => rfl
  | succ n ih => simp only [hashMixedValue, ih, Nat.mul_zero, Nat.add_zero]

theorem hash_mixed_value_add (n : Nat) (q a b : Fin n → Nat) :
    hashMixedValue n q (fun i => a i + b i) =
      hashMixedValue n q a + hashMixedValue n q b := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [hashMixedValue, ih, Nat.mul_add]
    omega

/-- Interchanging finite operand summation and positional block weights. -/
theorem hash_mixed_value_column_sum (m n : Nat) (q : Fin n → Nat)
    (a : Fin m → Fin n → Nat) :
    hashMixedValue n q (fun i => hashAdditionColumnSum m (fun j => a j i)) =
      hashAdditionColumnSum m (fun j => hashMixedValue n q (a j)) := by
  induction m with
  | zero => exact hash_mixed_value_zero n q
  | succ m ih =>
    simp only [hashAdditionColumnSum, hash_mixed_value_add, ih]

/-- The ordinary finite word represented by low-block-first binary digits. -/
def hashBlockWord (n : Nat) (w : Fin n → Nat) (bits : (i : Fin n) → Assignment (w i)) :
    BitVec (hashTotalWidth n w) :=
  BitVec.ofNat (hashTotalWidth n w)
    (hashMixedValue n (fun i => 2^(w i)) (fun i => binaryValue (w i) (bits i)))

theorem hash_block_word_toNat (n : Nat) (w : Fin n → Nat)
    (bits : (i : Fin n) → Assignment (w i)) :
    (hashBlockWord n w bits).toNat =
      hashMixedValue n (fun i => 2^(w i)) (fun i => binaryValue (w i) (bits i)) := by
  rw [hashBlockWord, BitVec.toNat_ofNat, Nat.mod_eq_of_lt]
  rw [←hash_mixed_power_modulus]
  exact hash_mixed_value_bound n _ _ (fun i => binaryValue_bound _ _)

/-- Addition is Lean's independent BitVec addition,including its overflow. -/
def hashWordSum (W : Nat) : (m : Nat) → (Fin m → BitVec W) → BitVec W
  | 0, _ => 0
  | m+1, a => a 0 + hashWordSum W m (fun j => a j.succ)

theorem hash_word_sum_toNat (W m : Nat) (a : Fin m → BitVec W) :
    (hashWordSum W m a).toNat = hashAdditionColumnSum m (fun j => (a j).toNat) % 2^W := by
  induction m with
  | zero => simp [hashWordSum, hashAdditionColumnSum]
  | succ m ih =>
    simp only [hashWordSum, BitVec.toNat_add, ih, hashAdditionColumnSum, Nat.add_mod_mod]

theorem hash_word_sum_two (W : Nat) (a : Fin 2 → BitVec W) :
    hashWordSum W 2 a = a 0 + a 1 := by
  apply BitVec.eq_of_toNat_eq
  simp only [hash_word_sum_toNat, hashAdditionColumnSum, Nat.add_zero, BitVec.toNat_add]
  rfl

theorem hash_word_sum_four (W : Nat) (a : Fin 4 → BitVec W) :
    hashWordSum W 4 a = ((a 0 + a 1) + a 2) + a 3 := by
  apply BitVec.eq_of_toNat_eq
  simp only [hash_word_sum_toNat, hashAdditionColumnSum, Nat.add_zero, BitVec.toNat_add,
    Nat.mod_add_mod, Nat.add_assoc]
  rfl

/-- Actual QUBO zero witnesses exactly encode ordinary word addition. -/
theorem hash_mixed_allocated_word_sum_encodes {P : Nat} (m n k : Nat)
    (hm : 0 < m) (hk : m ≤ 2^k) (w : Fin n → Nat)
    (a : Fin m → (i : Fin n) → Fin (w i) → Fin P)
    (out : (i : Fin n) → Fin (w i) → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment (n*k)) =>
      (hashMixedAllocatedQubo m n k w a out).eval (joinAssignment x s))
      (fun x => hashWordSum (hashTotalWidth n w) m
          (fun j => hashBlockWord n w (fun i d => x (a j i d))) =
        hashBlockWord n w (fun i d => x (out i d))) := by
  have h := hash_mixed_allocated_addition_encodes m n k hm hk w a out
  refine ⟨h.nonnegative, ?_⟩
  intro x
  rw [h.zero_iff]
  constructor
  · intro hz
    apply BitVec.eq_of_toNat_eq
    simpa only [hash_word_sum_toNat, hash_block_word_toNat,
      hash_mixed_value_column_sum, hash_mixed_power_modulus] using hz
  · intro he
    have hz := congrArg BitVec.toNat he
    simpa only [hash_word_sum_toNat, hash_block_word_toNat,
      hash_mixed_value_column_sum, hash_mixed_power_modulus] using hz

/-- MD5a uses precisely 32 bits,not a padded 36-bit addition. -/
theorem md5_b6_allocated_word_sum_encodes {P : Nat} (m k : Nat)
    (hm : 0 < m) (hk : m ≤ 2^k)
    (a : Fin m → (i : Fin 6) → Fin (md5B6BlockWidth i) → Fin P)
    (out : (i : Fin 6) → Fin (md5B6BlockWidth i) → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment (6*k)) =>
      (hashMixedAllocatedQubo m 6 k md5B6BlockWidth a out).eval (joinAssignment x s))
      (fun x => hashWordSum 32 m (fun j => hashBlockWord 6 md5B6BlockWidth (fun i d => x (a j i d))) =
        (hashBlockWord 6 md5B6BlockWidth (fun i d => x (out i d)) : Md5Word)) :=
  hash_mixed_allocated_word_sum_encodes m 6 k hm hk md5B6BlockWidth a out

theorem md5_b1_allocated_word_sum_encodes {P : Nat} (m k : Nat)
    (hm : 0 < m) (hk : m ≤ 2^k)
    (a : Fin m → Fin 32 → Fin 1 → Fin P) (out : Fin 32 → Fin 1 → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment (32*k)) =>
      (hashMixedAllocatedQubo m 32 k (fun _ => 1) a out).eval (joinAssignment x s))
      (fun x => hashWordSum 32 m (fun j => hashBlockWord 32 (fun _ => 1) (fun i d => x (a j i d))) =
        (hashBlockWord 32 (fun _ => 1) (fun i d => x (out i d)) : Md5Word)) :=
  hash_mixed_allocated_word_sum_encodes m 32 k hm hk (fun _ => 1) a out

end CryptoQUBO
