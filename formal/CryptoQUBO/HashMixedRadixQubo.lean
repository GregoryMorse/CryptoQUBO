module
public import CryptoQUBO.HashMixedRadixAddition
public import CryptoQUBO.QuboPopulation
public import CryptoQUBO.AffineSquareCoefficients
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- A literal concatenation of the binary affine words of the operands. -/
def hashOperandAffines {N w : Nat} : (m : Nat) → (Fin m → Fin w → Fin N) → Affine N
  | 0, _ => []
  | m+1, a => binaryAffine w (a 0) ++ hashOperandAffines m (fun j => a j.succ)

theorem hash_operand_affines_eval {N w : Nat} (m : Nat)
    (a : Fin m → Fin w → Fin N) (x : Assignment N) :
    affineEval (hashOperandAffines m a) x =
      (hashAdditionColumnSum m (fun j => binaryValue w (fun d => x (a j d))) : Int) := by
  induction m with
  | zero => rfl
  | succ m ih =>
    simp only [hashOperandAffines, affineEval_append, binaryAffine_correct,
      hashAdditionColumnSum, Int.natCast_add, ih]

/-- Actual affine residuals: no padded high digits in the last word block. -/
def hashMixedBinaryRows {N : Nat} (m k : Nat) :
    (n : Nat) → (w : Fin n → Nat) →
    (Fin m → (i : Fin n) → Fin (w i) → Fin N) →
    ((i : Fin n) → Fin (w i) → Fin N) →
    (Fin n → Fin k → Fin N) → Affine N → List (Affine N)
  | 0, _, _, _, _, _ => []
  | n+1, w, a, out, carry, cin =>
      (hashOperandAffines m (fun j => a j 0) ++
        affineScale (-1) (binaryAffine (w 0) (out 0)) ++ cin ++
        affineScale (-((2 : Int)^(w 0))) (binaryAffine k (carry 0))) ::
      hashMixedBinaryRows m k n (fun i => w i.succ) (fun j i => a j i.succ)
        (fun i => out i.succ) (fun i => carry i.succ) (binaryAffine k (carry 0))

/-- Concrete quadratic coefficients obtained by expanding all residual squares. -/
def hashMixedBinaryQubo {N : Nat} (m n k : Nat) (w : Fin n → Nat)
    (a : Fin m → (i : Fin n) → Fin (w i) → Fin N)
    (out : (i : Fin n) → Fin (w i) → Fin N) (carry : Fin n → Fin k → Fin N) :
    Quadratic N := compiledAffineSquares (hashMixedBinaryRows m k n w a out carry [])

theorem hash_mixed_binary_rows_eval {N : Nat} (m k n : Nat) (w : Fin n → Nat)
    (a : Fin m → (i : Fin n) → Fin (w i) → Fin N)
    (out : (i : Fin n) → Fin (w i) → Fin N) (carry : Fin n → Fin k → Fin N)
    (cin : Affine N) (v : Nat) (x : Assignment N) (hin : affineEval cin x = (v : Int)) :
    (compiledAffineSquares (hashMixedBinaryRows m k n w a out carry cin)).eval x =
      hashMixedCarryEnergy n (fun i => 2^(w i))
        (fun i => hashAdditionColumnSum m (fun j => binaryValue (w i) (fun d => x (a j i d))))
        (fun i => binaryValue (w i) (fun d => x (out i d))) v
        (fun i => binaryValue k (fun d => x (carry i d))) := by
  induction n generalizing v cin with
  | zero => simp [hashMixedBinaryRows, compiledAffineSquares, quadZero_eval, hashMixedCarryEnergy]
  | succ n ih =>
    simp only [hashMixedBinaryRows, compiledAffineSquares, quadAdd_eval,
      affineProductQubo_correct]
    rw [ih (fun i => w i.succ) (fun j i => a j i.succ) (fun i => out i.succ)
      (fun i => carry i.succ) (binaryAffine k (carry 0))
      (binaryValue k (fun d => x (carry 0 d))) (binaryAffine_correct _ _ _)]
    simp only [affineEval_append, affineScale_eval, hash_operand_affines_eval,
      binaryAffine_correct, hin, hashMixedCarryEnergy, Int.natCast_add, Int.natCast_mul, Int.natCast_pow]
    simp only [Int.neg_mul]
    have rearrange : ∀ A B V P : Int, A + -B + V + -P = (A+V)-(B+P) := by
      intros; omega
    rw [rearrange]
    simp only [Int.pow_succ, Int.pow_zero, Int.one_mul]
    rfl

theorem hash_mixed_binary_qubo_eval {N : Nat} (m n k : Nat) (w : Fin n → Nat)
    (a : Fin m → (i : Fin n) → Fin (w i) → Fin N)
    (out : (i : Fin n) → Fin (w i) → Fin N) (carry : Fin n → Fin k → Fin N)
    (x : Assignment N) :
    (hashMixedBinaryQubo m n k w a out carry).eval x =
      hashMixedCarryEnergy n (fun i => 2^(w i))
        (fun i => hashAdditionColumnSum m (fun j => binaryValue (w i) (fun d => x (a j i d))))
        (fun i => binaryValue (w i) (fun d => x (out i d))) 0
        (fun i => binaryValue k (fun d => x (carry i d))) :=
  hash_mixed_binary_rows_eval m k n w a out carry [] 0 x rfl

theorem hash_mixed_binary_qubo_nonnegative {N : Nat} (m n k : Nat) (w : Fin n → Nat)
    (a : Fin m → (i : Fin n) → Fin (w i) → Fin N)
    (out : (i : Fin n) → Fin (w i) → Fin N) (carry : Fin n → Fin k → Fin N)
    (x : Assignment N) : 0 ≤ (hashMixedBinaryQubo m n k w a out carry).eval x := by
  rw [hash_mixed_binary_qubo_eval]
  exact hash_mixed_carry_energy_nonnegative _ _ _ _ _ _

theorem hash_mixed_binary_qubo_zero_iff_rows {N : Nat} (m n k : Nat) (w : Fin n → Nat)
    (a : Fin m → (i : Fin n) → Fin (w i) → Fin N)
    (out : (i : Fin n) → Fin (w i) → Fin N) (carry : Fin n → Fin k → Fin N)
    (x : Assignment N) :
    (hashMixedBinaryQubo m n k w a out carry).eval x = 0 ↔
      hashMixedCarryRows n (fun i => 2^(w i))
        (fun i => hashAdditionColumnSum m (fun j => binaryValue (w i) (fun d => x (a j i d))))
        (fun i => binaryValue (w i) (fun d => x (out i d))) 0
        (fun i => binaryValue k (fun d => x (carry i d))) := by
  rw [hash_mixed_binary_qubo_eval]
  exact hash_mixed_carry_energy_zero_iff _ _ _ _ _ _

/-- Soundness uses the actual allocated quadratic polynomial, with any aliases. -/
theorem hash_mixed_binary_qubo_modular_sound {N : Nat} (m n k : Nat) (w : Fin n → Nat)
    (a : Fin m → (i : Fin n) → Fin (w i) → Fin N)
    (out : (i : Fin n) → Fin (w i) → Fin N) (carry : Fin n → Fin k → Fin N)
    (x : Assignment N) (hz : (hashMixedBinaryQubo m n k w a out carry).eval x = 0) :
    hashMixedValue n (fun i => 2^(w i))
      (fun i => hashAdditionColumnSum m (fun j => binaryValue (w i) (fun d => x (a j i d)))) %
      hashMixedModulus n (fun i => 2^(w i)) =
      hashMixedValue n (fun i => 2^(w i)) (fun i => binaryValue (w i) (fun d => x (out i d))) := by
  have ht := hash_mixed_carry_telescope n _ _ _ _ 0
    ((hash_mixed_binary_qubo_zero_iff_rows m n k w a out carry x).mp hz)
  simp only [Nat.add_zero] at ht
  rw [ht, Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt]
  exact hash_mixed_value_bound n _ _ (fun i => binaryValue_bound _ _)

/-- The true widths for MD5's B=6 split of a 32-bit word. -/
def md5B6BlockWidth (i : Fin 6) : Nat := if i.val < 5 then 6 else 2

theorem md5_b6_mixed_modulus : hashMixedModulus 6 (fun i => 2^(md5B6BlockWidth i)) = 2^32 := by
  decide

theorem md5_b1_mixed_modulus : hashMixedModulus 32 (fun _ => 2^1) = 2^32 := by
  decide

end CryptoQUBO
