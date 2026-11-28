module
public import CryptoQUBO.ManuscriptModularAdditionComplete
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- Low block first. The last block need not have the same width as the others. -/
def hashMixedModulus : (n : Nat) → (Fin n → Nat) → Nat
  | 0, _ => 1
  | n+1, q => q 0 * hashMixedModulus n (fun i => q i.succ)

def hashMixedValue : (n : Nat) → (Fin n → Nat) → (Fin n → Nat) → Nat
  | 0, _, _ => 0
  | n+1, q, a => a 0 + q 0 * hashMixedValue n (fun i => q i.succ) (fun i => a i.succ)

def hashMixedCarryRows : (n : Nat) → (Fin n → Nat) → (Fin n → Nat) →
    (Fin n → Nat) → Nat → (Fin n → Nat) → Prop
  | 0, _, _, _, _, _ => True
  | n+1, q, a, out, cin, carry =>
      a 0 + cin = out 0 + q 0 * carry 0 ∧
      hashMixedCarryRows n (fun i => q i.succ) (fun i => a i.succ)
        (fun i => out i.succ) (carry 0) (fun i => carry i.succ)

/-- The literal sum of squared block residuals, with the true final block base. -/
def hashMixedCarryEnergy : (n : Nat) → (Fin n → Nat) → (Fin n → Nat) →
    (Fin n → Nat) → Nat → (Fin n → Nat) → Int
  | 0, _, _, _, _, _ => 0
  | n+1, q, a, out, cin, carry =>
      (((a 0 + cin : Nat) : Int) - ((out 0 + q 0 * carry 0 : Nat) : Int))^2 +
      hashMixedCarryEnergy n (fun i => q i.succ) (fun i => a i.succ)
        (fun i => out i.succ) (carry 0) (fun i => carry i.succ)

theorem hash_mixed_modulus_positive (n : Nat) (q : Fin n → Nat) (hq : ∀ i, 0 < q i) :
    0 < hashMixedModulus n q := by
  induction n with
  | zero => simp [hashMixedModulus]
  | succ n ih => exact Nat.mul_pos (hq 0) (ih (fun i => q i.succ) (fun i => hq i.succ))

theorem hash_mixed_value_bound (n : Nat) (q a : Fin n → Nat)
    (ha : ∀ i, a i < q i) : hashMixedValue n q a < hashMixedModulus n q := by
  induction n with
  | zero => simp [hashMixedValue, hashMixedModulus]
  | succ n ih =>
    have ht := ih (fun i => q i.succ) (fun i => a i.succ) (fun i => ha i.succ)
    have hm := Nat.mul_le_mul_left (q 0) (show hashMixedValue n
      (fun i => q i.succ) (fun i => a i.succ)+1 ≤ hashMixedModulus n (fun i => q i.succ) by omega)
    simp only [Nat.mul_add, Nat.mul_one] at hm
    have hh := ha 0
    simp only [hashMixedValue, hashMixedModulus]
    omega

theorem hash_mixed_value_injective (n : Nat) (q : Fin n → Nat) (hq : ∀ i, 0 < q i)
    (a b : (i : Fin n) → Fin (q i))
    (h : hashMixedValue n q (fun i => a i) = hashMixedValue n q (fun i => b i)) : a = b := by
  induction n with
  | zero => funext i; exact Fin.elim0 i
  | succ n ih =>
    have hh := congrArg (fun v : Nat => v % q 0) h
    simp only [hashMixedValue, Nat.add_mul_mod_self_left] at hh
    rw [Nat.mod_eq_of_lt (a 0).isLt, Nat.mod_eq_of_lt (b 0).isLt] at hh
    have hhead : a 0 = b 0 := Fin.ext hh
    have hm : q 0 * hashMixedValue n (fun i => q i.succ) (fun i => a i.succ) =
        q 0 * hashMixedValue n (fun i => q i.succ) (fun i => b i.succ) := by
      simp only [hashMixedValue] at h
      omega
    have htail := ih (fun i => q i.succ) (fun i => hq i.succ)
      (fun i => a i.succ) (fun i => b i.succ) (Nat.mul_left_cancel (hq 0) hm)
    funext i
    exact Fin.cases hhead (fun j => congrFun htail j) i

theorem hash_mixed_carry_telescope (n : Nat) (q a out carry : Fin n → Nat) (cin : Nat)
    (h : hashMixedCarryRows n q a out cin carry) :
    hashMixedValue n q a + cin = hashMixedValue n q out +
      hashMixedModulus n q * manuscriptNatFinalCarry n cin carry := by
  induction n generalizing cin with
  | zero => simp [hashMixedValue, hashMixedModulus, manuscriptNatFinalCarry]
  | succ n ih =>
    obtain ⟨head, tail⟩ := h
    have ht := ih (fun i => q i.succ) (fun i => a i.succ) (fun i => out i.succ)
      (fun i => carry i.succ) (carry 0) tail
    have hm := congrArg (fun v : Nat => q 0 * v) ht
    simp only [Nat.mul_add] at hm
    simp only [hashMixedValue, hashMixedModulus, manuscriptNatFinalCarry, Nat.mul_assoc]
    omega

theorem hash_mixed_carry_energy_nonnegative (n : Nat) (q a out carry : Fin n → Nat) (cin : Nat) :
    0 ≤ hashMixedCarryEnergy n q a out cin carry := by
  induction n generalizing cin with
  | zero => simp [hashMixedCarryEnergy]
  | succ n ih =>
    have ht := ih (fun i => q i.succ) (fun i => a i.succ) (fun i => out i.succ)
      (fun i => carry i.succ) (carry 0)
    have hh := Int.sq_nonneg (((a 0+cin : Nat) : Int)-((out 0+q 0*carry 0 : Nat) : Int))
    simp only [hashMixedCarryEnergy]
    omega

theorem hash_mixed_carry_energy_zero_iff (n : Nat) (q a out carry : Fin n → Nat) (cin : Nat) :
    hashMixedCarryEnergy n q a out cin carry = 0 ↔ hashMixedCarryRows n q a out cin carry := by
  induction n generalizing cin with
  | zero => simp [hashMixedCarryEnergy, hashMixedCarryRows]
  | succ n ih =>
    have ht := hash_mixed_carry_energy_nonnegative n (fun i => q i.succ) (fun i => a i.succ)
      (fun i => out i.succ) (fun i => carry i.succ) (carry 0)
    let d : Int := ((a 0+cin : Nat) : Int)-((out 0+q 0*carry 0 : Nat) : Int)
    have hd := Int.sq_nonneg d
    have hz : d^2=0 ↔ a 0+cin=out 0+q 0*carry 0 := by
      have hs : d^2=0 ↔ d=0 := by
        simp only [Int.pow_succ, Int.pow_zero, Int.one_mul, Int.mul_eq_zero]
        omega
      rw [hs]
      dsimp [d]
      omega
    change d^2 + _ = 0 ↔ _ ∧ _
    rw [←ih, ←hz]
    omega

/-- A column sum of m bounded digits is at most m*(q-1), including m=0. -/
def hashAdditionColumnSum : (m : Nat) → (Fin m → Nat) → Nat
  | 0, _ => 0
  | m+1, a => a 0 + hashAdditionColumnSum m (fun i => a i.succ)

theorem hash_addition_column_sum_bound (m q : Nat) (a : Fin m → Nat) (ha : ∀ i, a i < q) :
    hashAdditionColumnSum m a ≤ m*(q-1) := by
  induction m with
  | zero => simp [hashAdditionColumnSum]
  | succ m ih =>
    have ht := ih (fun i => a i.succ) (fun i => ha i.succ)
    have hh := ha 0
    simp only [hashAdditionColumnSum, Nat.succ_mul]
    omega

/-- Construct all output digits and all simultaneous carries, rather than assuming a trace. -/
theorem hash_mixed_carry_witness (m n : Nat) (q a : Fin n → Nat)
    (hq : ∀ i, 0 < q i) (ha : ∀ i, a i ≤ m*(q i-1)) (cin : Nat) (hc : cin < m) :
    ∃ out : (i : Fin n) → Fin (q i), ∃ carry : Fin n → Nat,
      (∀ i, carry i < m) ∧ hashMixedCarryRows n q a (fun i => out i) cin carry := by
  induction n generalizing cin with
  | zero => exact ⟨(fun i => Fin.elim0 i), Fin.elim0, (by intro i; exact Fin.elim0 i), True.intro⟩
  | succ n ih =>
    let total := a 0+cin
    have hmul : m*(q 0-1)+m=m*q 0 := by
      have h := congrArg (fun v : Nat => m*v) (show q 0-1+1=q 0 by have h:=hq 0;omega)
      simpa only [Nat.mul_add, Nat.mul_one] using h
    have ht : total < m*q 0 := by have h:=ha 0;dsimp [total];omega
    have hdiv : total/q 0 < m := (Nat.div_lt_iff_lt_mul (hq 0)).mpr ht
    obtain ⟨tail, carries, hb, hr⟩ := ih (fun i => q i.succ) (fun i => a i.succ)
      (fun i => hq i.succ) (fun i => ha i.succ) (total/q 0) hdiv
    let out : (i : Fin (n+1)) → Fin (q i) := Fin.cases ⟨total%q 0, Nat.mod_lt _ (hq 0)⟩ tail
    let carry : Fin (n+1) → Nat := Fin.cases (total/q 0) carries
    refine ⟨out, carry, (fun i => Fin.cases hdiv (fun j => hb j) i), ?_, ?_⟩
    · change total = total%q 0+q 0*(total/q 0)
      exact (Nat.mod_add_div total (q 0)).symm
    · simpa only [out, carry, Fin.cases_zero, Fin.cases_succ] using hr

/-- Exact Boolean carry-domain theorem;four inputs need2 bits,five through seven need3. -/
theorem hash_mixed_addition_boolean_carries (m n k : Nat) (hm : 0 < m) (hk : m ≤ 2^k)
    (q : Fin n → Nat) (hq : ∀ i, 0 < q i)
    (a : Fin m → (i : Fin n) → Fin (q i)) (out : (i : Fin n) → Fin (q i)) :
    (∃ s : Fin n → Assignment k,
      hashMixedCarryEnergy n q (fun i => hashAdditionColumnSum m (fun j => a j i))
        (fun i => out i) 0 (fun i => binaryValue k (s i)) = 0) ↔
      hashMixedValue n q (fun i => hashAdditionColumnSum m (fun j => a j i)) %
        hashMixedModulus n q = hashMixedValue n q (fun i => out i) := by
  have ho := hash_mixed_value_bound n q (fun i => (out i).val) (fun i => (out i).isLt)
  constructor
  · rintro ⟨s, hs⟩
    have ht := hash_mixed_carry_telescope n q _ _ _ 0
      ((hash_mixed_carry_energy_zero_iff _ _ _ _ _ _).mp hs)
    simp only [Nat.add_zero] at ht
    rw [ht, Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt ho]
  · intro hmod
    obtain ⟨actual, carry, hb, hr⟩ := hash_mixed_carry_witness m n q
      (fun i => hashAdditionColumnSum m (fun j => (a j i).val)) hq
      (fun i => hash_addition_column_sum_bound m (q i) (fun j => (a j i).val) (fun j => (a j i).isLt)) 0 hm
    have ht := hash_mixed_carry_telescope n q _ _ carry 0 hr
    simp only [Nat.add_zero] at ht
    rw [ht, Nat.add_mul_mod_self_left,
      Nat.mod_eq_of_lt (hash_mixed_value_bound n q (fun i => (actual i).val) (fun i => (actual i).isLt))] at hmod
    have same := hash_mixed_value_injective n q hq actual out hmod
    classical
    have exists_bits : ∀ i, ∃ bits : Assignment k, binaryValue k bits = carry i :=
      fun i => binaryValue_covers k (carry i) (by have h:=hb i;omega)
    let bits : Fin n → Assignment k := fun i => Classical.choose (exists_bits i)
    have bits_eq : (fun i => binaryValue k (bits i)) = carry := by
      funext i;exact Classical.choose_spec (exists_bits i)
    refine ⟨bits, ?_⟩
    rw [bits_eq]
    apply (hash_mixed_carry_energy_zero_iff _ _ _ _ _ _).mpr
    simpa only [same] using hr

end CryptoQUBO
