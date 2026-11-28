module
public import CryptoQUBO.HashMixedRadixAllocated
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 0
set_option Elab.async false
namespace CryptoQUBO

/-- Evaluation of a zero binary word, including width zero. -/
theorem hash_binary_value_false (k : Nat) : binaryValue k (fun _ => false)=0 := by
  induction k with
  | zero => rfl
  | succ k ih => simp only [binaryValue,natBit,Bool.false_eq_true,↓reduceIte,ih,Nat.mul_zero,Nat.zero_add]

theorem hash_binary_value_one (k : Nat) (b : Fin k) :
    binaryValue k (coefficientOneAssignment b)=2^b.val := by
  induction k with
  | zero => exact Fin.elim0 b
  | succ k ih =>
    refine Fin.cases ?_ (fun b => ?_) b
    · have ht : (fun i : Fin k => coefficientOneAssignment (0 : Fin (k+1)) i.succ)=(fun _ => false) := by
        funext i; simp [coefficientOneAssignment,Fin.ext_iff]
      change natBit (coefficientOneAssignment (0 : Fin (k+1)) 0)+2*binaryValue k (fun i => coefficientOneAssignment (0 : Fin (k+1)) i.succ)=_
      rw [ht,hash_binary_value_false]
      rfl
    · have ht : (fun i : Fin k => coefficientOneAssignment b.succ i.succ)=coefficientOneAssignment b := by
        funext i; simp [coefficientOneAssignment]
      change natBit (coefficientOneAssignment b.succ 0)+2*binaryValue k (fun i => coefficientOneAssignment b.succ i.succ)=_
      rw [ht,ih]
      simp [coefficientOneAssignment,natBit,Nat.pow_succ,Nat.mul_comm,Fin.ext_iff]

theorem hash_column_sum_zero (m : Nat) : hashAdditionColumnSum m (fun _ => 0)=0 := by
  induction m with
  | zero => rfl
  | succ m ih => simp only [hashAdditionColumnSum,ih,Nat.zero_add]

/-- With no active carry or primary bit, only the initial carry can contribute. -/
theorem hash_zero_carry_energy (n : Nat) (q : Fin n → Nat) (cin : Nat) :
    hashMixedCarryEnergy n q (fun _ => 0) (fun _ => 0) cin (fun _ => 0)=
      if n=0 then 0 else (cin : Int)^2 := by
  induction n generalizing cin with
  | zero => rfl
  | succ n ih =>
    change (((0+cin : Nat) : Int)-((0+q 0*0 : Nat) : Int))^2+
      hashMixedCarryEnergy n (fun i => q i.succ) (fun _ => 0) (fun _ => 0) 0 (fun _ => 0)=_
    rw [ih]
    by_cases hn : n=0 <;> simp [hn]

/-- A single carry participates in its own outgoing row and, if present,
the immediately following incoming row. -/
theorem hash_one_carry_energy (n : Nat) (q : Fin n → Nat) (t : Fin n) (v : Nat) :
    hashMixedCarryEnergy n q (fun _ => 0) (fun _ => 0) 0
      (fun i => if i=t then v else 0)=
      ((q t*v : Nat) : Int)^2+(if t.val+1<n then (v : Int)^2 else 0) := by
  induction n with
  | zero => exact Fin.elim0 t
  | succ n ih =>
    refine Fin.cases ?_ (fun t => ?_) t
    · have ht : (fun i : Fin n => if i.succ=(0 : Fin (n+1)) then v else 0)=(fun _ => 0) := by
        funext i; simp [Fin.ext_iff]
      simp only [hashMixedCarryEnergy,↓reduceIte,Nat.zero_add,Fin.val_zero,Int.natCast_zero]
      rw [ht,hash_zero_carry_energy]
      simp only [Int.zero_sub,show ∀ x : Int, (-x)^2=x^2 from fun x => by simp only [Int.pow_succ,Int.pow_zero,Int.one_mul,Int.neg_mul_neg]]
      by_cases hn : n=0
      · simp [hn]
      · have hp : 0<n := by omega
        simp [hn,hp]
    · have ht : (fun i : Fin n => if i.succ=t.succ then v else 0)=(fun i => if i=t then v else 0) := by
        funext i; simp
      have h0 : (0 : Fin (n+1))≠t.succ := by simp [Fin.ext_iff]
      simp only [hashMixedCarryEnergy,h0,↓reduceIte,Nat.zero_add,Nat.mul_zero,Int.natCast_zero,Int.sub_self,Int.zero_pow (by decide : 2≠0),Int.zero_add]
      rw [ht,ih]
      have hh : t.val+1<n ↔ t.succ.val+1<n+1 := by simp only [Fin.val_succ]; omega
      simp only [hh]

/-- Physical carry packing isolates this one active bit from every primary
wire, without any restriction on sharing among primary operand maps. -/
theorem hash_allocated_one_carry_values (n k : Nat) (t : Fin n) (b : Fin k) :
    ∀ i, binaryValue k (fun d => coefficientOneAssignment (additionPairIndex t b)
      (additionPairIndex i d))=if i=t then 2^b.val else 0 := by
  intro i
  by_cases hi : i=t
  · subst i
    have he : (fun d : Fin k => coefficientOneAssignment (additionPairIndex t b) (additionPairIndex t d))=coefficientOneAssignment b := by
      funext d
      have hh : additionPairIndex t d=additionPairIndex t b ↔ d=b :=
        ⟨fun h => (addition_pair_index_injective _ _ _ _ h).2,fun h => by subst d; rfl⟩
      simp only [coefficientOneAssignment,hh]
    rw [he,hash_binary_value_one]; simp
  · have he : (fun d : Fin k => coefficientOneAssignment (additionPairIndex t b) (additionPairIndex i d))=(fun _ => false) := by
      funext d
      have hh : additionPairIndex i d≠additionPairIndex t b := fun h => hi (addition_pair_index_injective _ _ _ _ h).1
      simp [coefficientOneAssignment,hh]
    rw [he,hash_binary_value_false]; simp [hi]

/-- Zero offset of the actual allocated modular-addition generator. -/
theorem hash_allocated_constant_zero {P : Nat} (m n k : Nat) (w : Fin n → Nat)
    (a : Fin m → (i : Fin n) → Fin (w i) → Fin P)
    (out : (i : Fin n) → Fin (w i) → Fin P) :
    (hashMixedAllocatedQubo m n k w a out).constant=0 := by
  have he : joinAssignment (fun _ : Fin P => false) (fun _ : Fin (n*k) => false)=coefficientZeroAssignment (P+n*k) := by
    funext i
    refine Fin.addCases ?_ ?_ i
    · intro j; change joinAssignment _ _ (inputIndex P (n*k) j)=_; rw [joinAssignment_input]; rfl
    · intro j; change joinAssignment _ _ (auxIndex P (n*k) j)=_; rw [joinAssignment_aux]; rfl
  have h := hash_mixed_allocated_qubo_eval m n k w a out (fun _ => false) (fun _ => false)
  rw [he,quadratic_coefficient_zero_eval] at h
  simp only [hash_binary_value_false,hash_column_sum_zero] at h
  rw [hash_zero_carry_energy] at h
  by_cases hn : n=0 <;> simpa [hn] using h

/-- Exact carry diagonal, with the true possibly short block width. It is
independent of operand count and arbitrary primary aliases. -/
theorem hash_allocated_carry_diagonal {P : Nat} (m n k : Nat) (w : Fin n → Nat)
    (a : Fin m → (i : Fin n) → Fin (w i) → Fin P)
    (out : (i : Fin n) → Fin (w i) → Fin P) (t : Fin n) (b : Fin k) :
    (hashMixedAllocatedQubo m n k w a out).linear (auxIndex P (n*k) (additionPairIndex t b))=
      (((2^(w t)*2^b.val : Nat) : Int)^2)+
      (if t.val+1<n then ((2^b.val : Nat) : Int)^2 else 0) := by
  have he : joinAssignment (fun _ : Fin P => false) (coefficientOneAssignment (additionPairIndex t b))=
      coefficientOneAssignment (auxIndex P (n*k) (additionPairIndex t b)) := by
    funext i; refine Fin.addCases ?_ ?_ i
    · intro j
      change joinAssignment _ _ (inputIndex P (n*k) j)=_
      rw [joinAssignment_input]
      have hn : inputIndex P (n*k) j≠auxIndex P (n*k) (additionPairIndex t b) := by
        intro h; have hv := congrArg Fin.val h; change j.val=P+(additionPairIndex t b).val at hv; have hj:=j.isLt; omega
      change false=decide (inputIndex P (n*k) j=auxIndex P (n*k) (additionPairIndex t b))
      simp [hn]
    · intro j
      change joinAssignment _ _ (auxIndex P (n*k) j)=_
      rw [joinAssignment_aux]
      have hh : auxIndex P (n*k) j=auxIndex P (n*k) (additionPairIndex t b) ↔ j=additionPairIndex t b := by
        constructor
        · intro h; exact Fin.ext (by have hv:=congrArg Fin.val h; change P+j.val=P+(additionPairIndex t b).val at hv; omega)
        · intro h; subst j; rfl
      change decide (j=additionPairIndex t b)=decide (auxIndex P (n*k) j=auxIndex P (n*k) (additionPairIndex t b))
      simp only [hh]
  have h := hash_mixed_allocated_qubo_eval m n k w a out (fun _ => false) (coefficientOneAssignment (additionPairIndex t b))
  rw [he,quadratic_coefficient_one_eval,hash_allocated_constant_zero,Int.zero_add] at h
  simp only [hash_binary_value_false,hash_column_sum_zero,hash_allocated_one_carry_values] at h
  rw [hash_one_carry_energy] at h
  exact h

/-- Exact natural-number form makes the squared-radix growth explicit. -/
theorem hash_allocated_carry_diagonal_power {P : Nat} (m n k : Nat) (w : Fin n → Nat)
    (a : Fin m → (i : Fin n) → Fin (w i) → Fin P)
    (out : (i : Fin n) → Fin (w i) → Fin P) (t : Fin n) (b : Fin k) :
    (hashMixedAllocatedQubo m n k w a out).linear (auxIndex P (n*k) (additionPairIndex t b))=
      ((2^(2*w t+2*b.val)+(if t.val+1<n then 2^(2*b.val) else 0) : Nat) : Int) := by
  rw [hash_allocated_carry_diagonal]
  have h1 : (2^(w t)*2^b.val : Nat)^2=2^(2*w t+2*b.val) := by
    rw [←Nat.pow_add,←Nat.pow_mul]
    congr 1; omega
  have h2 : (2^b.val : Nat)^2=2^(2*b.val) := by
    rw [←Nat.pow_mul]
    congr 1; omega
  rw [←Int.natCast_pow,←Int.natCast_pow,h1,h2]
  by_cases h : t.val+1<n <;> simp [h]

/-- The actual two-carry-bit generator used for four-input addition has
an outgoing high-carry diagonal 2^(2B+2), plus4 for an internal carry. -/
theorem hash_four_input_high_carry_diagonal {P : Nat} (n : Nat) (w : Fin n → Nat)
    (a : Fin 4 → (i : Fin n) → Fin (w i) → Fin P)
    (out : (i : Fin n) → Fin (w i) → Fin P) (t : Fin n) :
    (hashMixedAllocatedQubo 4 n 2 w a out).linear (auxIndex P (n*2) (additionPairIndex t 1))=
      ((2^(2*w t+2)+(if t.val+1<n then 4 else 0) : Nat) : Int) := by
  exact hash_allocated_carry_diagonal_power 4 n 2 w a out t 1

/-- SHA's three carry bits place 2^(2B+4) on the high carry diagonal,
plus16 when that same carry enters the next row. -/
theorem hash_sha_high_carry_diagonal {P : Nat} (m n : Nat) (w : Fin n → Nat)
    (a : Fin m → (i : Fin n) → Fin (w i) → Fin P)
    (out : (i : Fin n) → Fin (w i) → Fin P) (t : Fin n) :
    (hashMixedAllocatedQubo m n 3 w a out).linear (auxIndex P (n*3) (additionPairIndex t 2))=
      ((2^(2*w t+4)+(if t.val+1<n then 16 else 0) : Nat) : Int) := by
  exact hash_allocated_carry_diagonal_power m n 3 w a out t 2

end CryptoQUBO
