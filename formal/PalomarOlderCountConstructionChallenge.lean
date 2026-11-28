module
public import Mathlib.Algebra.Order.Ring.Int
public import Mathlib.Data.Finset.Filter
public import Mathlib.Data.Finset.Range

/-! The cited signed count construction uses a little-endian binary register.
The square vanishes exactly at the assignment of the bounded binary count
sets. For the paper’s separate-clause allocation, the family variable count
sums the per-clause auxiliary widths and includes the primary variables. -/

@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

abbrev Assignment (n : Nat) := Fin n → Bool

def bit (b : Bool) : Int := if b then 1 else 0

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

theorem binaryValue_injective (width : Nat) (x y : Assignment width)
    (h : binaryValue width x = binaryValue width y) : x = y := by
  induction width with
  | zero => funext i; exact Fin.elim0 i
  | succ width ih =>
    have h0 : x 0 = y 0 := by
      cases hx : x 0 <;> cases hy : y 0 <;>
        simp [binaryValue, natBit, hx, hy] at h ⊢ <;> omega
    have ht : binaryValue width (fun i => x i.succ) =
        binaryValue width (fun i => y i.succ) := by
      simp only [binaryValue] at h
      rw [h0] at h
      omega
    have hs := ih (fun i => x i.succ) (fun i => y i.succ) ht
    funext i
    exact Fin.cases h0 (fun j => congrFun hs j) i

-- Preserve the population matcher from the canonical owner, independently of binaryValue.
set_option bootstrap.genMatcherCode false in
def population : (arity : Nat) → Assignment arity → Nat
  | 0, _ => 0
  | arity + 1, x => natBit (x 0) + population arity (fun i => x i.succ)

theorem population_bound (arity : Nat) (x : Assignment arity) : population arity x ≤ arity := by
  induction arity with
  | zero => simp [population]
  | succ arity ih =>
    have ht := ih (fun i => x i.succ)
    cases hb : x 0 <;> simp [population, natBit, hb] <;> omega

theorem natBit_cast (b : Bool) : (natBit b : Int) = bit b := by
  cases b <;> rfl

def sumFn (n : Nat) (f : Fin n → Int) : Int :=
  @List.sum Int Int.instAdd (Zero.ofOfNat0 : Zero Int) (List.ofFn f)

theorem sumFn_left_mul (n : Nat) (v : Int) (f : Fin n → Int) :
    sumFn n (fun i => v * f i) = v * sumFn n f := by
  induction n with
  | zero => simp [sumFn]
  | succ n ih =>
    simp only [sumFn,List.ofFn_succ,List.sum_cons]
    have ht := ih (fun i => f i.succ)
    unfold sumFn at ht
    rw [ht,Int.mul_add]

def weightedSum (m : Nat) (w : Fin m → Int) (s : Assignment m) : Int :=
  sumFn m (fun i => w i * bit (s i))

theorem weighted_sum_succ (m : Nat) (w : Fin (m+1) → Int) (s : Assignment (m+1)) :
    weightedSum (m+1) w s = w 0 * bit (s 0) +
      weightedSum m (fun i => w i.succ) (fun i => s i.succ) := by
  simp [weightedSum,sumFn,List.ofFn_succ]

def binaryWeights : (m : Nat) → Fin m → Int
  | 0 => Fin.elim0
  | m+1 => Fin.cases 1 (fun i => 2*binaryWeights m i)

theorem binary_weights_sum (m : Nat) (s : Assignment m) :
    weightedSum m (binaryWeights m) s = (binaryValue m s : Int) := by
  induction m with
  | zero => rfl
  | succ m ih =>
    rw [weighted_sum_succ]
    simp only [binaryWeights,Fin.cases_zero,Fin.cases_succ,Int.one_mul]
    have ht := ih (fun i => s i.succ)
    change bit (s 0) +
      sumFn m (fun i => 2*binaryWeights m i*bit (s i.succ)) =
      (binaryValue (m+1) s : Int)
    simp only [Int.mul_assoc]
    rw [sumFn_left_mul]
    change bit (s 0) + 2*weightedSum m (binaryWeights m) (fun i => s i.succ) = _
    rw [ht]
    simp [binaryValue, natBit_cast]

def clauseLiteralAssignment {n : Nat} (flags x : Assignment n) : Assignment n :=
  fun i => Bool.xor (x i) (flags i)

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
        cases h : s 0 with
        | false => simp [natBit]
        | true => simp [natBit]; omega
      rw [hquot]
      exact congrFun (ih (fun j => s j.succ)) k

theorem covering_binary_value_source_bits (m j : Nat) (hj : j < 2^m) :
    binaryValue m (coveringSourceBits m j) = j := by
  obtain ⟨s,hs⟩ := binaryValue_covers m j hj
  rw [← hs,covering_source_bits_binary_value]

def olderPriorBinaryCountSet (cap j : Nat) : Finset Nat :=
  (Finset.range (cap+1)).filter (fun c => Nat.testBit c j = true)

def olderPriorBinaryCountAssignment (cap h c : Nat) : Assignment h :=
  fun j => decide (c ∈ olderPriorBinaryCountSet cap j.val)

def olderPriorBinaryCountResidual {n h : Nat} (flags x : Assignment n)
    (s : Assignment h) : Int :=
  (population n (clauseLiteralAssignment flags x) : Int) -
    weightedSum h (binaryWeights h) s

theorem older_prior_binary_count_set_mem (cap j c : Nat) :
    c ∈ olderPriorBinaryCountSet cap j ↔ c ≤ cap ∧ Nat.testBit c j = true := by
  simp only [olderPriorBinaryCountSet,Finset.mem_filter,Finset.mem_range,Nat.lt_succ_iff]

theorem older_prior_binary_count_assignment_bits (cap h c : Nat) (hc : c ≤ cap) :
    olderPriorBinaryCountAssignment cap h c = coveringSourceBits h c := by
  funext j
  change decide (c ∈ olderPriorBinaryCountSet cap j.val) = Nat.testBit c j.val
  cases hb : Nat.testBit c j.val <;> simp [older_prior_binary_count_set_mem,hc,hb]

theorem older_prior_binary_count_exact (cap h c : Nat) (hc : c ≤ cap)
    (hcap : cap < 2^h) :
    binaryValue h (olderPriorBinaryCountAssignment cap h c) = c := by
  rw [older_prior_binary_count_assignment_bits cap h c hc]
  exact covering_binary_value_source_bits h c (by omega)

theorem older_prior_binary_count_unique (cap h c : Nat) (hc : c ≤ cap)
    (hcap : cap < 2^h) (s : Assignment h) :
    binaryValue h s = c ↔ s = olderPriorBinaryCountAssignment cap h c := by
  constructor
  · intro hs
    exact binaryValue_injective h s _
      (hs.trans (older_prior_binary_count_exact cap h c hc hcap).symm)
  · intro hs
    rw [hs]
    exact older_prior_binary_count_exact cap h c hc hcap

theorem older_prior_signed_binary_count_equation {n h : Nat}
    (flags x : Assignment n) (hn : n < 2^h) (s : Assignment h) :
    olderPriorBinaryCountResidual flags x s = 0 ↔
      s = olderPriorBinaryCountAssignment n h (population n (clauseLiteralAssignment flags x)) := by
  have hp := population_bound n (clauseLiteralAssignment flags x)
  have hz : olderPriorBinaryCountResidual flags x s = 0 ↔
      binaryValue h s = population n (clauseLiteralAssignment flags x) := by
    unfold olderPriorBinaryCountResidual
    rw [binary_weights_sum]
    omega
  exact hz.trans (older_prior_binary_count_unique n h _ hp hn s)

theorem older_prior_signed_binary_square_contract {n h : Nat}
    (flags x : Assignment n) (hn : n < 2^h) (s : Assignment h) :
    0 ≤ olderPriorBinaryCountResidual flags x s * olderPriorBinaryCountResidual flags x s ∧
    (olderPriorBinaryCountResidual flags x s * olderPriorBinaryCountResidual flags x s = 0 ↔
      s = olderPriorBinaryCountAssignment n h (population n (clauseLiteralAssignment flags x))) := by
  constructor
  · exact mul_self_nonneg _
  · rw [mul_eq_zero,or_self]
    exact older_prior_signed_binary_count_equation flags x hn s

structure IndexedClauseLiteral (n : Nat) where
  input : Fin n
  negated : Bool

abbrev indexedClauseAuxiliaryCount {n : Nat} (cs : List (IndexedClauseLiteral n)) : Nat :=
  (cs.length-1).log2

structure WeightedIndexedClause (n : Nat) where
  literals : List (IndexedClauseLiteral n)
  weight : Int

abbrev indexedFamilyAuxiliaryCount {n : Nat} (cs : List (WeightedIndexedClause n)) : Nat :=
  match cs with
  | [] => 0
  | c::cs => indexedClauseAuxiliaryCount c.literals + indexedFamilyAuxiliaryCount cs

theorem older_uniform_family_auxiliary_count {n : Nat}
    (cs : List (WeightedIndexedClause n)) (k : Nat)
    (hk : ∀ c∈cs,c.literals.length=k) :
    indexedFamilyAuxiliaryCount cs=cs.length*(k-1).log2 := by
  induction cs with
  | nil => simp [indexedFamilyAuxiliaryCount]
  | cons c cs ih =>
    have hc := hk c (by simp)
    have ht := ih (by intro d hd;exact hk d (by simp [hd]))
    simp only [indexedFamilyAuxiliaryCount,indexedClauseAuxiliaryCount,hc,ht,List.length_cons,Nat.succ_mul]
    omega

theorem older_uniform_family_variable_count {n : Nat}
    (cs : List (WeightedIndexedClause n)) (k : Nat)
    (hk : ∀ c∈cs,c.literals.length=k) :
    n+indexedFamilyAuxiliaryCount cs=n+cs.length*(k-1).log2 := by
  rw [older_uniform_family_auxiliary_count cs k hk]

end CryptoQUBO
