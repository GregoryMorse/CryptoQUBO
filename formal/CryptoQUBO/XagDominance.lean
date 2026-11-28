module
public import CryptoQUBO.QuadraticCompiler
public import CryptoQUBO.Population
public import CryptoQUBO.Gates
public import CryptoQUBO.Registers
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def xagDominanceWeight (bound : Nat) : Int := (bound/2+1 : Nat)

theorem xag_dominance_weight_positive (bound : Nat) :
    0 < xagDominanceWeight bound := by
  unfold xagDominanceWeight
  omega

theorem xag_dominance_weight_strict_bound (bound : Nat) :
    (bound : Int) < 2*xagDominanceWeight bound := by
  unfold xagDominanceWeight
  omega

theorem xag_dominance_bad_slice_positive (bound : Nat) (atom out guard : Int)
    (hbound : -(bound : Int) ≤ atom) (hout : 0 ≤ out) (hguard : 2 ≤ guard) :
    0 < atom+out+xagDominanceWeight bound*guard := by
  have hw := xag_dominance_weight_positive bound
  have hs := xag_dominance_weight_strict_bound bound
  have hp := Int.mul_le_mul_of_nonneg_left hguard (Int.le_of_lt hw)
  have hm : 2*xagDominanceWeight bound ≤ xagDominanceWeight bound*guard := by
    simpa only [Int.mul_comm] using hp
  omega

theorem xag_dominance_nonnegative (bound : Nat) (atom out guard : Int)
    (hbound : -(bound : Int) ≤ atom) (hout : 0 ≤ out)
    (hguard : guard=0 ∨ 2 ≤ guard) (hgood : guard=0 → 0 ≤ atom) :
    0 ≤ atom+out+xagDominanceWeight bound*guard := by
  rcases hguard with hzero|hbad
  · have ha := hgood hzero
    rw [hzero,Int.mul_zero]
    omega
  · exact Int.le_of_lt (xag_dominance_bad_slice_positive bound atom out guard hbound hout hbad)

theorem xag_dominance_zero_iff (bound : Nat) (atom out guard : Int)
    (hbound : -(bound : Int) ≤ atom) (hout : 0 ≤ out)
    (hguard : guard=0 ∨ 2 ≤ guard) (hgood : guard=0 → 0 ≤ atom) :
    atom+out+xagDominanceWeight bound*guard=0 ↔
      guard=0 ∧ atom=0 ∧ out=0 := by
  rcases hguard with hzero|hbad
  · have ha := hgood hzero
    rw [hzero,Int.mul_zero]
    omega
  · have hp := xag_dominance_bad_slice_positive bound atom out guard hbound hout hbad
    omega

theorem xag_boolean_range_even (u : Int) :
    adjacentPenalty u 0 % 2 = 0 := by
  rw [adjacentPenalty,Int.sub_zero,Int.mul_emod]
  have hp : u%2=0 ∨ u%2=1 := by omega
  rcases hp with hzero|hone
  · simp [hzero]
  · have hs : (u-1)%2=0 := by omega
    simp [hs]

theorem xag_boolean_range_gap (u : Int) :
    adjacentPenalty u 0=0 ∨ 2 ≤ adjacentPenalty u 0 := by
  have hn := adjacentPenalty_nonnegative u 0
  have he := xag_boolean_range_even u
  omega

def xagRangeGuard (values : List Int) : Int :=
  (values.map (fun u => adjacentPenalty u 0)).sum

theorem xag_range_guard_gap (values : List Int) :
    xagRangeGuard values=0 ∨ 2 ≤ xagRangeGuard values := by
  induction values with
  | nil => exact Or.inl rfl
  | cons u us ih =>
    have hu := xag_boolean_range_gap u
    change adjacentPenalty u 0+xagRangeGuard us=0 ∨
      2 ≤ adjacentPenalty u 0+xagRangeGuard us
    omega

theorem xag_range_guard_nonnegative (values : List Int) :
    0 ≤ xagRangeGuard values := by
  have h := xag_range_guard_gap values
  omega

theorem xag_range_guard_zero_iff (values : List Int) :
    xagRangeGuard values=0 ↔ ∀ u ∈ values, u=0 ∨ u=1 := by
  induction values with
  | nil => simp [xagRangeGuard]
  | cons u us ih =>
    change (adjacentPenalty u 0+xagRangeGuard us=0) ↔ _
    rw [List.forall_mem_cons]
    have hu : adjacentPenalty u 0=0 ↔ u=0 ∨ u=1 := by
      simpa using adjacentPenalty_zero_iff u 0
    have hn := adjacentPenalty_nonnegative u 0
    have ht := xag_range_guard_nonnegative us
    constructor
    · intro h
      have hfirst : adjacentPenalty u 0=0 := by omega
      have hrest : xagRangeGuard us=0 := by omega
      exact ⟨hu.mp hfirst,ih.mp hrest⟩
    · rintro ⟨hfirst,hrest⟩
      rw [hu.mpr hfirst,ih.mpr hrest]
      rfl

def xagTermAbsoluteBound {n : Nat} : QTerm n → Nat
  | .constant c => c.natAbs
  | .linear c _ => c.natAbs
  | .product c _ _ => c.natAbs

theorem xag_integer_absolute_lower_bound (c : Int) :
    -(c.natAbs : Int) ≤ c := by
  have h := Int.le_natAbs (a := -c)
  simpa only [Int.natAbs_neg,Int.neg_neg] using Int.neg_le_neg h

theorem xag_term_absolute_lower_bound {n : Nat} (t : QTerm n) (x : Assignment n) :
    -(xagTermAbsoluteBound t : Int) ≤ termEval x t := by
  cases t with
  | constant c => exact xag_integer_absolute_lower_bound c
  | linear c i =>
    have h := xag_integer_absolute_lower_bound c
    cases hx : x i <;> simp [xagTermAbsoluteBound,termEval,bit,hx] <;> omega
  | product c i j =>
    have h := xag_integer_absolute_lower_bound c
    cases hx : x i <;> cases hy : x j <;>
      simp [xagTermAbsoluteBound,termEval,bit,hx,hy] <;> omega

def xagTermsAbsoluteBound {n : Nat} (ts : List (QTerm n)) : Nat :=
  (ts.map xagTermAbsoluteBound).sum

theorem xag_terms_absolute_lower_bound {n : Nat} (ts : List (QTerm n))
    (x : Assignment n) :
    -(xagTermsAbsoluteBound ts : Int) ≤ termsEval ts x := by
  induction ts with
  | nil => simp [xagTermsAbsoluteBound,termsEval]
  | cons t ts ih =>
    have ht := xag_term_absolute_lower_bound t x
    simp only [xagTermsAbsoluteBound,List.map_cons,List.sum_cons,termsEval,
      Int.natCast_add] at ih ⊢
    omega

theorem xag_compiled_atom_absolute_lower_bound {n : Nat} (ts : List (QTerm n))
    (x : Assignment n) :
    -(xagTermsAbsoluteBound ts : Int) ≤ (termsCompile ts).eval x := by
  rw [termsCompile_correct]
  exact xag_terms_absolute_lower_bound ts x

theorem xag_compiled_dominance_zero_iff {n : Nat} (ts : List (QTerm n))
    (x : Assignment n) (values : List Int) (out : Int)
    (hout : 0 ≤ out)
    (hgood : xagRangeGuard values=0 → 0 ≤ (termsCompile ts).eval x) :
    (termsCompile ts).eval x+out+
      xagDominanceWeight (xagTermsAbsoluteBound ts)*xagRangeGuard values=0 ↔
      (∀ u ∈ values, u=0 ∨ u=1) ∧ (termsCompile ts).eval x=0 ∧ out=0 := by
  rw [xag_dominance_zero_iff (xagTermsAbsoluteBound ts) _ out _]
  · rw [xag_range_guard_zero_iff]
  · exact xag_compiled_atom_absolute_lower_bound ts x
  · exact hout
  · exact xag_range_guard_gap values
  · exact hgood

theorem xag_compiled_dominance_nonnegative {n : Nat} (ts : List (QTerm n))
    (x : Assignment n) (values : List Int) (out : Int)
    (hout : 0 ≤ out)
    (hgood : xagRangeGuard values=0 → 0 ≤ (termsCompile ts).eval x) :
    0 ≤ (termsCompile ts).eval x+out+
      xagDominanceWeight (xagTermsAbsoluteBound ts)*xagRangeGuard values := by
  exact xag_dominance_nonnegative (xagTermsAbsoluteBound ts) _ out _
    (xag_compiled_atom_absolute_lower_bound ts x) hout (xag_range_guard_gap values) hgood

def xagIntegerBit (u : Int) : Bool := decide (u=1)

theorem xag_integer_bit_reconstruction (u : Int) (h : u=0 ∨ u=1) :
    bit (xagIntegerBit u) = u := by
  rcases h with h|h <;> rw [h] <;> decide

theorem xag_integer_bit_inverse (b : Bool) :
    xagIntegerBit (bit b) = b := by
  cases b <;> rfl

def xagIntegerAndPenalty (a b : Int) (output : Bool) : Int :=
  a*b-2*a*bit output-2*b*bit output+3*bit output

theorem xag_integer_and_penalty_correct (a b : Int) (output : Bool)
    (ha : a=0 ∨ a=1) (hb : b=0 ∨ b=1) :
    0 ≤ xagIntegerAndPenalty a b output ∧
      (xagIntegerAndPenalty a b output=0 ↔
        output=(xagIntegerBit a && xagIntegerBit b)) := by
  rcases ha with ha|ha <;> rcases hb with hb|hb <;>
    rw [ha,hb] <;> cases output <;> decide

def xagMaterializedValue (population quotient : Int) (constant : Bool) : Int :=
  if constant then 1-(population-2*quotient) else population-2*quotient

theorem xag_materialized_parity_correct (population quotient : Int) (constant : Bool)
    (h : adjacentPenalty (xagMaterializedValue population quotient constant) 0=0) :
    xagIntegerBit (xagMaterializedValue population quotient constant) =
      Bool.xor (decide (population%2=1)) constant := by
  have hv := (adjacentPenalty_zero_iff _ 0).mp h
  cases hc : constant <;>
    simp only [xagMaterializedValue,hc,Bool.false_eq_true,
      ↓reduceIte,Int.zero_add] at hv ⊢
  · rcases hv with hz|ho
    · have hp : population%2=0 := by omega
      simp [xagIntegerBit,hz,hp]
    · have hp : population%2=1 := by omega
      simp [xagIntegerBit,ho,hp]
  · rcases hv with hz|ho
    · have hp : population%2=1 := by omega
      simp [xagIntegerBit,hz,hp]
    · have hp : population%2=0 := by omega
      simp [xagIntegerBit,ho,hp]

theorem xag_materialized_quotient_unique (population quotient : Int) (constant : Bool)
    (h : adjacentPenalty (xagMaterializedValue population quotient constant) 0=0) :
    quotient=population/2 := by
  have hv := (adjacentPenalty_zero_iff _ 0).mp h
  cases hc : constant <;>
    simp only [xagMaterializedValue,hc,Bool.false_eq_true,
      ↓reduceIte,Int.zero_add] at hv <;> omega

theorem xag_materialized_value_witness (population : Int) (constant : Bool) :
    adjacentPenalty (xagMaterializedValue population (population/2) constant) 0=0 ∧
      xagIntegerBit (xagMaterializedValue population (population/2) constant) =
        Bool.xor (decide (population%2=1)) constant := by
  have hv : xagMaterializedValue population (population/2) constant=0 ∨
      xagMaterializedValue population (population/2) constant=1 := by
    cases constant <;> simp [xagMaterializedValue] <;> omega
  have hz : adjacentPenalty (xagMaterializedValue population (population/2) constant) 0=0 :=
    (adjacentPenalty_zero_iff _ 0).mpr (by simpa using hv)
  exact ⟨hz,xag_materialized_parity_correct _ _ _ hz⟩

theorem xag_materialized_register_witness (n population : Nat) (hp : population ≤ n)
    (constant : Bool) :
    ∃ s : Assignment (registerWidth (n/2)),
      adjacentPenalty
        (xagMaterializedValue (population : Int)
          (binaryValue (registerWidth (n/2)) s) constant) 0=0 ∧
      xagIntegerBit
        (xagMaterializedValue (population : Int)
          (binaryValue (registerWidth (n/2)) s) constant) =
        Bool.xor (decide (population%2=1)) constant := by
  have hc := registerWidth_capacity (n/2)
  have hb : population/2 < 2^registerWidth (n/2) := by omega
  obtain ⟨s,hs⟩ := binaryValue_covers (registerWidth (n/2)) (population/2) hb
  have hi : ((population/2 : Nat) : Int) = (population : Int)/2 := by omega
  have hm : ((population : Int)%2=1) ↔ population%2=1 := by omega
  refine ⟨s,?_⟩
  rw [hs,hi]
  simpa only [hm] using xag_materialized_value_witness (population : Int) constant

structure XagIntegerGateRecord where
  left : Int
  right : Int
  output : Bool

def xagIntegerGateValues (rows : List XagIntegerGateRecord) : List Int :=
  rows.flatMap (fun g => [g.left,g.right])

def xagIntegerGateAtom (rows : List XagIntegerGateRecord) : Int :=
  (rows.map (fun g => xagIntegerAndPenalty g.left g.right g.output)).sum

theorem xag_integer_gate_guard_zero (rows : List XagIntegerGateRecord) :
    xagRangeGuard (xagIntegerGateValues rows)=0 ↔
      ∀ g ∈ rows, (g.left=0 ∨ g.left=1) ∧ (g.right=0 ∨ g.right=1) := by
  rw [xag_range_guard_zero_iff]
  simp [xagIntegerGateValues]
  constructor
  · intro h g hg
    exact ⟨h g.left g hg (Or.inl rfl),h g.right g hg (Or.inr rfl)⟩
  · intro h u g hg hu
    rcases hu with hu|hu
    · rw [hu]
      exact (h g hg).1
    · rw [hu]
      exact (h g hg).2

theorem xag_integer_gate_atom_nonnegative (rows : List XagIntegerGateRecord)
    (h : ∀ g ∈ rows, (g.left=0 ∨ g.left=1) ∧ (g.right=0 ∨ g.right=1)) :
    0 ≤ xagIntegerGateAtom rows := by
  induction rows with
  | nil => simp [xagIntegerGateAtom]
  | cons g gs ih =>
    have hg := h g (List.mem_cons_self)
    have ht : ∀ q ∈ gs, (q.left=0 ∨ q.left=1) ∧ (q.right=0 ∨ q.right=1) :=
      fun q hq => h q (List.mem_cons_of_mem g hq)
    have hp := (xag_integer_and_penalty_correct g.left g.right g.output hg.1 hg.2).1
    have hs := ih ht
    change 0 ≤ xagIntegerAndPenalty g.left g.right g.output+xagIntegerGateAtom gs
    omega

theorem xag_integer_gate_atom_zero (rows : List XagIntegerGateRecord)
    (h : ∀ g ∈ rows, (g.left=0 ∨ g.left=1) ∧ (g.right=0 ∨ g.right=1)) :
    xagIntegerGateAtom rows=0 ↔
      ∀ g ∈ rows, g.output=(xagIntegerBit g.left && xagIntegerBit g.right) := by
  induction rows with
  | nil => simp [xagIntegerGateAtom]
  | cons g gs ih =>
    have hg := h g List.mem_cons_self
    have ht : ∀ q ∈ gs, (q.left=0 ∨ q.left=1) ∧ (q.right=0 ∨ q.right=1) :=
      fun q hq => h q (List.mem_cons_of_mem g hq)
    have hc := xag_integer_and_penalty_correct g.left g.right g.output hg.1 hg.2
    have hn := xag_integer_gate_atom_nonnegative gs ht
    have hi := ih ht
    change xagIntegerAndPenalty g.left g.right g.output+xagIntegerGateAtom gs=0 ↔ _
    rw [List.forall_mem_cons]
    constructor
    · intro hz
      have hp : xagIntegerAndPenalty g.left g.right g.output=0 := by omega
      have hs : xagIntegerGateAtom gs=0 := by omega
      exact ⟨hc.2.mp hp,hi.mp hs⟩
    · rintro ⟨hp,hs⟩
      rw [hc.2.mpr hp,hi.mpr hs]
      rfl

theorem xag_integer_gate_dominance_nonnegative (bound : Nat)
    (rows : List XagIntegerGateRecord) (out : Int)
    (hbound : -(bound : Int) ≤ xagIntegerGateAtom rows) (hout : 0 ≤ out) :
    0 ≤ xagIntegerGateAtom rows+out+
      xagDominanceWeight bound*xagRangeGuard (xagIntegerGateValues rows) := by
  apply xag_dominance_nonnegative bound _ out _ hbound hout
    (xag_range_guard_gap (xagIntegerGateValues rows))
  intro hzero
  exact xag_integer_gate_atom_nonnegative rows ((xag_integer_gate_guard_zero rows).mp hzero)

theorem xag_integer_gate_dominance_zero (bound : Nat)
    (rows : List XagIntegerGateRecord) (out : Int)
    (hbound : -(bound : Int) ≤ xagIntegerGateAtom rows) (hout : 0 ≤ out) :
    xagIntegerGateAtom rows+out+
      xagDominanceWeight bound*xagRangeGuard (xagIntegerGateValues rows)=0 ↔
      (∀ g ∈ rows, (g.left=0 ∨ g.left=1) ∧ (g.right=0 ∨ g.right=1)) ∧
      (∀ g ∈ rows, g.output=(xagIntegerBit g.left && xagIntegerBit g.right)) ∧ out=0 := by
  have hgood : xagRangeGuard (xagIntegerGateValues rows)=0 → 0 ≤ xagIntegerGateAtom rows :=
    fun h => xag_integer_gate_atom_nonnegative rows ((xag_integer_gate_guard_zero rows).mp h)
  rw [xag_dominance_zero_iff bound _ out _ hbound hout
    (xag_range_guard_gap (xagIntegerGateValues rows)) hgood,xag_integer_gate_guard_zero]
  constructor
  · rintro ⟨h,hzero,ho⟩
    exact ⟨h,(xag_integer_gate_atom_zero rows h).mp hzero,ho⟩
  · rintro ⟨h,hzero,ho⟩
    exact ⟨h,(xag_integer_gate_atom_zero rows h).mpr hzero,ho⟩

end CryptoQUBO
