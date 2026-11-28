module
public import CryptoQUBO.AesGadgets
public import CryptoQUBO.BooleanPopulation
@[expose] public section
namespace CryptoQUBO

def correctedOrExampleF1 (s1 s2 s3 : Bool) : Int :=
  5*bit s3 + 3*bit s2 + 2*bit s1 + 1
def correctedOrExampleF2 (s1 s2 s3 : Bool) : Int :=
  5*bit s3 + 2*bit s2 + bit s1 + 2
def correctedOrExampleEnergy (p : Int) (s1 s2 s3 : Bool) : Int :=
  (p-correctedOrExampleF1 s1 s2 s3)*(p-correctedOrExampleF2 s1 s2 s3)

theorem corrected_integer_root_pair_nonnegative (p q0 q1 : Int)
    (h0 : q0-q1 ≤ 1) (h1 : q1-q0 ≤ 1) :
    0 ≤ (p-q0)*(p-q1) := by
  by_cases he : q0=q1
  · rw [he]
    simpa [squarePenalty,Int.pow_succ,Int.pow_zero,Int.one_mul] using
      squarePenalty_nonnegative p q1
  · by_cases hl : q0 < q1
    · have hq : q1=q0+1 := by omega
      rw [hq]
      have ht : p-(q0+1)=p-q0-1 := by omega
      rw [ht]
      exact adjacentPenalty_nonnegative p q0
    · have hq : q0=q1+1 := by omega
      rw [hq,Int.mul_comm]
      have ht : p-(q1+1)=p-q1-1 := by omega
      rw [ht]
      exact adjacentPenalty_nonnegative p q1

theorem correctedOrExample_roots_adjacent (s1 s2 s3 : Bool) :
    correctedOrExampleF1 s1 s2 s3-correctedOrExampleF2 s1 s2 s3 ≤ 1 ∧
    correctedOrExampleF2 s1 s2 s3-correctedOrExampleF1 s1 s2 s3 ≤ 1 := by
  have h : ∀ s1 s2 s3 : Bool,
    correctedOrExampleF1 s1 s2 s3-correctedOrExampleF2 s1 s2 s3 ≤ 1 ∧
    correctedOrExampleF2 s1 s2 s3-correctedOrExampleF1 s1 s2 s3 ≤ 1 := by decide
  exact h s1 s2 s3

theorem correctedOrExample_nonnegative (p : Int) (s1 s2 s3 : Bool) :
    0 ≤ correctedOrExampleEnergy p s1 s2 s3 := by
  have h := correctedOrExample_roots_adjacent s1 s2 s3
  exact corrected_integer_root_pair_nonnegative p
    (correctedOrExampleF1 s1 s2 s3) (correctedOrExampleF2 s1 s2 s3) h.1 h.2

set_option maxHeartbeats 1000000 in
theorem correctedOrExample_encodes_population (p : Fin 11) :
    (∃ s1 s2 s3 : Bool, correctedOrExampleEnergy (p.val : Int) s1 s2 s3 = 0) ↔
    0 < p.val := by
  have h : ∀ p : Fin 11,
    (∃ s1 s2 s3 : Bool, correctedOrExampleEnergy (p.val : Int) s1 s2 s3 = 0) ↔
    0 < p.val := by decide
  exact h p

theorem corrected_integer_root_pair_zero_iff (p q0 q1 : Int) :
    (p-q0)*(p-q1)=0 ↔ p=q0 ∨ p=q1 := by
  rw [Int.mul_eq_zero]
  omega

theorem corrected_scaled_root_squeezing (p q0 q1 a b : Int)
    (hab : 0 < a*b) (h0 : q0-q1 ≤ 1) (h1 : q1-q0 ≤ 1) :
    0 ≤ (a*(p-q0))*(b*(p-q1)) ∧
    ((a*(p-q0))*(b*(p-q1))=0 ↔ p=q0 ∨ p=q1) := by
  have he : (a*(p-q0))*(b*(p-q1)) = (a*b)*((p-q0)*(p-q1)) := by
    simp only [Int.mul_assoc,Int.mul_left_comm]
  rw [he]
  constructor
  · exact Int.mul_nonneg (by omega) (corrected_integer_root_pair_nonnegative p q0 q1 h0 h1)
  · have hn : a*b ≠ 0 := by omega
    simpa only [Int.mul_eq_zero,hn,false_or] using corrected_integer_root_pair_zero_iff p q0 q1

theorem corrected_affine_root_factor (a c p q : Int) (h : a*q+c=0) :
    a*p+c = a*(p-q) := by
  rw [Int.mul_sub]
  omega

theorem corrected_root_squeezing_theorem (p q0 q1 a b c d : Int)
    (hg : a*q0+c=0) (hh : b*q1+d=0) (hab : 0<a*b)
    (h0 : q0-q1 ≤ 1) (h1 : q1-q0 ≤ 1) :
    0 ≤ (a*p+c)*(b*p+d) ∧
    ((a*p+c)*(b*p+d)=0 ↔ p=q0 ∨ p=q1) := by
  rw [corrected_affine_root_factor a c p q0 hg,corrected_affine_root_factor b d p q1 hh]
  exact corrected_scaled_root_squeezing p q0 q1 a b hab h0 h1

def correctedGF4Witness (v : GF4MulInput) : GF4 :=
  (((!v.y.1) && (v.y.2) && (v.x.1 || v.x.2) && (!v.x.2 || !v.z.1 || !v.z.2) && (v.x.1 || v.z.1) && (!v.x.1 || v.z.2) && (v.x.2 || v.z.1)),
   ((v.x.1) && (!v.x.2 || !v.z.1) && (v.y.2 || !v.z.1) && (v.x.1 || v.y.1 || v.y.2) && (v.x.2 || !v.y.1 || !v.z.1) && (v.x.1 || !v.z.1) && (v.x.1 || !v.x.2) && (!v.x.2 || v.y.2) && (v.x.1 || !v.y.2)))

def correctedGF16Witness (v : GF16InvInput) : Bool :=
  ((!v.x.1.1) && (!v.x.1.2) && (!v.z.2.1) && (!v.z.2.2) && (!v.x.2.1 || !v.z.1.2) && (!v.x.2.1 || v.z.1.1) && (!v.z.1.1 || !v.z.1.2) && (v.x.2.1 || v.x.2.2 || !v.z.1.1) && (!v.x.2.2 || !v.x.1.1))

theorem correctedGF4Witness_eq_current_on_graph (v : GF4MulInput)
    (hv : v.z=gf4Mul v.x v.y) : correctedGF4Witness v=currentGF4Witness v := by
  have h : ∀ x0 x1 y0 y1 z0 z1 : Bool,
    (z0,z1)=gf4Mul (x0,x1) (y0,y1) →
    correctedGF4Witness ⟨(x0,x1),(y0,y1),(z0,z1)⟩ =
      currentGF4Witness ⟨(x0,x1),(y0,y1),(z0,z1)⟩ := by decide
  rcases v with ⟨⟨x0,x1⟩,⟨y0,y1⟩,⟨z0,z1⟩⟩
  exact h x0 x1 y0 y1 z0 z1 hv

theorem correctedGF4Witness_complete (v : GF4MulInput) (hv : v.z=gf4Mul v.x v.y) :
    publishedGF4Energy v (correctedGF4Witness v)=0 := by
  rw [correctedGF4Witness_eq_current_on_graph v hv]
  exact publishedGF4_witness_complete v hv

theorem correctedGF16Witness_eq_current_on_graph (v : GF16InvInput)
    (hv : v.z=gf16Inv v.x) : correctedGF16Witness v=currentGF16Witness v := by
  have h : ∀ x0 x1 x2 x3 z0 z1 z2 z3 : Bool,
    ((z0,z1),(z2,z3))=gf16Inv ((x0,x1),(x2,x3)) →
    correctedGF16Witness ⟨((x0,x1),(x2,x3)),((z0,z1),(z2,z3))⟩ =
      currentGF16Witness ⟨((x0,x1),(x2,x3)),((z0,z1),(z2,z3))⟩ := by decide
  rcases v with ⟨⟨⟨x0,x1⟩,⟨x2,x3⟩⟩,⟨⟨z0,z1⟩,⟨z2,z3⟩⟩⟩
  exact h x0 x1 x2 x3 z0 z1 z2 z3 hv

theorem correctedGF16Witness_complete (v : GF16InvInput) (hv : v.z=gf16Inv v.x) :
    publishedGF16Energy v (correctedGF16Witness v)=0 := by
  rw [correctedGF16Witness_eq_current_on_graph v hv]
  exact publishedGF16_witness_complete v hv

def correctedOrPairedEnergy (p t : Int) : Int := (p-(2*t-1))*(p-2*t)

theorem correctedOrPairedEnergy_nonnegative (p t : Int) :
    0 ≤ correctedOrPairedEnergy p t := by
  have he : p-2*t = p-(2*t-1)-1 := by omega
  simpa only [correctedOrPairedEnergy,he,adjacentPenalty] using
    adjacentPenalty_nonnegative p (2*t-1)

theorem correctedOrPairedEnergy_zero_iff (p t : Int) :
    correctedOrPairedEnergy p t=0 ↔ p=2*t-1 ∨ p=2*t := by
  unfold correctedOrPairedEnergy
  rw [Int.mul_eq_zero]
  omega

theorem correctedOrPairedEnergy_encodes (n p : Nat) (hp : p ≤ n) :
    (∃ t : Nat, 1 ≤ t ∧ t ≤ (n+1)/2 ∧
      correctedOrPairedEnergy (p : Int) (t : Int)=0) ↔ 0<p := by
  constructor
  · rintro ⟨t,ht,_,hz⟩
    have h := (correctedOrPairedEnergy_zero_iff (p : Int) (t : Int)).mp hz
    omega
  · intro hpos
    refine ⟨(p+1)/2,by omega,by omega,?_⟩
    apply (correctedOrPairedEnergy_zero_iff _ _).mpr
    omega

theorem corrected_binary_slack_linearization (k : Bool) (t u bound : Int)
    (ht : 1 ≤ t) (hb : t ≤ bound) :
    (0 ≤ u ∧ u ≤ bound*bit k ∧ t-bound*(1-bit k) ≤ u ∧ u ≤ t) ↔
    u=bit k*t := by
  cases k <;> simp [bit] <;> omega

theorem corrected_binary_slack_zero_iff (k : Bool) (t : Int) (ht : 0<t) :
    bit k*t=0 ↔ k=false := by
  cases k <;> simp [bit] <;> omega

theorem corrected_min_term_selectors (m : Nat) (k : Assignment m)
    (t g : Fin m → Int) (ht : ∀ i, 0<t i)
    (he : ∀ i, g i=bit (k i)*t i) :
    (∃ i, g i=0) ↔ ∃ i, k i=false := by
  constructor
  · rintro ⟨i,hi⟩
    refine ⟨i,?_⟩
    apply (corrected_binary_slack_zero_iff (k i) (t i) (ht i)).mp
    simpa only [he i] using hi
  · rintro ⟨i,hi⟩
    refine ⟨i,?_⟩
    rw [he i]
    exact (corrected_binary_slack_zero_iff (k i) (t i) (ht i)).mpr hi

theorem corrected_selector_count_iff (m : Nat) (k : Assignment m) :
    population m k < m ↔ ∃ i, k i=false := by
  induction m with
  | zero => simp [population]
  | succ m ih =>
    have ht := ih (fun i => k i.succ)
    have hb := population_bound m (fun i => k i.succ)
    cases hk : k 0
    · constructor
      · intro _
        exact ⟨0,hk⟩
      · intro _
        simp [population,hk,natBit]
        omega
    · constructor
      · intro h
        have hp : population m (fun i => k i.succ)<m := by
          simp [population,hk,natBit] at h
          omega
        obtain ⟨i,hi⟩ := ht.mp hp
        exact ⟨i.succ,hi⟩
      · rintro ⟨i,hi⟩
        cases i using Fin.cases with
        | zero => simp [hk] at hi
        | succ i =>
          have hp := ht.mpr ⟨i,hi⟩
          simp [population,hk,natBit]
          omega

end CryptoQUBO
