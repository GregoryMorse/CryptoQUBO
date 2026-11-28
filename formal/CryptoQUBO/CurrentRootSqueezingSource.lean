module
public import CryptoQUBO.ManuscriptErrata
@[expose] public section
namespace CryptoQUBO

/-- The printed common ascending/descending hypothesis excludes zero slopes
and is exactly the positive product hypothesis of the registered proof. -/
theorem current_root_slope_sign_iff (a b : Int) :
    0 < a*b ↔ (0<a ∧ 0<b) ∨ (a<0 ∧ b<0) := by
  constructor
  · intro h
    by_cases ha : 0<a
    · have hb : 0<b := by
        by_cases hb : 0<b
        · exact hb
        · have hle := Int.mul_nonpos_of_nonneg_of_nonpos (by omega : 0≤a) (by omega : b≤0)
          omega
      exact Or.inl ⟨ha,hb⟩
    · have hn : a≠0 := by
        intro hz
        simp [hz] at h
      have han : a<0 := by omega
      have hbn : b<0 := by
        by_cases hb : b<0
        · exact hb
        · have hle := Int.mul_nonpos_of_nonpos_of_nonneg (by omega : a≤0) (by omega : 0≤b)
          omega
      exact Or.inr ⟨han,hbn⟩
  · rintro (⟨ha,hb⟩ | ⟨ha,hb⟩)
    · exact Int.mul_pos ha hb
    · exact Int.mul_pos_of_neg_of_neg ha hb

/-- Exact integer absolute root-distance, including either orientation and
the coincident-root boundary. -/
theorem current_root_absolute_gap_iff (q0 q1 : Int) :
    (q0-q1).natAbs ≤ 1 ↔ q0-q1≤1 ∧ q1-q0≤1 := by
  by_cases h : 0≤q0-q1
  · have he := Int.natAbs_of_nonneg h
    omega
  · have he := Int.ofNat_natAbs_of_nonpos (by omega : q0-q1≤0)
    omega

/-- Full scalar statement using the manuscript's two printed hypotheses. -/
theorem current_root_squeezing_printed_conditions (p q0 q1 a b c d : Int)
    (hg : a*q0+c=0) (hh : b*q1+d=0)
    (hsign : (0<a ∧ 0<b) ∨ (a<0 ∧ b<0))
    (hgap : (q0-q1).natAbs≤1) :
    0≤(a*p+c)*(b*p+d) ∧
      ((a*p+c)*(b*p+d)=0 ↔ p=q0 ∨ p=q1) := by
  obtain ⟨h0,h1⟩ := (current_root_absolute_gap_iff q0 q1).mp hgap
  exact corrected_root_squeezing_theorem p q0 q1 a b c d hg hh
    ((current_root_slope_sign_iff a b).mpr hsign) h0 h1

/-- The scalar is the integer population of an arbitrary Boolean input;
all widths, including zero, retain the same nonnegative product and zero set. -/
theorem current_root_squeezing_population (n : Nat) (x : Assignment n)
    (q0 q1 a b c d : Int) (hg : a*q0+c=0) (hh : b*q1+d=0)
    (hsign : (0<a ∧ 0<b) ∨ (a<0 ∧ b<0))
    (hgap : (q0-q1).natAbs≤1) :
    0≤(a*(population n x : Int)+c)*(b*(population n x : Int)+d) ∧
      ((a*(population n x : Int)+c)*(b*(population n x : Int)+d)=0 ↔
        (population n x : Int)=q0 ∨ (population n x : Int)=q1) :=
  current_root_squeezing_printed_conditions (population n x : Int) q0 q1 a b c d
    hg hh hsign hgap

end CryptoQUBO
