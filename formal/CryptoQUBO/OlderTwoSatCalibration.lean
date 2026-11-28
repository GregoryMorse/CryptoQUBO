module
public import CryptoQUBO.Basic
public import Mathlib.Data.Fintype.Fin
public import Mathlib.Data.Fin.VecNotation
public import Mathlib.Tactic.FinCases
public import Mathlib.Tactic.Ring
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def olderTwoSatClause (fa fb a b : Bool) : Bool :=
  (Bool.xor a fa) || (Bool.xor b fb)

/-- EXACT n=3, no-substitution source order: a,b,c,ab,ac,bc,offset. -/
def olderTwoSatPackedEval (q : Fin 7 → Int) (a b c : Bool) : Int :=
  q 0 * bit a + q 1 * bit b + q 2 * bit c + q 3 * bit a * bit b +
    q 4 * bit a * bit c + q 5 * bit b * bit c + q 6

def olderTwoSatSelected (fa fb : Bool) : Fin 7 → Int :=
  match fa, fb with
  | false, false => ![-1,-1,0,1,0,0,1]
  | false, true => ![0,1,0,-1,0,0,0]
  | true, false => ![1,0,0,-1,0,0,0]
  | true, true => ![0,0,0,1,0,0,0]

/-- The complete source designated-witness rows at nsubs=0, including the
unit unsatisfied gap; the dummy c input remains universally quantified. -/
def olderTwoSatSourceRows (q : Fin 7 → Int) (fa fb : Bool) : Prop :=
  ∀ a b c : Bool, if olderTwoSatClause fa fb a b then
    olderTwoSatPackedEval q a b c = 0 else 1 ≤ olderTwoSatPackedEval q a b c

def olderTwoSatQubo (q : Fin 7 → Int) : Quadratic 3 where
  constant := q 6
  linear := fun i => if i = 0 then q 0 else if i = 1 then q 1 else q 2
  pair := fun i j => if i = 0 ∧ j = 1 then q 3 else
    if i = 0 ∧ j = 2 then q 4 else if i = 1 ∧ j = 2 then q 5 else 0

/-- Offset excluded, exactly as in the source max-|Q| and support objective. -/
def olderTwoSatMaxQ (q : Fin 7 → Int) : Nat :=
  max (q 0).natAbs (max (q 1).natAbs (max (q 2).natAbs
    (max (q 3).natAbs (max (q 4).natAbs (q 5).natAbs))))

def olderTwoSatNNZ (q : Fin 7 → Int) : Nat :=
  (if q 0 = 0 then 0 else 1) + (if q 1 = 0 then 0 else 1) +
  (if q 2 = 0 then 0 else 1) + (if q 3 = 0 then 0 else 1) +
  (if q 4 = 0 then 0 else 1) + (if q 5 = 0 then 0 else 1)

def olderTwoSatL1 (q : Fin 7 → Int) : Nat :=
  (q 0).natAbs + (q 1).natAbs + (q 2).natAbs +
    (q 3).natAbs + (q 4).natAbs + (q 5).natAbs

theorem older_two_sat_standard_qubo_packed (q : Fin 7 → Int) (x : Assignment 3) :
    (olderTwoSatQubo q).eval x = olderTwoSatPackedEval q (x 0) (x 1) (x 2) := by
  simp [Quadratic.eval,olderTwoSatQubo,List.ofFn_succ,olderTwoSatPackedEval]
  ring

theorem older_two_sat_selected_exact_unit_cost (fa fb a b c : Bool) :
    olderTwoSatPackedEval (olderTwoSatSelected fa fb) a b c =
      if olderTwoSatClause fa fb a b then 0 else 1 := by
  cases fa <;> cases fb <;> cases a <;> cases b <;> cases c <;> decide

theorem older_two_sat_no_auxiliary_encodes_rows (q : Fin 7 → Int) (fa fb : Bool)
    (h : Encodes (fun (x : Assignment 3) (_s : Assignment 0) =>
      (olderTwoSatQubo q).eval x)
      (fun x => olderTwoSatClause fa fb (x 0) (x 1) = true)) :
    olderTwoSatSourceRows q fa fb := by
  intro a b c
  let x : Assignment 3 := ![a,b,c]
  let empty : Assignment 0 := fun i => Fin.elim0 i
  have he : (olderTwoSatQubo q).eval x = olderTwoSatPackedEval q a b c :=
    older_two_sat_standard_qubo_packed q x
  cases hc : olderTwoSatClause fa fb a b
  · simp only [Bool.false_eq_true,↓reduceIte]
    have hn := h.nonnegative x empty
    have hne : (olderTwoSatQubo q).eval x ≠ 0 := by
      intro hz
      have tr := (h.zero_iff x).mp ⟨empty,hz⟩
      simp [x,hc] at tr
    omega
  · simp only [↓reduceIte]
    obtain ⟨s,hs⟩ := (h.zero_iff x).mpr (by simpa [x] using hc)
    omega

/-- No coefficient box, fixed search bound, solver, or auxiliary witness
assumption: EVERY integer quadratic satisfying all eight rows is this scale. -/
theorem older_two_sat_source_rows_unbounded_scale (q : Fin 7 → Int) (fa fb : Bool)
    (h : olderTwoSatSourceRows q fa fb) :
    ∃ t : Nat, 1 ≤ t ∧ ∀ i : Fin 7, q i = (t : Int) * olderTwoSatSelected fa fb i := by
  have h000 := h false false false
  have h001 := h false false true
  have h010 := h false true false
  have h011 := h false true true
  have h100 := h true false false
  have h101 := h true false true
  have h110 := h true true false
  have h111 := h true true true
  have hi : ∃ t : Int, 1 ≤ t ∧ ∀ i : Fin 7, q i = t * olderTwoSatSelected fa fb i := by
    cases fa <;> cases fb
    all_goals simp [olderTwoSatClause,olderTwoSatPackedEval,bit] at h000 h001 h010 h011 h100 h101 h110 h111
    · refine ⟨q 6,by omega,?_⟩
      intro i; fin_cases i <;> simp [olderTwoSatSelected] <;> omega
    · refine ⟨q 1,by omega,?_⟩
      intro i; fin_cases i <;> simp [olderTwoSatSelected] <;> omega
    · refine ⟨q 0,by omega,?_⟩
      intro i; fin_cases i <;> simp [olderTwoSatSelected] <;> omega
    · refine ⟨q 3,by omega,?_⟩
      intro i; fin_cases i <;> simp [olderTwoSatSelected] <;> omega
  obtain ⟨t,ht,hq⟩ := hi
  have hc : (t.toNat : Int) = t := Int.toNat_of_nonneg (by omega)
  exact ⟨t.toNat,by omega,fun i => by simpa only [hc] using hq i⟩

theorem older_two_sat_scaled_exact_metrics (fa fb : Bool) (t : Nat) (ht : 1 ≤ t) :
    olderTwoSatMaxQ (fun i => (t : Int) * olderTwoSatSelected fa fb i) = t ∧
    olderTwoSatNNZ (fun i => (t : Int) * olderTwoSatSelected fa fb i) =
      olderTwoSatNNZ (olderTwoSatSelected fa fb) ∧
    olderTwoSatL1 (fun i => (t : Int) * olderTwoSatSelected fa fb i) =
      t * olderTwoSatL1 (olderTwoSatSelected fa fb) := by
  have hn : t ≠ 0 := by omega
  have hni : (t : Int) ≠ 0 := by omega
  cases fa <;> cases fb <;>
    simp [olderTwoSatMaxQ,olderTwoSatNNZ,olderTwoSatL1,olderTwoSatSelected,hn] <;> omega

theorem older_two_sat_unbounded_optimal_and_unique (q : Fin 7 → Int) (fa fb : Bool)
    (h : olderTwoSatSourceRows q fa fb) :
    olderTwoSatMaxQ (olderTwoSatSelected fa fb) = 1 ∧
    1 ≤ olderTwoSatMaxQ q ∧
    olderTwoSatNNZ (olderTwoSatSelected fa fb) = olderTwoSatNNZ q ∧
    olderTwoSatL1 (olderTwoSatSelected fa fb) ≤ olderTwoSatL1 q ∧
    (olderTwoSatMaxQ q ≤ 1 → q = olderTwoSatSelected fa fb) := by
  obtain ⟨t,ht,hq⟩ := older_two_sat_source_rows_unbounded_scale q fa fb h
  have hf : q = fun i => (t : Int) * olderTwoSatSelected fa fb i := funext hq
  have hm := older_two_sat_scaled_exact_metrics fa fb t ht
  have hone := older_two_sat_scaled_exact_metrics fa fb 1 (by decide)
  simp only [Nat.cast_one,one_mul] at hone
  rw [← hf] at hm
  refine ⟨hone.1,by omega,hm.2.1.symm,?_,?_⟩
  · rw [hm.2.2]
    exact Nat.le_mul_of_pos_left _ ht
  · intro hx
    have he : t = 1 := by omega
    simpa only [he,Nat.cast_one,one_mul] using hf

theorem older_two_sat_no_auxiliary_realizes_cost (fa fb : Bool) :
    RealizesCost
      (fun (x : Assignment 3) (_s : Assignment 0) =>
        (olderTwoSatQubo (olderTwoSatSelected fa fb)).eval x)
      (fun x => if olderTwoSatClause fa fb (x 0) (x 1) then 0 else 1) := by
  have he (x : Assignment 3) :
      (olderTwoSatQubo (olderTwoSatSelected fa fb)).eval x =
        if olderTwoSatClause fa fb (x 0) (x 1) then 0 else 1 := by
    rw [older_two_sat_standard_qubo_packed,older_two_sat_selected_exact_unit_cost]
  exact ⟨fun x _ => (he x).ge,fun x => ⟨fun i => Fin.elim0 i,he x⟩⟩

theorem older_two_sat_source_C12_feasible (fa fb : Bool) :
    olderTwoSatSourceRows (olderTwoSatSelected fa fb) fa fb ∧
    (∀ i : Fin 6, -12 ≤ olderTwoSatSelected fa fb i.castSucc ∧
      olderTwoSatSelected fa fb i.castSucc ≤ 12) ∧
    0 ≤ olderTwoSatSelected fa fb 6 ∧ olderTwoSatSelected fa fb 6 ≤ 24 := by
  refine ⟨?_,?_,?_,?_⟩
  · intro a b c
    rw [older_two_sat_selected_exact_unit_cost]
    cases olderTwoSatClause fa fb a b <;> decide
  · intro i; cases fa <;> cases fb <;> fin_cases i <;> decide
  · cases fa <;> cases fb <;> decide
  · cases fa <;> cases fb <;> decide

end CryptoQUBO
