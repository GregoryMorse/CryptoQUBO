module
public import CryptoQUBO.TernaryStrong
public import CryptoQUBO.QuadraticComplement
@[expose] public section
namespace CryptoQUBO

def ternaryFlippedMask (mask : TernaryMask) (fa fb : Bool) : TernaryMask :=
  ternaryMaskFromFunction
    (fun a b c => ternaryTruth mask (Bool.xor a fa) (Bool.xor b fb) c)

def ternaryBinaryWitness (fa fb fs a b : Bool) : Bool :=
  Bool.xor ((Bool.xor a fa) && (Bool.xor b fb)) fs

def ternaryBinaryQubo (mask : TernaryMask) (fa fb fs : Bool) : Quadratic 4 :=
  termsCompile (complementTerms (ternaryFlipCoordinates fa fb fs)
    (ternaryQuboTerms (ternaryStrongAndQubo (ternaryFlippedMask mask fa fb))))

theorem ternary_flipped_cost (mask : TernaryMask) (fa fb a b c : Bool) :
    ternaryUnitCost (ternaryFlippedMask mask fa fb) (Bool.xor a fa) (Bool.xor b fb) c =
      ternaryUnitCost mask a b c := by
  simp only [ternaryUnitCost,ternaryFlippedMask,ternary_mask_represents_function,
    xor_complement_involution]

theorem ternary_binary_qubo_eval (mask : TernaryMask) (fa fb fs a b c s : Bool) :
    (ternaryBinaryQubo mask fa fb fs).eval (ternaryAuxiliaryAssignment a b c s) =
      (ternaryStrongAndQubo (ternaryFlippedMask mask fa fb)).eval
        (ternaryAuxiliaryAssignment (Bool.xor a fa) (Bool.xor b fb) c (Bool.xor s fs)) := by
  unfold ternaryBinaryQubo
  rw [termsCompile_correct,complement_terms_eval,ternary_complement_assignment,
    ternary_qubo_terms_correct]

theorem ternary_binary_witness_mismatch (fa fb fs a b s : Bool)
    (h : s ≠ ternaryBinaryWitness fa fb fs a b) :
    Bool.xor s fs ≠ ((Bool.xor a fa) && (Bool.xor b fb)) := by
  intro he
  apply h
  have hs := congrArg (fun value => Bool.xor value fs) he
  simpa only [xor_complement_involution,ternaryBinaryWitness] using hs

/-- All eight input/output complements of AND are universal strong substitutions. -/
theorem ternary_binary_certificate (mask : TernaryMask) (fa fb fs a b c s : Bool) :
    ternaryUnitCost mask a b c ≤ (ternaryBinaryQubo mask fa fb fs).eval (ternaryAuxiliaryAssignment a b c s) ∧
    (ternaryBinaryQubo mask fa fb fs).eval
      (ternaryAuxiliaryAssignment a b c (ternaryBinaryWitness fa fb fs a b)) = ternaryUnitCost mask a b c ∧
    (s ≠ ternaryBinaryWitness fa fb fs a b →
      ternaryUnitCost mask a b c < (ternaryBinaryQubo mask fa fb fs).eval (ternaryAuxiliaryAssignment a b c s)) := by
  have h := ternary_strong_and_certificate (ternaryFlippedMask mask fa fb)
    (Bool.xor a fa) (Bool.xor b fb) c (Bool.xor s fs)
  refine ⟨?_,?_,?_⟩
  · rw [ternary_binary_qubo_eval]
    simpa only [ternary_flipped_cost] using h.1
  · rw [ternary_binary_qubo_eval]
    simp only [ternaryBinaryWitness,xor_complement_involution]
    rw [h.2.1,ternary_flipped_cost]
  · intro hs
    rw [ternary_binary_qubo_eval]
    have hl := h.2.2 (ternary_binary_witness_mismatch fa fb fs a b s hs)
    simpa only [ternary_flipped_cost] using hl

theorem ternary_binary_realizes_cost (mask : TernaryMask) (fa fb fs : Bool) :
    RealizesCost (ternaryTableEnergy (ternaryBinaryQubo mask fa fb fs))
      (fun x => ternaryUnitCost mask x.1 x.2.1 x.2.2) := by
  refine ⟨?_,?_⟩
  · intro x s
    exact (ternary_binary_certificate mask fa fb fs x.1 x.2.1 x.2.2 s).1
  · intro x
    exact ⟨ternaryBinaryWitness fa fb fs x.1 x.2.1,
      (ternary_binary_certificate mask fa fb fs x.1 x.2.1 x.2.2 false).2.1⟩

theorem ternary_binary_encodes (mask : TernaryMask) (fa fb fs : Bool) :
    Encodes (ternaryTableEnergy (ternaryBinaryQubo mask fa fb fs))
      (ternaryTablePredicate (ternaryTruth mask)) := by
  exact unit_cost_encodes _ _ (ternary_binary_realizes_cost mask fa fb fs)

theorem ternary_binary_strong_substitution (mask : TernaryMask) (fa fb fs : Bool) :
    StrongSubstitution (ternaryTableEnergy (ternaryBinaryQubo mask fa fb fs))
      (fun x => ternaryBinaryWitness fa fb fs x.1 x.2.1) := by
  intro x s hs
  change (ternaryBinaryQubo mask fa fb fs).eval
      (ternaryAuxiliaryAssignment x.1 x.2.1 x.2.2 (ternaryBinaryWitness fa fb fs x.1 x.2.1)) <
    (ternaryBinaryQubo mask fa fb fs).eval (ternaryAuxiliaryAssignment x.1 x.2.1 x.2.2 s)
  rw [(ternary_binary_certificate mask fa fb fs x.1 x.2.1 x.2.2 s).2.1]
  exact (ternary_binary_certificate mask fa fb fs x.1 x.2.1 x.2.2 s).2.2 hs

theorem ternary_binary_unique_zero (mask : TernaryMask) (fa fb fs : Bool) :
    UniqueZeroWitness (ternaryTableEnergy (ternaryBinaryQubo mask fa fb fs))
      (ternaryTablePredicate (ternaryTruth mask))
      (fun x => ternaryBinaryWitness fa fb fs x.1 x.2.1) := by
  intro x s
  constructor
  · intro hs
    have hp := ((ternary_binary_encodes mask fa fb fs).zero_iff x).mp ⟨s,hs⟩
    refine ⟨hp,?_⟩
    by_cases he : s = ternaryBinaryWitness fa fb fs x.1 x.2.1
    · exact he
    · have hlt := ternary_binary_strong_substitution mask fa fb fs x s he
      have hn := (ternary_binary_encodes mask fa fb fs).nonnegative x
        (ternaryBinaryWitness fa fb fs x.1 x.2.1)
      change ternaryTableEnergy (ternaryBinaryQubo mask fa fb fs) x
        (ternaryBinaryWitness fa fb fs x.1 x.2.1) <
          ternaryTableEnergy (ternaryBinaryQubo mask fa fb fs) x s at hlt
      omega
  · rintro ⟨hp,rfl⟩
    change (ternaryBinaryQubo mask fa fb fs).eval
      (ternaryAuxiliaryAssignment x.1 x.2.1 x.2.2 (ternaryBinaryWitness fa fb fs x.1 x.2.1)) = 0
    rw [(ternary_binary_certificate mask fa fb fs x.1 x.2.1 x.2.2 false).2.1]
    simp [ternaryUnitCost,ternaryTablePredicate] at hp ⊢
    exact hp

theorem ternary_eight_binary_substitutions (a b : Bool) :
    ternaryBinaryWitness false false false a b = (a && b) ∧
    ternaryBinaryWitness false false true a b = !(a && b) ∧
    ternaryBinaryWitness true true true a b = (a || b) ∧
    ternaryBinaryWitness true true false a b = !(a || b) ∧
    ternaryBinaryWitness false true true a b = ((!a) || b) ∧
    ternaryBinaryWitness false true false a b = (a && !b) ∧
    ternaryBinaryWitness true false true a b = ((!b) || a) ∧
    ternaryBinaryWitness true false false a b = (b && !a) := by
  cases a <;> cases b <;> decide

/-- An explicit C=12-feasible strong AND encoding, without any solver assumption. -/
theorem ternary_C12_and_suffices (mask : TernaryMask) :
    ∃ q : Quadratic 4, quboCoefficientBound q ≤ 12 ∧
      0 ≤ q.constant ∧ q.constant ≤ 24 ∧
      RealizesCost (ternaryTableEnergy q) (fun x => ternaryUnitCost mask x.1 x.2.1 x.2.2) ∧
      StrongSubstitution (ternaryTableEnergy q) (fun x => x.1 && x.2.1) ∧
      UniqueZeroWitness (ternaryTableEnergy q) (ternaryTablePredicate (ternaryTruth mask))
        (fun x => x.1 && x.2.1) := by
  refine ⟨ternaryStrongAndQubo mask,?_,?_,?_,ternary_strong_and_realizes_cost mask,
    ternary_strong_and_substitution mask,ternary_strong_and_unique_zero mask⟩
  · have := (ternary_strong_and_coefficient_bound mask).1
    omega
  · exact (ternary_strong_and_coefficient_bound mask).2.1
  · have := (ternary_strong_and_coefficient_bound mask).2.2
    omega

end CryptoQUBO
