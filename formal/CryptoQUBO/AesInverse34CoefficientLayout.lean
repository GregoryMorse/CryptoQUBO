module
public import CryptoQUBO.AesKeyScheduleTightLogicalBounds
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 0
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] termsCompile xagDirectFactoredProgramQubo optimizedInverse34SourceQubo

/-- Scalar energy of a mathematical factored layout. Shared wires are added
before taking any coefficient; no exported polynomial is inspected. -/
def factoredLayoutCoefficientEnergy {n : Nat} (gates : List (XagFactoredGate n))
    (cache : List (XagMaterializedFactor n)) (outputs : List (Affine n))
    (bound : Nat) (z : Assignment n) : Int :=
  xagIntegerGateAtom (gates.map (fun g => xagFactoredGateRecord g z))+
    (outputs.map (fun row => (affineEval row z)^2)).sum+
    xagDominanceWeight bound*xagRangeGuard (cache.map (fun f => affineEval (xagFactorAffine f) z))

theorem direct_factored_program_coefficient_energy {n : Nat}
    (gates : List (XagFactoredGate n)) (cache : List (XagMaterializedFactor n))
    (outputs : List (Affine n)) (bound : Nat) (z : Assignment n) :
    (xagDirectFactoredProgramQubo gates cache outputs bound).eval z=
      factoredLayoutCoefficientEnergy gates cache outputs bound z := by
  rw [xagDirectFactoredProgramQubo,xag_direct_assembly_eval,termsCompile_correct,
    xag_factored_atom_terms_eval,xag_square_rows_terms_eval]
  simp only [factoredLayoutCoefficientEnergy,List.map_map,Function.comp_def]

/-- Exact Boolean diagonal extraction from a proved energy identity. -/
theorem quadratic_linear_from_coefficient_energy {n : Nat} (q : Quadratic n)
    (energy : Assignment n → Int) (he : ∀ z, q.eval z=energy z) (i : Fin n) :
    q.linear i=energy (coefficientOneAssignment i)-energy (coefficientZeroAssignment n) := by
  have h1 := he (coefficientOneAssignment i)
  have h0 := he (coefficientZeroAssignment n)
  rw [quadratic_coefficient_one_eval] at h1
  rw [quadratic_coefficient_zero_eval] at h0
  omega

/-- The pair coefficient includes every contribution to the merged monomial. -/
theorem quadratic_pair_from_coefficient_energy {n : Nat} (q : Quadratic n)
    (energy : Assignment n → Int) (he : ∀ z, q.eval z=energy z) (i j : Fin n)
    (hij : i.val<j.val) :
    q.pair i j=energy (coefficientTwoAssignment i j)-energy (coefficientOneAssignment i)-
      energy (coefficientOneAssignment j)+energy (coefficientZeroAssignment n) := by
  have h2 := he (coefficientTwoAssignment i j)
  have h1 := he (coefficientOneAssignment i)
  have hj' := he (coefficientOneAssignment j)
  have h0 := he (coefficientZeroAssignment n)
  rw [quadratic_coefficient_two_eval _ _ _ hij] at h2
  rw [quadratic_coefficient_one_eval] at h1 hj'
  rw [quadratic_coefficient_zero_eval] at h0
  omega

def inverse34LayoutCoefficientEnergy : Assignment 141 → Int :=
  factoredLayoutCoefficientEnergy optimizedInverse34LayoutGates optimizedInverse34LayoutCache
    optimizedInverse34SourceOutputs 6520

def inverse34LayoutLinear (i : Fin 141) : Int :=
  inverse34LayoutCoefficientEnergy (coefficientOneAssignment i)-
    inverse34LayoutCoefficientEnergy (coefficientZeroAssignment 141)

def inverse34LayoutPair (i j : Fin 141) : Int :=
  inverse34LayoutCoefficientEnergy (coefficientTwoAssignment i j)-
    inverse34LayoutCoefficientEnergy (coefficientOneAssignment i)-
    inverse34LayoutCoefficientEnergy (coefficientOneAssignment j)+
    inverse34LayoutCoefficientEnergy (coefficientZeroAssignment 141)

theorem inverse34_source_coefficient_energy (z : Assignment 141) :
    optimizedInverse34SourceQubo.eval z=inverse34LayoutCoefficientEnergy z :=
  (optimized_inverse34_source_program_eval z).trans
    (direct_factored_program_coefficient_energy _ _ _ _ z)

theorem inverse34_source_linear_layout (i : Fin 141) :
    optimizedInverse34SourceQubo.linear i=inverse34LayoutLinear i :=
  quadratic_linear_from_coefficient_energy optimizedInverse34SourceQubo
    inverse34LayoutCoefficientEnergy inverse34_source_coefficient_energy i

theorem inverse34_source_pair_layout (i j : Fin 141) (hij : i.val<j.val) :
    optimizedInverse34SourceQubo.pair i j=inverse34LayoutPair i j :=
  quadratic_pair_from_coefficient_energy optimizedInverse34SourceQubo
    inverse34LayoutCoefficientEnergy inverse34_source_coefficient_energy i j hij


/-- Absolute square incidence used for a structural merged-pair bound.
The gate multiplier is a conservative bilinear envelope; range/output linear
terms do not contribute to pairs. -/
def factoredLayoutPairLoad {n : Nat} (gates : List (XagFactoredGate n))
    (cache : List (XagMaterializedFactor n)) (outputs : List (Affine n))
    (bound : Nat) (i : Fin n) : Nat :=
  (gates.map (fun g => 3*(affineWireCoefficient (xagFactorAffine g.left) i).natAbs^2+
    3*(affineWireCoefficient (xagFactorAffine g.right) i).natAbs^2+
    if g.output=i then 4 else 0)).sum+
  (outputs.map (fun row => (affineWireCoefficient row i).natAbs^2)).sum+
  (xagDominanceWeight bound).natAbs*(cache.map (fun f =>
    (affineWireCoefficient (xagFactorAffine f) i).natAbs^2)).sum

def inverse34LayoutPairLoad (i : Fin 141) : Nat :=
  factoredLayoutPairLoad optimizedInverse34LayoutGates optimizedInverse34LayoutCache
    optimizedInverse34SourceOutputs 6520 i

/-- The selected mathematical byte construction's exact diagonal maximum. -/
theorem inverse34_layout_diagonal_bound :
    ∀ i : Fin 141, (inverse34LayoutLinear i).natAbs≤234808 := by
  intro i
  fin_cases i <;> decide +kernel

theorem inverse34_layout_private_diagonal_attained : inverse34LayoutLinear 91=234808 := by
  decide +kernel

theorem inverse34_source_diagonal_bound (i : Fin 141) :
    (optimizedInverse34SourceQubo.linear i).natAbs≤234808 := by
  rw [inverse34_source_linear_layout]
  exact inverse34_layout_diagonal_bound i

theorem inverse34_source_private_diagonal_attained :
    optimizedInverse34SourceQubo.linear 91=234808 :=
  (inverse34_source_linear_layout 91).trans inverse34_layout_private_diagonal_attained

/-- Physical input port order is retained. These are logical-state budgets,
independent of the much larger private range-guard diagonal. -/
theorem inverse34_layout_input_diagonal_interval :
    ∀ i : Fin 8, -6≤inverse34LayoutLinear ⟨i.val,by omega⟩ ∧
      inverse34LayoutLinear ⟨i.val,by omega⟩≤1 := by
  decide +kernel

theorem inverse34_layout_output_diagonal_interval :
    ∀ i : Fin 8, 1≤inverse34LayoutLinear ⟨8+i.val,by omega⟩ ∧
      inverse34LayoutLinear ⟨8+i.val,by omega⟩≤6 := by
  decide +kernel

theorem inverse34_source_input_diagonal_interval (i : Fin 8) :
    -6≤optimizedInverse34SourceQubo.linear ⟨i.val,by omega⟩ ∧
      optimizedInverse34SourceQubo.linear ⟨i.val,by omega⟩≤1 := by
  rw [inverse34_source_linear_layout]
  exact inverse34_layout_input_diagonal_interval i

theorem inverse34_source_output_diagonal_interval (i : Fin 8) :
    1≤optimizedInverse34SourceQubo.linear ⟨8+i.val,by omega⟩ ∧
      optimizedInverse34SourceQubo.linear ⟨8+i.val,by omega⟩≤6 := by
  rw [inverse34_source_linear_layout]
  exact inverse34_layout_output_diagonal_interval i

/-- Finite incidence budget for the selected mathematical gate/cache layout.
Its use as a pair envelope is proved separately, not assumed here. -/
theorem inverse34_layout_pair_load_bound :
    ∀ i : Fin 141, inverse34LayoutPairLoad i≤209088 := by
  intro i
  fin_cases i <;> decide +kernel

end CryptoQUBO
