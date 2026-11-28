module
public import CryptoQUBO.AesTowerMergedCoefficientLayout
public import Mathlib.Tactic.FinCases
public import Mathlib.Data.Fintype.Fin
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 0
namespace CryptoQUBO

/-- The merged algorithm layout's pair contributions,not saved matrix entries. -/
theorem tower_forward4_program_pair_bound :
    ∀ i j : Fin 110, i.val<j.val →
      ((towerForward4Blocks.map (fun b => towerBlockPairContribution b i j)).sum).natAbs≤98 := by
  intro i
  fin_cases i <;> decide +kernel

/-- In twice-symmetric convention the exact maximum is98,attained at(82,82).
Thus the mathematical byte generator's symmetric maxQ is49. -/
theorem tower_forward4_program_twice_symmetric_maximum :
    (∀ i j : Fin 110,
      (if i=j then 2*(termsCompile (towerSourceProgramTerms towerForward4Blocks)).linear i
       else if i.val<j.val then (termsCompile (towerSourceProgramTerms towerForward4Blocks)).pair i j
       else (termsCompile (towerSourceProgramTerms towerForward4Blocks)).pair j i).natAbs≤98) ∧
    2*(termsCompile (towerSourceProgramTerms towerForward4Blocks)).linear 82=98 := by
  constructor
  · intro i j
    split_ifs with he ho
    · rw [Int.natAbs_mul]
      have h := tower_forward4_compiled_program_diagonal_bound i
      change 2*((termsCompile (towerSourceProgramTerms towerForward4Blocks)).linear i).natAbs≤98
      omega
    · rw [tower_program_pair_contributions _ _ _ ho]
      exact tower_forward4_program_pair_bound i j ho
    · have hne : i.val≠j.val := fun h => he (Fin.ext h)
      have hj : j.val<i.val := by omega
      rw [tower_program_pair_contributions _ _ _ hj]
      exact tower_forward4_program_pair_bound j i hj
  · rw [tower_forward4_compiled_program_diagonal_attained]
    decide +kernel

end CryptoQUBO
