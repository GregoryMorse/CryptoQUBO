module
public import CryptoQUBO.CurrentCnfNfReconstruction
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Exactly the new caller's `if 1 in covers: covers.add(0)`. -/
def cnfMaxSatExactCover (n : Nat) (j : Fin (cnfSourceAuxWidth n)) : Finset Nat :=
  if 1 ∈ pesCoverSeedSet n (cnfSourceAuxWidth n) j then
    insert 0 (pesCoverSeedSet n (cnfSourceAuxWidth n) j)
  else pesCoverSeedSet n (cnfSourceAuxWidth n) j

/-- Full count-domain identity, including the previously missing false clause. -/
theorem current_cnf_maxsat_exact_cover_selection (n p : Nat)
    (j : Fin (cnfSourceAuxWidth n)) :
    decide (p ∈ cnfMaxSatExactCover n j) = cnfProducerSelection n (max 1 p) j := by
  have hz : 0 ∉ pesCoverSeedSet n (cnfSourceAuxWidth n) j := by
    simp [pesCoverSeedSet]
  by_cases hp : p = 0
  · subst p
    by_cases h1 : 1 ∈ pesCoverSeedSet n (cnfSourceAuxWidth n) j <;>
      simp [cnfMaxSatExactCover, cnfProducerSelection, h1, hz]
  · have hm : max 1 p = p := Nat.max_eq_right (by omega)
    by_cases h1 : 1 ∈ pesCoverSeedSet n (cnfSourceAuxWidth n) j <;>
      simp [cnfMaxSatExactCover, cnfProducerSelection, h1, hm, hp]

/-- The same returned coefficients attain exact unit cost even on false clauses. -/
theorem current_cnf_maxsat_exact_selection_unit_cost (n p : Nat)
    (hn : 2 ≤ n) (hp : p ≤ n) :
    cnfProducerActualEnergy n p (cnfProducerSelection n (max 1 p)) =
      if p = 0 then 1 else 0 := by
  by_cases hz : p = 0
  · subst p
    simpa using current_cnf_return_false_unit_witness n hn
  · have hm : max 1 p = p := Nat.max_eq_right (by omega)
    simp only [hz, ↓reduceIte, hm]
    exact current_cnf_return_selection_zero n p hn (by omega) hp

/-- Bind the literal Python count-tag metadata to the exact producer witness. -/
theorem current_cnf_maxsat_exact_metadata_selection {n : Nat}
    (flags : Assignment n) (wires : Fin n → String) (original : String → Bool)
    (j : Fin (cnfSourceAuxWidth n)) :
    pesCallerCountReconstruct
      ⟨List.ofFn (fun i => (flags i, wires i)), 1, cnfMaxSatExactCover n j⟩ original =
      cnfProducerSelection n
        (max 1 (population n (fun i => Bool.xor (original (wires i)) (flags i)))) j := by
  rw [pesCallerCountReconstruct, current_pes_reconstruction_count_population]
  exact current_cnf_maxsat_exact_cover_selection n _ j

end CryptoQUBO
