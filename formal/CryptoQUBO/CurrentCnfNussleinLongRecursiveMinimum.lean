module
public import CryptoQUBO.CurrentCnfNussleinLongRecursiveEnergy
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_long_recursive_witness {N : Nat} (names : Fin N ↪o String)
    (base fuel n : Nat) (flags : Assignment n) (keys : Fin n → Nat) (initial : CnfNussleinLongState)
    (hw : cnfNussleinLongWellFormed base initial) (hb : ∀ i,keys i≤base+initial.1)
    (hi : ∀ i,(initial.2.2.1 (keys i)).getD ""∈initial.2.1)
    (hc : ∀ name∈(cnfNussleinLongRecursiveState base fuel n flags keys initial).1.2.1,∃ k,names k=name)
    (original : String → Bool) (hm : cnfNussleinLongMetadataConsistent initial.2.2.2.1 original) :
    ∃ x : String → Bool,(∀ name∈initial.2.1,x name=original name) ∧
      pesNamedFiniteEnergy names (cnfNussleinLongRecursiveState base fuel n flags keys initial).1.2.2.2.2 x+
        cnfNussleinLongTerminalCost (cnfNussleinLongRecursiveState base fuel n flags keys initial).2
          (cnfNussleinLongRecursiveState base fuel n flags keys initial).1 x=
        pesNamedFiniteEnergy names initial.2.2.2.2 original+cnfNussleinLongNamedClauseCost flags keys initial original ∧
      cnfNussleinLongMetadataConsistent (cnfNussleinLongRecursiveState base fuel n flags keys initial).1.2.2.2.1 x := by
  induction fuel generalizing n initial original with
  | zero =>
    refine ⟨original,fun _ _ => rfl,?_,hm⟩
    simp only [cnfNussleinLongRecursiveState,current_cnf_nusslein_long_terminal_ofFn]
  | succ fuel ih =>
    by_cases h : n≤3
    · refine ⟨original,fun _ _ => rfl,?_,?_⟩
      · simp only [cnfNussleinLongRecursiveState,h,↓reduceIte,current_cnf_nusslein_long_terminal_ofFn]
      · simpa only [cnfNussleinLongRecursiveState,h,↓reduceIte] using hm
    · simp only [cnfNussleinLongRecursiveState,h,↓reduceIte] at hc ⊢
      have hs : ∀ name∈(cnfNussleinLongStateStep base flags keys initial).2.1,∃ k,names k=name :=
        fun name hn => hc name (current_cnf_nusslein_long_recursive_used base fuel _ _ _ _ name hn)
      obtain ⟨y,hy,hE,hC,hM⟩ := current_cnf_nusslein_long_covered_step_witness names base flags keys initial hw hb hi hs original hm
      obtain ⟨x,hx,hT,hF⟩ := ih _ _ _ _
        (current_cnf_nusslein_long_step_well_formed base flags keys initial hw hb hi)
        (current_cnf_nusslein_long_replacement_bound base flags keys initial)
        (current_cnf_nusslein_long_replacement_reserved base flags keys initial) hc y hM
      refine ⟨x,?_,?_,hF⟩
      · intro name hn
        rw [hx name (current_cnf_nusslein_long_used_mono base flags keys initial name hn),hy name hn]
      · rw [hT,hE,hC]

theorem current_cnf_nusslein_long_recursive_minimum {N : Nat} (names : Fin N ↪o String)
    (base n : Nat) (flags : Assignment n) (keys : Fin n → Nat) (initial : CnfNussleinLongState)
    (hw : cnfNussleinLongWellFormed base initial) (hb : ∀ i,keys i≤base+initial.1)
    (hi : ∀ i,(initial.2.2.1 (keys i)).getD ""∈initial.2.1)
    (hc : ∀ name∈(cnfNussleinLongRecursiveState base n n flags keys initial).1.2.1,∃ k,names k=name)
    (original : String → Bool) (hm : cnfNussleinLongMetadataConsistent initial.2.2.2.1 original) :
    (cnfNussleinLongRecursiveState base n n flags keys initial).2.length≤3 ∧
    (∀ x : String → Bool,(∀ name∈initial.2.1,x name=original name) →
      pesNamedFiniteEnergy names initial.2.2.2.2 original+cnfNussleinLongNamedClauseCost flags keys initial original≤
        pesNamedFiniteEnergy names (cnfNussleinLongRecursiveState base n n flags keys initial).1.2.2.2.2 x+
          cnfNussleinLongTerminalCost (cnfNussleinLongRecursiveState base n n flags keys initial).2
            (cnfNussleinLongRecursiveState base n n flags keys initial).1 x) ∧
    (∃ x : String → Bool,(∀ name∈initial.2.1,x name=original name) ∧
      pesNamedFiniteEnergy names (cnfNussleinLongRecursiveState base n n flags keys initial).1.2.2.2.2 x+
        cnfNussleinLongTerminalCost (cnfNussleinLongRecursiveState base n n flags keys initial).2
          (cnfNussleinLongRecursiveState base n n flags keys initial).1 x=
        pesNamedFiniteEnergy names initial.2.2.2.2 original+cnfNussleinLongNamedClauseCost flags keys initial original ∧
      cnfNussleinLongMetadataConsistent (cnfNussleinLongRecursiveState base n n flags keys initial).1.2.2.2.1 x) := by
  exact ⟨current_cnf_nusslein_long_recursive_terminal base n n flags keys initial (le_refl _),
    fun x hx => current_cnf_nusslein_long_recursive_fixed_lower names base n n flags keys initial hw hb hi hc original x hx,
    current_cnf_nusslein_long_recursive_witness names base n n flags keys initial hw hb hi hc original hm⟩

end CryptoQUBO
