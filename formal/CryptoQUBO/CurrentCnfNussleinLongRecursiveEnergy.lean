module
public import CryptoQUBO.CurrentCnfNussleinLongCoveredWitness
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_long_recursive_energy_lower {N : Nat} (names : Fin N ↪o String)
    (base fuel n : Nat) (flags : Assignment n) (keys : Fin n → Nat) (initial : CnfNussleinLongState)
    (hb : ∀ i,keys i≤base+initial.1)
    (hi : ∀ i,(initial.2.2.1 (keys i)).getD ""∈initial.2.1)
    (hc : ∀ name∈(cnfNussleinLongRecursiveState base fuel n flags keys initial).1.2.1,∃ k,names k=name)
    (x : String → Bool) :
    pesNamedFiniteEnergy names initial.2.2.2.2 x+cnfNussleinLongNamedClauseCost flags keys initial x≤
      pesNamedFiniteEnergy names (cnfNussleinLongRecursiveState base fuel n flags keys initial).1.2.2.2.2 x+
        cnfNussleinLongTerminalCost (cnfNussleinLongRecursiveState base fuel n flags keys initial).2
          (cnfNussleinLongRecursiveState base fuel n flags keys initial).1 x := by
  induction fuel generalizing n initial with
  | zero =>
    simp only [cnfNussleinLongRecursiveState,current_cnf_nusslein_long_terminal_ofFn]
    exact le_refl _
  | succ fuel ih =>
    by_cases h : n≤3
    · simp only [cnfNussleinLongRecursiveState,h,↓reduceIte,current_cnf_nusslein_long_terminal_ofFn]
      exact le_refl _
    · simp only [cnfNussleinLongRecursiveState,h,↓reduceIte] at hc ⊢
      have hs : ∀ name∈(cnfNussleinLongStateStep base flags keys initial).2.1,∃ k,names k=name :=
        fun name hn => hc name (current_cnf_nusslein_long_recursive_used base fuel _ _ _ _ name hn)
      have ht := ih _ _ _ _ (current_cnf_nusslein_long_replacement_bound base flags keys initial)
        (current_cnf_nusslein_long_replacement_reserved base flags keys initial) hc
      rw [current_cnf_nusslein_long_covered_step_energy names base flags keys initial hb hi hs x,
        current_cnf_nusslein_long_replacement_cost] at ht
      have hl := current_cnf_nusslein_long_step_lower
        (fun i => Bool.xor (x ((initial.2.2.1 (keys i)).getD "")) (flags i))
        (x ∘ cnfNussleinLongAux initial.2.1 initial.1 (cnfNussleinLongWidth n))
      change _+cnfNussleinLongClauseCost _≤_
      omega

theorem current_cnf_nusslein_long_named_cost_frame {n : Nat} (flags : Assignment n)
    (keys : Fin n → Nat) (initial : CnfNussleinLongState)
    (hi : ∀ i,(initial.2.2.1 (keys i)).getD ""∈initial.2.1)
    (x original : String → Bool) (hx : ∀ name∈initial.2.1,x name=original name) :
    cnfNussleinLongNamedClauseCost flags keys initial x=cnfNussleinLongNamedClauseCost flags keys initial original := by
  unfold cnfNussleinLongNamedClauseCost
  congr 1
  funext i
  rw [hx _ (hi i)]

theorem current_cnf_nusslein_long_recursive_fixed_lower {N : Nat} (names : Fin N ↪o String)
    (base fuel n : Nat) (flags : Assignment n) (keys : Fin n → Nat) (initial : CnfNussleinLongState)
    (hw : cnfNussleinLongWellFormed base initial) (hb : ∀ i,keys i≤base+initial.1)
    (hi : ∀ i,(initial.2.2.1 (keys i)).getD ""∈initial.2.1)
    (hc : ∀ name∈(cnfNussleinLongRecursiveState base fuel n flags keys initial).1.2.1,∃ k,names k=name)
    (original x : String → Bool) (hx : ∀ name∈initial.2.1,x name=original name) :
    pesNamedFiniteEnergy names initial.2.2.2.2 original+cnfNussleinLongNamedClauseCost flags keys initial original≤
      pesNamedFiniteEnergy names (cnfNussleinLongRecursiveState base fuel n flags keys initial).1.2.2.2.2 x+
        cnfNussleinLongTerminalCost (cnfNussleinLongRecursiveState base fuel n flags keys initial).2
          (cnfNussleinLongRecursiveState base fuel n flags keys initial).1 x := by
  have h := current_cnf_nusslein_long_recursive_energy_lower names base fuel n flags keys initial hb hi hc x
  rwa [current_pes_named_initial_energy_frame names initial.2.2.2.2 initial.2.1 x original hw.2.2.2 hx,
    current_cnf_nusslein_long_named_cost_frame flags keys initial hi x original hx] at h

end CryptoQUBO
