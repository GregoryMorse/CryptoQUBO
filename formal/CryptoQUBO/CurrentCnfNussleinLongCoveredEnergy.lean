module
public import CryptoQUBO.CurrentCnfNussleinLongRecursiveState
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_long_covered_energy {n N : Nat} (names : Fin N ↪o String)
    (flags : Assignment n) (inputs : Fin n → String) (aux : Fin (cnfNussleinLongWidth n) → String)
    (hi : ∀ i,∃ k,names k=inputs i) (ha : ∀ j,∃ k,names k=aux j)
    (initial : PesNamedSparseState String) (x : String → Bool) :
    pesNamedFiniteEnergy names (cnfNussleinLongPhysicalRun flags inputs aux initial) x=
      pesNamedFiniteEnergy names initial x+
        cnfNussleinLongSquare (fun i => Bool.xor (x (inputs i)) (flags i)) (x ∘ aux) := by
  classical
  let ii := fun i => Classical.choose (hi i)
  let aa := fun j => Classical.choose (ha j)
  have hI : names ∘ ii=inputs := by funext i;exact Classical.choose_spec (hi i)
  have hA : names ∘ aa=aux := by funext j;exact Classical.choose_spec (ha j)
  have h := current_cnf_nusslein_long_physical_energy names flags ii aa initial x
  simpa only [←Function.comp_apply (f:=names),hI,hA,Function.comp_assoc] using h

def cnfNussleinLongNamedClauseCost {n : Nat} (flags : Assignment n) (keys : Fin n → Nat)
    (state : CnfNussleinLongState) (x : String → Bool) : Int :=
  cnfNussleinLongClauseCost (fun i => Bool.xor (x ((state.2.2.1 (keys i)).getD "")) (flags i))

def cnfNussleinLongTerminalCost (row : List (Bool × Nat)) (state : CnfNussleinLongState)
    (x : String → Bool) : Int :=
  if row.any (fun lit => Bool.xor (x ((state.2.2.1 lit.2).getD "")) lit.1) then 0 else 1

theorem current_cnf_nusslein_long_terminal_ofFn {n : Nat} (flags : Assignment n)
    (keys : Fin n → Nat) (state : CnfNussleinLongState) (x : String → Bool) :
    cnfNussleinLongTerminalCost (List.ofFn (fun i => (flags i,keys i))) state x=
      cnfNussleinLongNamedClauseCost flags keys state x := by
  have h : (List.ofFn (fun i => (flags i,keys i))).any
      (fun lit => Bool.xor (x ((state.2.2.1 lit.2).getD "")) lit.1)=
        disjunction n (fun i => Bool.xor (x ((state.2.2.1 (keys i)).getD "")) (flags i)) := by
    induction n with
    | zero => rfl
    | succ n ih =>
      simp only [List.ofFn_succ,List.any_cons,disjunction]
      rw [ih]
  simp only [cnfNussleinLongTerminalCost,cnfNussleinLongNamedClauseCost,cnfNussleinLongClauseCost,h]

theorem current_cnf_nusslein_long_covered_step_energy {n N : Nat} (names : Fin N ↪o String)
    (base : Nat) (flags : Assignment n) (keys : Fin n → Nat) (initial : CnfNussleinLongState)
    (hb : ∀ i,keys i≤base+initial.1)
    (hi : ∀ i,(initial.2.2.1 (keys i)).getD ""∈initial.2.1)
    (hc : ∀ name∈(cnfNussleinLongStateStep base flags keys initial).2.1,∃ k,names k=name)
    (x : String → Bool) :
    pesNamedFiniteEnergy names (cnfNussleinLongStateStep base flags keys initial).2.2.2.2 x=
      pesNamedFiniteEnergy names initial.2.2.2.2 x+
        cnfNussleinLongSquare
          (fun i => Bool.xor (x ((initial.2.2.1 (keys i)).getD "")) (flags i))
          (x ∘ cnfNussleinLongAux initial.2.1 initial.1 (cnfNussleinLongWidth n)) := by
  have hI : ∀ i,∃ k,names k=(initial.2.2.1 (keys i)).getD "" :=
    fun i => hc _ (current_cnf_nusslein_long_used_mono base flags keys initial _ (hi i))
  have hA : ∀ j,∃ k,names k=cnfNussleinLongAux initial.2.1 initial.1 (cnfNussleinLongWidth n) j :=
    fun j => hc _ (current_cnf_nusslein_long_aux_reserved base flags keys initial j)
  rw [current_cnf_nusslein_long_state_snapshot base flags keys initial hb]
  exact current_cnf_nusslein_long_covered_energy names flags _ _ hI hA _ x

theorem current_cnf_nusslein_long_replacement_cost {n : Nat} (base : Nat) (flags : Assignment n)
    (keys : Fin n → Nat) (initial : CnfNussleinLongState) (x : String → Bool) :
    cnfNussleinLongNamedClauseCost (fun _ => false) (cnfNussleinLongReplacementKeys base initial.1 n)
      (cnfNussleinLongStateStep base flags keys initial) x=
        cnfNussleinLongClauseCost (x ∘ cnfNussleinLongAux initial.2.1 initial.1 (cnfNussleinLongWidth n)) := by
  unfold cnfNussleinLongNamedClauseCost
  congr 1
  funext j
  rw [cnfNussleinLongReplacementKeys,current_cnf_nusslein_long_state_numeric]
  simp only [Option.getD_some,Bool.xor_false,Function.comp_apply]

end CryptoQUBO
