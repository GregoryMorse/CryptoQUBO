module
public import CryptoQUBO.CurrentCnfCommonLoopInvariant
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCommonLoopFuel {K V : Type} [DecidableEq K] [DecidableEq V]
    (fuel : Nat) (rows : List V) (keysOf : V → List K)
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop)
    (countKeys : List Nat) : List (K × List V) × List V :=
  match fuel with
  | 0 => ([],rows)
  | fuel+1 => match cnfCommonPick countKeys state.2.2 with
    | none => ([],rows)
    | some (count,selected) =>
      let next := cnfCommonNext keysOf state active count selected
      let tail := cnfCommonLoopFuel fuel (cnfCommonResidual rows (state.1 selected)) keysOf
        next.1 next.2 (cnfCommonNextCountKeys keysOf state active countKeys count selected)
      ((selected,state.1 selected)::tail.1,tail.2)

theorem current_cnf_common_loop_fuel_complete {K V : Type}
    [DecidableEq K] [DecidableEq V]
    (fuel : Nat) (rows : List V) (keysOf : V → List K)
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop)
    (countKeys : List Nat) (hi : cnfCommonLoopInvariant rows keysOf state active countKeys)
    (hf : rows.length≤fuel) :
    (cnfCommonLoopFuel fuel rows keysOf state active countKeys).2=[] ∧
    ∀ value,value∈rows ↔ ∃ group∈(cnfCommonLoopFuel fuel rows keysOf state active countKeys).1,
      value∈group.2 := by
  induction fuel generalizing rows state active countKeys with
  | zero =>
    have he : rows=[] := List.length_eq_zero_iff.mp (by omega)
    simp [cnfCommonLoopFuel,he]
  | succ fuel ih =>
    cases hp : cnfCommonPick countKeys state.2.2 with
    | none =>
      have he := current_cnf_common_loop_pick_none rows keysOf state active countKeys hi hp
      simp [cnfCommonLoopFuel,hp,he]
    | some pair =>
      obtain ⟨count,selected⟩ := pair
      have hn := current_cnf_common_next_loop_invariant rows keysOf state active countKeys count selected hi hp
      have hlt := current_cnf_common_selected_group_progress rows keysOf state active countKeys count
        selected hi.1 hi.2.2.2.1 hp hi.2.1
      have hb : (cnfCommonResidual rows (state.1 selected)).length≤fuel := by omega
      have ht := ih (cnfCommonResidual rows (state.1 selected))
        (cnfCommonNext keysOf state active count selected).1
        (cnfCommonNext keysOf state active count selected).2
        (cnfCommonNextCountKeys keysOf state active countKeys count selected) hn hb
      have ha := (current_cnf_common_pick_active state active countKeys hi.2.2.2.1 hi.1 count selected hp).1
      simp only [cnfCommonLoopFuel,hp]
      refine ⟨ht.1,?_⟩
      intro value
      constructor
      · intro hv
        by_cases hg : value∈state.1 selected
        · exact ⟨(selected,state.1 selected),by simp,hg⟩
        · obtain ⟨group,hm,hv'⟩ := (ht.2 value).mp
            ((current_cnf_common_residual_member rows (state.1 selected) value).mpr ⟨hv,hg⟩)
          exact ⟨group,List.mem_cons_of_mem _ hm,hv'⟩
      · rintro ⟨group,hm,hv⟩
        rcases List.mem_cons.mp hm with he|hm
        · subst group; exact (hi.2.1.2 selected ha value hv).1
        · have hr := (ht.2 value).mpr ⟨group,hm,hv⟩
          exact ((current_cnf_common_residual_member rows (state.1 selected) value).mp hr).1

theorem current_cnf_common_loop_fuel_stable {K V : Type}
    [DecidableEq K] [DecidableEq V]
    (fuel extra : Nat) (rows : List V) (keysOf : V → List K)
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop)
    (countKeys : List Nat) (hi : cnfCommonLoopInvariant rows keysOf state active countKeys)
    (hf : rows.length≤fuel) :
    cnfCommonLoopFuel (fuel+extra) rows keysOf state active countKeys=
      cnfCommonLoopFuel fuel rows keysOf state active countKeys := by
  induction fuel generalizing rows state active countKeys with
  | zero =>
    have he : rows=[] := List.length_eq_zero_iff.mp (by omega)
    have hp := current_cnf_common_loop_empty_pick rows keysOf state active countKeys hi he
    cases extra <;> simp [cnfCommonLoopFuel,hp]
  | succ fuel ih =>
    cases hp : cnfCommonPick countKeys state.2.2 with
    | none => simp [Nat.succ_add,cnfCommonLoopFuel,hp]
    | some pair =>
      obtain ⟨count,selected⟩ := pair
      have hn := current_cnf_common_next_loop_invariant rows keysOf state active countKeys count selected hi hp
      have hlt := current_cnf_common_selected_group_progress rows keysOf state active countKeys count
        selected hi.1 hi.2.2.2.1 hp hi.2.1
      have hb : (cnfCommonResidual rows (state.1 selected)).length≤fuel := by omega
      have ht := ih (cnfCommonResidual rows (state.1 selected))
        (cnfCommonNext keysOf state active count selected).1
        (cnfCommonNext keysOf state active count selected).2
        (cnfCommonNextCountKeys keysOf state active countKeys count selected) hn hb
      simp only [Nat.succ_add,cnfCommonLoopFuel,hp]
      rw [ht]

def cnfCommonLoop {K V : Type} [DecidableEq K] [DecidableEq V]
    (rows : List V) (keysOf : V → List K)
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop)
    (countKeys : List Nat) : List (K × List V) :=
  (cnfCommonLoopFuel rows.length rows keysOf state active countKeys).1

theorem current_cnf_common_loop_coverage {K V : Type} [DecidableEq K] [DecidableEq V]
    (rows : List V) (keysOf : V → List K)
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop)
    (countKeys : List Nat) (hi : cnfCommonLoopInvariant rows keysOf state active countKeys) :
    ∀ value,value∈rows ↔ ∃ group∈cnfCommonLoop rows keysOf state active countKeys,value∈group.2 :=
  (current_cnf_common_loop_fuel_complete rows.length rows keysOf state active countKeys hi (by omega)).2

end CryptoQUBO
