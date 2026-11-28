module
public import CryptoQUBO.CurrentCnfGroupEmission
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfPacketRowCheck (mask : TernaryMask) (coeff : Fin 7 → Int) (a b c : Bool) : Bool :=
  if ternaryTruth mask a b c then decide (cnfGroupPacketEnergy coeff a b c=0)
  else decide (1≤cnfGroupPacketEnergy coeff a b c)

def cnfPacketGuard (mask : TernaryMask) (coeff : Fin 7 → Int) : Bool :=
  [false,true].all (fun a => [false,true].all (fun b =>
    [false,true].all (fun c => cnfPacketRowCheck mask coeff a b c)))

def cnfPacketValidate (mask : TernaryMask) (coeff : Fin 7 → Int) : Option (Fin 7 → Int) :=
  if cnfPacketGuard mask coeff then some coeff else none

theorem current_cnf_packet_row_check (mask : TernaryMask) (coeff : Fin 7 → Int) (a b c : Bool) :
    cnfPacketRowCheck mask coeff a b c=true ↔
      if ternaryTruth mask a b c then cnfGroupPacketEnergy coeff a b c=0
      else 1≤cnfGroupPacketEnergy coeff a b c := by
  cases h : ternaryTruth mask a b c <;> simp [cnfPacketRowCheck,h]

theorem current_cnf_packet_guard_exact (mask : TernaryMask) (coeff : Fin 7 → Int) :
    cnfPacketGuard mask coeff=true ↔ cnfGroupPacketFeasible coeff mask := by
  simp only [cnfPacketGuard,List.all_eq_true,current_cnf_packet_row_check,cnfGroupPacketFeasible]
  constructor
  · intro h a b c
    exact h a (by cases a <;> simp) b (by cases b <;> simp) c (by cases c <;> simp)
  · intro h a _ b _ c _; exact h a b c

theorem current_cnf_packet_validate_exact (mask : TernaryMask) (coeff out : Fin 7 → Int) :
    cnfPacketValidate mask coeff=some out ↔ coeff=out ∧ cnfGroupPacketFeasible coeff mask := by
  unfold cnfPacketValidate
  split <;> rename_i h
  · have hf := (current_cnf_packet_guard_exact mask coeff).mp h
    simp [hf]
  · have hf : ¬cnfGroupPacketFeasible coeff mask := by
      intro hf; exact h ((current_cnf_packet_guard_exact mask coeff).mpr hf)
    simp [hf]

theorem current_cnf_packet_validate_none (mask : TernaryMask) (coeff : Fin 7 → Int) :
    cnfPacketValidate mask coeff=none ↔ ¬cnfGroupPacketFeasible coeff mask := by
  simp only [cnfPacketValidate]
  split <;> rename_i h
  · have hf := (current_cnf_packet_guard_exact mask coeff).mp h
    simp [hf]
  · have hf : ¬cnfGroupPacketFeasible coeff mask := by
      intro hf; exact h ((current_cnf_packet_guard_exact mask coeff).mpr hf)
    simp [hf]

theorem current_cnf_packet_checked_sparse {N : Nat} (names : Fin N ↪o String)
    (wires : Fin 3 → Fin N) (coeff out : Fin 7 → Int) (rows : List (List (Bool × Fin 3)))
    (h : cnfPacketValidate (cnfGroupMask rows) coeff=some out)
    (initial : PesNamedSparseState String) (x : String → Bool) :
    let final := pesNamedEmissionEventRun initial
      (cnfGroupPacketEvents out (names (wires 0)) (names (wires 1)) (names (wires 2)))
    0≤pesNamedFiniteEnergy names final x-pesNamedFiniteEnergy names initial x ∧
      (pesNamedFiniteEnergy names final x=pesNamedFiniteEnergy names initial x ↔
        ∀ C∈rows,CnfSourceClause (C.map (fun p => (p.1,names (wires p.2)))) x) := by
  obtain ⟨rfl,hf⟩ := (current_cnf_packet_validate_exact _ _ _).mp h
  exact current_cnf_group_sparse_clauses names wires coeff rows hf initial x

end CryptoQUBO
