module
public import CryptoQUBO.CurrentCnfCommonAuxPacket
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCommonAuxTruth (kind : Fin 8) (a b c : Bool) : Bool :=
  match kind.val with
  | 0 => a || b || c
  | 1 => a || b || !c
  | 2 => a || !b || c
  | 3 => !a || b || c
  | 4 => a || !b || !c
  | 5 => !a || b || !c
  | 6 => !a || !b || c
  | _ => !a || !b || !c

def cnfCommonAuxSub (column : Fin 10) (a b : Bool) : Bool :=
  match column.val with
  | 0 => a && b
  | 1 => !(a && b)
  | 2 => a || b
  | 3 => !(a || b)
  | 4 => xor a b
  | 5 => !(xor a b)
  | 6 => a && !b
  | 7 => !a || b
  | 8 => !a && b
  | _ => a || !b

-- Materialized original SciPy fallback outputs; None is retained verbatim.
def cnfCommonAuxSourcePacket (kind : Fin 8) (column : Fin 10) : Option (Fin 11 → Int) :=
  match kind.val,column.val with
  | 0,0 => some ![-1,-1,-1,1,1,1,-1,-1,-1,2,1]
  | 0,1 => some ![-2,-2,-2,1,1,1,1,1,1,-2,3]
  | 0,2 => some ![0,0,-1,1,0,0,-1,-1,1,0,1]
  | 0,3 => some ![-1,-1,0,1,0,0,1,1,-1,0,1]
  | 0,6 => some ![0,-1,-1,0,0,1,-1,1,1,0,1]
  | 0,7 => some ![-1,0,0,0,0,1,1,-1,-1,0,1]
  | 0,8 => some ![-1,0,-1,0,1,0,1,-1,1,0,1]
  | 0,9 => some ![0,-1,0,0,1,0,-1,1,-1,0,1]
  | 1,0 => some ![0,0,1,1,-1,-1,-1,-1,1,1,0]
  | 1,1 => some ![-1,-1,2,1,-1,-1,1,1,-1,-1,1]
  | 1,2 => some ![0,0,1,1,0,0,-1,-1,-1,1,0]
  | 1,3 => some ![-1,-1,0,1,0,0,1,1,1,-1,1]
  | 1,6 => some ![0,0,1,0,0,-1,-1,1,-1,1,0]
  | 1,7 => some ![-1,1,0,0,0,-1,1,-1,1,-1,1]
  | 1,8 => some ![0,0,1,0,-1,0,1,-1,-1,1,0]
  | 1,9 => some ![1,-1,0,0,-1,0,-1,1,1,-1,1]
  | 2,0 => some ![0,1,0,0,0,-1,-1,-1,1,1,0]
  | 2,1 => some ![-1,0,1,0,0,-1,1,1,-1,-1,1]
  | 2,2 => some ![0,1,0,0,1,0,-1,-1,-1,1,0]
  | 2,3 => some ![-1,0,-1,0,1,0,1,1,1,-1,1]
  | 2,6 => some ![0,1,0,-1,1,-1,-1,1,-1,1,0]
  | 2,7 => some ![-2,2,-1,-1,1,-1,2,-1,1,-2,2]
  | 2,8 => some ![0,1,0,-1,0,0,1,-1,-1,1,0]
  | 2,9 => some ![1,0,-1,-1,0,0,-1,1,1,-1,1]
  | 3,0 => some ![1,0,0,0,-1,0,-1,-1,1,1,0]
  | 3,1 => some ![0,-1,1,0,-1,0,1,1,-1,-1,1]
  | 3,2 => some ![1,0,0,0,0,1,-1,-1,-1,1,0]
  | 3,3 => some ![0,-1,-1,0,0,1,1,1,1,-1,1]
  | 3,6 => some ![1,0,0,-1,0,0,-1,1,-1,1,0]
  | 3,7 => some ![0,1,-1,-1,0,0,1,-1,1,-1,1]
  | 3,8 => some ![1,0,0,-1,-1,1,1,-1,-1,1,0]
  | 3,9 => some ![2,-2,-1,-1,-1,1,-1,2,1,-2,2]
  | 4,0 => some ![0,0,0,0,0,1,-1,-1,-1,2,0]
  | 4,1 => some ![-1,-1,-1,0,0,1,1,1,1,-2,2]
  | 4,2 => some ![1,1,0,0,-1,0,-1,-1,1,0,0]
  | 4,3 => some ![0,0,1,0,-1,0,1,1,-1,0,0]
  | 4,6 => some ![1,0,0,-1,-1,1,-1,1,1,0,0]
  | 4,7 => some ![0,1,1,-1,-1,1,1,-1,-1,0,0]
  | 4,8 => some ![0,1,0,-1,0,0,1,-1,1,0,0]
  | 4,9 => some ![1,0,1,-1,0,0,-1,1,-1,0,0]
  | 5,0 => some ![0,0,0,0,1,0,-1,-1,-1,2,0]
  | 5,1 => some ![-1,-1,-1,0,1,0,1,1,1,-2,2]
  | 5,2 => some ![1,1,0,0,0,-1,-1,-1,1,0,0]
  | 5,3 => some ![0,0,1,0,0,-1,1,1,-1,0,0]
  | 5,6 => some ![1,0,0,-1,0,0,-1,1,1,0,0]
  | 5,7 => some ![0,1,1,-1,0,0,1,-1,-1,0,0]
  | 5,8 => some ![0,1,0,-1,1,-1,1,-1,1,0,0]
  | 5,9 => some ![1,0,1,-1,1,-1,-1,1,-1,0,0]
  | 6,0 => some ![0,0,0,1,0,0,-1,-1,-1,2,0]
  | 6,1 => some ![-1,-1,-1,1,0,0,1,1,1,-2,2]
  | 6,2 => some ![1,1,0,1,-1,-1,-1,-1,1,0,0]
  | 6,3 => some ![0,0,1,1,-1,-1,1,1,-1,0,0]
  | 6,6 => some ![1,0,0,0,-1,0,-1,1,1,0,0]
  | 6,7 => some ![0,1,1,0,-1,0,1,-1,-1,0,0]
  | 6,8 => some ![0,1,0,0,0,-1,1,-1,1,0,0]
  | 6,9 => some ![1,0,1,0,0,-1,-1,1,-1,0,0]
  | 7,0 => some ![0,0,0,1,0,0,-1,-1,1,1,0]
  | 7,1 => some ![-1,-1,1,1,0,0,1,1,-1,-1,1]
  | 7,2 => some ![0,0,0,1,1,1,-1,-1,-1,1,0]
  | 7,3 => some ![-1,-1,-1,1,1,1,1,1,1,-1,1]
  | 7,6 => some ![0,0,0,0,1,0,-1,1,-1,1,0]
  | 7,7 => some ![-1,1,-1,0,1,0,1,-1,1,-1,1]
  | 7,8 => some ![0,0,0,0,0,1,1,-1,-1,1,0]
  | 7,9 => some ![1,-1,-1,0,0,1,-1,1,1,-1,1]
  | _,_ => none

def cnfCommonAuxSourceValid (kind : Fin 8) (column : Fin 10) : Bool :=
  match cnfCommonAuxSourcePacket kind column with
  | none => true
  | some q => cnfCommonAuxGuard q (cnfCommonAuxTruth kind) (cnfCommonAuxSub column)

set_option maxRecDepth 10000 in
set_option maxHeartbeats 4000000 in
theorem current_cnf_common_aux_source_checked (kind : Fin 8) (column : Fin 10) :
    cnfCommonAuxSourceValid kind column=true := by
  have h : ∀ k : Fin 8,∀ j : Fin 10,cnfCommonAuxSourceValid k j=true := by decide
  exact h kind column

theorem current_cnf_common_aux_source_feasible (kind : Fin 8) (column : Fin 10)
    (q : Fin 11 → Int) (h : cnfCommonAuxSourcePacket kind column=some q) :
    cnfCommonAuxFeasible q (cnfCommonAuxTruth kind) (cnfCommonAuxSub column) := by
  have hg := current_cnf_common_aux_source_checked kind column
  simp only [cnfCommonAuxSourceValid,h] at hg
  exact (current_cnf_common_aux_guard_exact q _ _).mp hg

theorem current_cnf_common_aux_source_available (kind : Fin 8) :
    (cnfCommonAuxSourcePacket kind 0).isSome=true := by
  have h : ∀ k : Fin 8,(cnfCommonAuxSourcePacket k 0).isSome=true := by decide
  exact h kind

theorem current_cnf_common_aux_source_common_column (kinds : List (Fin 8)) :
    ∃ column : Fin 10,∀ kind∈kinds,∃ q,cnfCommonAuxSourcePacket kind column=some q := by
  refine ⟨0,?_⟩
  intro kind _
  have h := current_cnf_common_aux_source_available kind
  cases hp : cnfCommonAuxSourcePacket kind 0 with
  | none => simp [hp] at h
  | some q => exact ⟨q,rfl⟩

end CryptoQUBO
