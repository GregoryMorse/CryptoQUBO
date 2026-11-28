module
public import CryptoQUBO.CurrentWffAndOrExecution
public import Mathlib.Tactic.FinCases
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Slot1 is the output,2 the left input,3 the right input. This complete table
-- is projected from all16 actual final wff_to_cnf source dispatch branches.
def currentWffOpcodeRows (code : Fin 16) : List (List Int) :=
  match code.val with
  | 0 => [[-1]]
  | 1 => [[1]]
  | 2 => [[2, -1], [-2, 1]]
  | 3 => [[2, 1], [-2, -1]]
  | 4 => [[3, -1], [-3, 1]]
  | 5 => [[3, 1], [-3, -1]]
  | 6 => [[2, -1], [3, -1], [-2, -3, 1]]
  | 7 => [[2, 1], [3, 1], [-2, -3, -1]]
  | 8 => [[-2, 1], [-3, 1], [2, 3, -1]]
  | 9 => [[-2, -1], [-3, -1], [2, 3, 1]]
  | 10 => [[2, -1], [-3, -1], [-2, 3, 1]]
  | 11 => [[2, 1], [-3, 1], [-2, 3, -1]]
  | 12 => [[-2, -1], [3, -1], [2, -3, 1]]
  | 13 => [[-2, 1], [3, 1], [2, -3, -1]]
  | 14 => [[2, -3, -1], [-2, 3, -1], [-2, -3, 1], [2, 3, 1]]
  | 15 => [[-2, 3, 1], [2, -3, 1], [2, 3, -1], [-2, -3, -1]]
  | _ => []

def currentWffOpcodeValue (code : Fin 16) (a b : Bool) : Bool :=
  match code.val with
  | 0 => false
  | 1 => true
  | 2 => a
  | 3 => !a
  | 4 => b
  | 5 => !b
  | 6 => currentWffBinaryValue .conjunction a b
  | 7 => currentWffBinaryValue .nand a b
  | 8 => currentWffBinaryValue .disjunction a b
  | 9 => currentWffBinaryValue .nor a b
  | 10 => currentWffBinaryValue .nimply a b
  | 11 => currentWffBinaryValue .imply a b
  | 12 => currentWffBinaryValue .cnimply a b
  | 13 => currentWffBinaryValue .cimply a b
  | 14 => currentWffBinaryValue .xnor a b
  | 15 => currentWffBinaryValue .parity a b
  | _ => false

def currentWffSlotLiteral (out a b : Bool) : Int → Bool
  | 1 => out
  | -1 => !out
  | 2 => a
  | -2 => !a
  | 3 => b
  | -3 => !b
  | _ => false

def currentWffOpcodeCnf (code : Fin 16) (out a b : Bool) : Bool :=
  (currentWffOpcodeRows code).all (fun row => row.any (currentWffSlotLiteral out a b))

-- Every actual source row, including the six constant/selector cases, not just
-- the ten smart-constructor opcodes. Inputs may be equal, aliased or constants.
theorem current_wff_opcode_cnf_exact (code : Fin 16) (out a b : Bool) :
    currentWffOpcodeCnf code out a b = (out == currentWffOpcodeValue code a b) := by
  fin_cases code <;> cases out <;> cases a <;> cases b <;> decide

theorem current_wff_opcode_cnf_relation (code : Fin 16) (out a b : Bool) :
    currentWffOpcodeCnf code out a b = true ↔ out = currentWffOpcodeValue code a b := by
  rw [current_wff_opcode_cnf_exact]
  exact beq_iff_eq

theorem current_wff_opcode_cnf_extension (code : Fin 16) (a b : Bool) :
    currentWffOpcodeCnf code (currentWffOpcodeValue code a b) a b = true := by
  rw [current_wff_opcode_cnf_exact]
  exact beq_self_eq_true _

end CryptoQUBO
