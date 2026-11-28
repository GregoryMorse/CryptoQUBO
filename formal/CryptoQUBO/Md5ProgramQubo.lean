module
public import CryptoQUBO.Md5RunQubo
public import CryptoQUBO.Md5SourceProgramBridge
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- The accepted phase invariant supplies every per-operation shift bound. -/
theorem md5_phase_correct_shift_bounds (phase : Md5Phase) (ops : List Md5Operation)
    (hp : md5PhaseCorrect phase ops) : ∀ op ∈ ops, op.shift < 32 := by
  induction ops generalizing phase with
  | nil => intro op h; cases h
  | cons op ops ih =>
    obtain ⟨_, hs, ht⟩ := hp
    intro q hq
    rcases List.mem_cons.mp hq with he | htail
    · subst q; exact hs
    · exact ih (md5NextPhase phase) ht q htail

set_option linter.defProp false in
def md5ProgramShiftBounds : ∀ op ∈ md5PythonProgram, op.shift < 32 :=
  md5_phase_correct_shift_bounds .abcd md5PythonProgram md5_python_program_phases

/-- The literal64-operation QUBO has exactly the independent reference-run zero
set,for both block layouts. Constants and phases are reused from accepted proofs. -/
theorem md5_program_qubo_encodes (b6 : Bool) {P : Nat}
    (a b c d : Fin 32 → Fin P) (message : Fin 16 → Fin 32 → Fin P)
    (oa ob oc od : Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P)
      (s : Assignment (md5RunConstraint b6 md5PythonProgram md5ProgramShiftBounds
        a b c d message oa ob oc od).auxiliaryCount) =>
        (md5RunConstraint b6 md5PythonProgram md5ProgramShiftBounds
          a b c d message oa ob oc od).qubo.eval (joinAssignment x s))
      (fun x => md5RunRegisters x oa ob oc od =
        md5ReferenceRun (md5RunMessage x message) md5RFCProgram (md5RunRegisters x a b c d)) := by
  have he := md5_run_qubo_encodes b6 md5PythonProgram md5ProgramShiftBounds a b c d message oa ob oc od
  exact ⟨he.nonnegative, fun x => (he.zero_iff x).trans (by rw [md5_python_all_rounds])⟩

/-- Actual compiled64-step constraint,ready for feed-forward/block composition. -/
def md5ProgramConstraint {P : Nat} (b6 : Bool)
    (a b c d : Fin 32 → Fin P) (message : Fin 16 → Fin 32 → Fin P)
    (oa ob oc od : Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := (md5RunConstraint b6 md5PythonProgram md5ProgramShiftBounds
    a b c d message oa ob oc od).auxiliaryCount
  qubo := (md5RunConstraint b6 md5PythonProgram md5ProgramShiftBounds
    a b c d message oa ob oc od).qubo
  relation := fun x => md5RunRegisters x oa ob oc od =
    md5ReferenceRun (md5RunMessage x message) md5RFCProgram (md5RunRegisters x a b c d)
  certificate := md5_program_qubo_encodes b6 a b c d message oa ob oc od

end CryptoQUBO
