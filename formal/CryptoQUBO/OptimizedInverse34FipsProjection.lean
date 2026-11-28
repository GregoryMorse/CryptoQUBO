module
public import CryptoQUBO.OptimizedInverse34OutputBridge
public import CryptoQUBO.OptimizedInverse34SourceContract
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 100000
set_option maxHeartbeats 80000000
namespace CryptoQUBO

def optimizedInverse34SourceInputAssignment (z : Assignment 141) : Assignment 8 :=
  fun i => z ⟨i.val,by omega⟩

def optimizedInverse34SourceOutputAssignment (z : Assignment 141) : Assignment 8 :=
  fun i => z ⟨8+i.val,by omega⟩

theorem optimized_inverse34_graph_input_indices :
    ∀ i : Fin 9,
      optimizedInverse34GraphPhysicalIndex (inputIndex 9 34 i)=
        if h : i.val<8 then some ⟨i.val,by omega⟩ else none := by
  decide

theorem optimized_inverse34_graph_initial_assignment (z : Assignment 141) :
    circuitInitialAssignment 9 34
      (xagDecodePhysicalAssignment optimizedInverse34GraphPhysicalIndex z)=
        joinAssignment (optimizedInverse34SourceInputAssignment z)
          (fun _ : Fin 1 => true) := by
  funext i
  simp only [circuitInitialAssignment,xagDecodePhysicalAssignment,
    optimized_inverse34_graph_input_indices,joinAssignment]
  by_cases h : i.val<8 <;>
    simp only [h,↓reduceDIte,optimizedInverse34SourceInputAssignment]

theorem optimized_inverse34_native_equations_fips (z : Assignment 141)
    (hgate : ∀ g ∈ optimizedInverse34LayoutGates,
      z g.output=(xagFactorParity g.left z && xagFactorParity g.right z))
    (hrows : ∀ i : Fin 8,
      affineEval (optimizedInverse34PhysicalSourceOutputAffineAt i) z=0) :
    optimizedInverse34SourceOutputAssignment z=
      aesMsbAssignment
        (aesReferenceInverseSbox (aesMsbByte (optimizedInverse34SourceInputAssignment z))) := by
  have hr := optimized_inverse34_native_gates_graph_relation z hgate
  have he := (xag_relation_iff_evaluation aesNist34InverseSupportCircuit _).mp hr
  rw [optimized_inverse34_graph_initial_assignment] at he
  have hp := optimized_inverse34_source_output_equations_graph z hrows
  funext i
  have hf := aes_nist34_inverse_support_graph_correct
    (aesMsbByte (optimizedInverse34SourceInputAssignment z)) i
  rw [aes_msb_assignment_byte,← he] at hf
  exact (hp i).symm.trans hf

theorem optimized_inverse34_source_zero_fips (z : Assignment 141)
    (hz : optimizedInverse34SourceQubo.eval z=0) :
    optimizedInverse34SourceOutputAssignment z=
      aesMsbAssignment
        (aesReferenceInverseSbox (aesMsbByte (optimizedInverse34SourceInputAssignment z))) := by
  have hr := (optimized_inverse34_source_zero_equations z).mp hz
  apply optimized_inverse34_native_equations_fips z hr.2.1
  intro i
  exact hr.2.2 _ (by exact List.mem_ofFn.mpr ⟨i,rfl⟩)

end CryptoQUBO
