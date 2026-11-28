module
public import CryptoQUBO.PaperInverse34ProgramWitness
public import CryptoQUBO.AesPhysicalEncoding
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 10000
namespace CryptoQUBO

/-- The selected mathematical program, assembled from gates, cache and rows. -/
def paperInverse34ProgramQubo : Quadratic 141 :=
  xagDirectFactoredProgramQubo optimizedInverse34LayoutGates optimizedInverse34LayoutCache
    (List.ofFn optimizedInverse34PhysicalSourceOutputAffineAt) 6520

theorem paper_inverse34_program_global_nonnegative (z : Assignment 141) :
    0≤paperInverse34ProgramQubo.eval z := paper_inverse34_direct_program_nonnegative _ z

theorem paper_inverse34_graph_input_indices : ∀ i : Fin 9,
    optimizedInverse34GraphPhysicalIndex (inputIndex 9 34 i)=
      if h : i.val<8 then some ⟨i.val,by omega⟩ else none := by decide +kernel

theorem paper_inverse34_graph_initial_assignment (z : Assignment 141) :
    circuitInitialAssignment 9 34
      (xagDecodePhysicalAssignment optimizedInverse34GraphPhysicalIndex z)=
      joinAssignment (aesPhysicalInput (aux:=125) z) (fun _ : Fin 1 => true) := by
  funext i
  simp only [circuitInitialAssignment,xagDecodePhysicalAssignment,
    paper_inverse34_graph_input_indices,joinAssignment]
  by_cases h : i.val<8 <;> simp only [h,↓reduceDIte,aesPhysicalInput]

theorem paper_inverse34_program_zero_fips (z : Assignment 141)
    (hz : paperInverse34ProgramQubo.eval z=0) :
    aesPhysicalOutput (aux:=125) z=
      aesMsbAssignment (aesReferenceInverseSbox (aesMsbByte (aesPhysicalInput (aux:=125) z))) := by
  have hc := (paper_inverse34_direct_program_zero_iff _ z).mp hz
  have hr := optimized_inverse34_native_gates_graph_relation z hc.2.1
  have he := (xag_relation_iff_evaluation aesNist34InverseSupportCircuit _).mp hr
  rw [paper_inverse34_graph_initial_assignment] at he
  have hp := optimized_inverse34_source_output_equations_graph z (by
    intro i
    exact hc.2.2 _ (List.mem_ofFn.mpr ⟨i,rfl⟩))
  funext i
  have hf := aes_nist34_inverse_support_graph_correct
    (aesMsbByte (aesPhysicalInput (aux:=125) z)) i
  rw [aes_msb_assignment_byte,← he] at hf
  exact (hp i).symm.trans hf

theorem paper_inverse34_program_encodes_bytes :
    Encodes (fun (ab : AesByte × AesByte) (s : Assignment 125) =>
      paperInverse34ProgramQubo.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceInverseSbox ab.1) := by
  classical
  let witness := fun a => Classical.choose (paper_inverse34_direct_program_witness a)
  refine aes_physical_qubo_encodes_bytes (aux:=125) paperInverse34ProgramQubo aesReferenceInverseSbox
    paper_inverse34_program_global_nonnegative paper_inverse34_program_zero_fips witness ?_
  intro a
  have h := Classical.choose_spec (paper_inverse34_direct_program_witness a)
  exact ⟨h.2.2,funext h.1,funext h.2.1⟩

theorem paper_inverse34_program_encodes_bits :
    Encodes (fun (xy : Assignment 8 × Assignment 8) (s : Assignment 125) =>
      paperInverse34ProgramQubo.eval (joinAssignment (joinAssignment xy.1 xy.2) s))
      (fun xy => aesMsbByte xy.2=aesReferenceInverseSbox (aesMsbByte xy.1)) :=
  aes_physical_qubo_encodes_bits (aux:=125) _ _ paper_inverse34_program_encodes_bytes

end CryptoQUBO
