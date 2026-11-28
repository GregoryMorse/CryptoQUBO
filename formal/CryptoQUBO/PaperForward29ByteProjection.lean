module
public import CryptoQUBO.OptimizedForward29OutputBridge
public import CryptoQUBO.PaperInverse34ProgramBound
public import CryptoQUBO.AesPhysicalEncoding
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- Forward29 with the physical gate, cache and output row layout. -/
def paperForward29ProgramQubo : Quadratic 217 :=
  xagDirectFactoredProgramQubo optimizedForward29LayoutGates optimizedForward29LayoutCache
    (List.ofFn optimizedForward29PhysicalSourceOutputAffineAt) 14420

private theorem paper_forward29_radius_budget_le :
    paperXagAtomRadiusBudget optimizedForward29LayoutGates ≤ 14420 := by decide +kernel

private theorem paper_forward29_factored_atom_lower (z : Assignment 217) :
    -(14420 : Int) ≤ (termsCompile (xagFactoredAtomTerms optimizedForward29LayoutGates)).eval z := by
  rw [termsCompile_correct]
  have h := paper_xag_factored_atom_radius_lower optimizedForward29LayoutGates z
  have hb := paper_forward29_radius_budget_le
  omega

theorem paper_forward29_program_global_nonnegative (z : Assignment 217) :
    0 ≤ paperForward29ProgramQubo.eval z :=
  xag_explicit_bound_factored_nonnegative _ _ _ _ z
    (paper_forward29_factored_atom_lower z) optimized_forward29_layout_source_cache_coverage

theorem paper_forward29_program_zero_iff (z : Assignment 217) :
    paperForward29ProgramQubo.eval z = 0 ↔
    XagFactorCacheValid optimizedForward29LayoutCache z ∧
    (∀ g ∈ optimizedForward29LayoutGates,
      z g.output = (xagFactorParity g.left z && xagFactorParity g.right z)) ∧
    (∀ i, affineEval (optimizedForward29PhysicalSourceOutputAffineAt i) z = 0) := by
  have h := xag_explicit_bound_factored_zero_iff optimizedForward29LayoutGates
    optimizedForward29LayoutCache (List.ofFn optimizedForward29PhysicalSourceOutputAffineAt)
    14420 z (paper_forward29_factored_atom_lower z)
    optimized_forward29_layout_source_cache_coverage
  constructor
  · intro hz
    obtain ⟨hc, hg, ho⟩ := h.mp hz
    exact ⟨hc, hg, fun i => ho _ (List.mem_ofFn.mpr ⟨i, rfl⟩)⟩
  · rintro ⟨hc, hg, ho⟩
    apply h.mpr ⟨hc, hg, ?_⟩
    intro row hrow
    obtain ⟨i, rfl⟩ := List.mem_ofFn.mp hrow
    exact ho i

private theorem paper_forward29_graph_input_indices : ∀ i : Fin 9,
    optimizedForward29GraphPhysicalIndex (inputIndex 9 29 i) =
      if h : i.val < 8 then some ⟨i.val, by omega⟩ else none := by decide +kernel

private theorem paper_forward29_graph_initial_assignment (z : Assignment 217) :
    circuitInitialAssignment 9 29
      (xagDecodePhysicalAssignment optimizedForward29GraphPhysicalIndex z) =
      joinAssignment (aesPhysicalInput (aux := 201) z) (fun _ : Fin 1 => true) := by
  funext i
  simp only [circuitInitialAssignment, xagDecodePhysicalAssignment,
    paper_forward29_graph_input_indices, joinAssignment]
  by_cases h : i.val < 8 <;> simp only [h, ↓reduceDIte, aesPhysicalInput]

theorem paper_forward29_program_zero_fips (z : Assignment 217)
    (hz : paperForward29ProgramQubo.eval z = 0) :
    aesPhysicalOutput (aux := 201) z =
      aesMsbAssignment (aesReferenceSbox (aesMsbByte (aesPhysicalInput (aux := 201) z))) := by
  have hc := (paper_forward29_program_zero_iff z).mp hz
  have hr := optimized_forward29_native_gates_graph_relation z hc.2.1
  have he := (xag_relation_iff_evaluation aes29SupportCircuit _).mp hr
  rw [paper_forward29_graph_initial_assignment] at he
  have hp := optimized_forward29_source_output_equations_graph z hc.2.2
  funext i
  have hf := aes29_support_graph_correct (aesMsbByte (aesPhysicalInput (aux := 201) z)) i
  rw [aes_msb_assignment_byte, ← he] at hf
  exact (hp i).symm.trans hf

end CryptoQUBO
