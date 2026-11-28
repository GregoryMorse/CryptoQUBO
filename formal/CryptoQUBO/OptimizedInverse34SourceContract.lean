module
import all CryptoQUBO.LinuxInverse34SourceCertificateComplete
import all CryptoQUBO.LinuxSparseNormalizationCompose
import all CryptoQUBO.LinuxInverse34CertificateConsolidateComplete
public import CryptoQUBO.LinuxInverse34CertificateProgramMap
import all CryptoQUBO.LinuxInverse34CertificateProgramMap
import all CryptoQUBO.LinuxInverse34CertificateSortNode0
public import CryptoQUBO.LinuxInverse34CertificateComponents
public import CryptoQUBO.LinuxInverse34CertificateData
public import CryptoQUBO.OptimizedInverse34SourceWitness
public import CryptoQUBO.OptimizedInverse34Layout
public import CryptoQUBO.OptimizedInverse34PhysicalOutputs
public import CryptoQUBO.OptimizedInverse34AtomNormalization
public import CryptoQUBO.XagExplicitBoundAssembly
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option maxRecDepth 200000
set_option maxHeartbeats 2000000000
namespace CryptoQUBO

theorem optimized_inverse34_source_full_coefficients :
    xagNormalizeSparseTerms optimizedInverse34SourceTerms=
      xagNormalizeSparseTerms optimizedInverse34SourceProgramTerms := by
  have hSource : xagNormalizeSparseTerms optimizedInverse34SourceTerms = optimizedInverse34CertificateCanonical := by
    exact optimizedInverse34SourceCertificateNormalizationProof
  have hProgram : xagNormalizeSparseTerms optimizedInverse34SourceProgramTerms = optimizedInverse34CertificateCanonical := by
    exact linux_sparse_normalization_compose optimizedInverse34SourceProgramTerms
      optimizedInverse34CertificateNode0Input optimizedInverse34CertificateNode0Sorted
      optimizedInverse34CertificateCanonical 7279
      optimizedInverse34CertificateMapProof optimizedInverse34CertificateLengthProof
      optimizedInverse34CertificateNode0Proof optimizedInverse34CertificateRunsProof
  exact hSource.trans hProgram.symm

theorem optimized_inverse34_source_program_eval (z : Assignment 141) :
    optimizedInverse34SourceQubo.eval z=
      (xagDirectFactoredProgramQubo optimizedInverse34LayoutGates
        optimizedInverse34LayoutCache optimizedInverse34SourceOutputs 6520).eval z := by
  rw [optimizedInverse34SourceQubo,termsCompile_correct,
    xag_sparse_normalized_equality_eval _ _ optimized_inverse34_source_full_coefficients z]
  rw [optimizedInverse34SourceProgramTerms,termsEval_append,termsEval_append,
    scale_terms_eval,xag_affine_ranges_terms_eval,xagDirectFactoredProgramQubo,
    xag_direct_assembly_eval,termsCompile_correct]

theorem optimized_inverse34_source_global_nonnegative (z : Assignment 141) :
    0 ≤ optimizedInverse34SourceQubo.eval z := by
  rw [optimized_inverse34_source_program_eval]
  exact xag_explicit_bound_factored_nonnegative _ _ _ _ z
    (optimized_inverse34_factored_atom_lower_bound z)
    optimized_inverse34_layout_source_cache_coverage

theorem optimized_inverse34_source_zero_equations (z : Assignment 141) :
    optimizedInverse34SourceQubo.eval z=0 ↔
      XagFactorCacheValid optimizedInverse34LayoutCache z ∧
      (∀ g ∈ optimizedInverse34LayoutGates,
        z g.output=(xagFactorParity g.left z && xagFactorParity g.right z)) ∧
      (∀ row ∈ optimizedInverse34SourceOutputs, affineEval row z=0) := by
  rw [optimized_inverse34_source_program_eval]
  exact xag_explicit_bound_factored_zero_iff _ _ _ _ z
    (optimized_inverse34_factored_atom_lower_bound z)
    optimized_inverse34_layout_source_cache_coverage

theorem optimized_inverse34_source_zero_output_parities (z : Assignment 141)
    (hz : optimizedInverse34SourceQubo.eval z=0) :
    ∀ i : Fin 8, xagSupportParity (optimizedInverse34PhysicalOutputRowAt i).support z=
      (optimizedInverse34PhysicalOutputRowAt i).constant := by
  intro i
  have hr := (optimized_inverse34_source_zero_equations z).mp hz
  apply optimized_inverse34_physical_source_output_zero_sound i z
  exact hr.2.2 _ (by exact List.mem_ofFn.mpr ⟨i,rfl⟩)

#print axioms optimized_inverse34_source_full_coefficients
#print axioms optimized_inverse34_source_program_eval
#print axioms optimized_inverse34_source_global_nonnegative
#print axioms optimized_inverse34_source_zero_equations
#print axioms optimized_inverse34_source_zero_output_parities

end CryptoQUBO
