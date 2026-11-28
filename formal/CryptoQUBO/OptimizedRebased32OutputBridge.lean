module
public import CryptoQUBO.OptimizedRebased32GraphBridge
public import CryptoQUBO.OptimizedRebased32PhysicalOutputs
public import CryptoQUBO.OptimizedAesOutputBases
public import CryptoQUBO.XagAffineParity
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 100000
set_option maxHeartbeats 80000000
namespace CryptoQUBO

def optimizedRebased32GraphOutputResidualAffine (i : Fin 8) : Affine 134 :=
  xagDecodedSupportAffine optimizedRebased32GraphPhysicalIndex
    (aesNist32RebasedOutputSupports i) ++ [.linear 1 ⟨8+i.val,by omega⟩]

theorem optimized_rebased32_graph_output_residual_parity
    (i : Fin 8) (z : Assignment 134) :
    xagAffineParity (optimizedRebased32GraphOutputResidualAffine i) z=
      Bool.xor (xagSupportParity (aesNist32RebasedOutputSupports i)
        (xagDecodePhysicalAssignment optimizedRebased32GraphPhysicalIndex z))
        (z ⟨8+i.val,by omega⟩) := by
  rw [optimizedRebased32GraphOutputResidualAffine,xag_affine_parity_append,
    xag_decoded_support_affine_parity]
  have h : xagAffineParity ([.linear 1 ⟨8+i.val,by omega⟩] : Affine 134) z=
      z ⟨8+i.val,by omega⟩ := by
    simp only [xagAffineParity,affineEval_cons,affineEval_nil,linearTermEval,
      Int.one_mul,Int.add_zero]
    exact xag_integer_parity_bit _
  rw [h]

def optimizedRebased32GraphOutputBasisAffine (i : Fin 8) : Affine 134 :=
  xagAffineSupportRows optimizedRebased32GraphOutputResidualAffine
    (optimizedRebased32OutputBasisSupports i)

def optimizedRebased32GraphOutputCoefficientCertificate (i : Fin 8) : Prop :=
  xagAffineConstant (optimizedRebased32PhysicalSourceOutputAffineAt i)%2=
    xagAffineConstant (optimizedRebased32GraphOutputBasisAffine i)%2 ∧
  (∀ j : Fin 134,
    xagAffineLinear (optimizedRebased32PhysicalSourceOutputAffineAt i) j%2=
      xagAffineLinear (optimizedRebased32GraphOutputBasisAffine i) j%2)

instance (i : Fin 8) :
    Decidable (optimizedRebased32GraphOutputCoefficientCertificate i) :=
  inferInstanceAs (Decidable (_ ∧ _))

theorem optimized_rebased32_graph_output_coefficients :
    ∀ i : Fin 8, optimizedRebased32GraphOutputCoefficientCertificate i := by
  decide +kernel

theorem optimized_rebased32_source_output_graph_parity (i : Fin 8)
    (z : Assignment 134) :
    xagAffineParity (optimizedRebased32PhysicalSourceOutputAffineAt i) z=
      xagSupportParity (optimizedRebased32OutputBasisSupports i)
        (fun j => xagAffineParity (optimizedRebased32GraphOutputResidualAffine j) z) := by
  have hc := optimized_rebased32_graph_output_coefficients i
  rw [← xag_affine_support_rows_parity]
  exact xag_affine_parity_coefficients _ _ hc.1 hc.2 z

theorem optimized_rebased32_source_output_equations_graph (z : Assignment 134)
    (hrows : ∀ i : Fin 8,
      affineEval (optimizedRebased32PhysicalSourceOutputAffineAt i) z=0) :
    ∀ i : Fin 8,
      xagSupportParity (aesNist32RebasedOutputSupports i)
        (xagDecodePhysicalAssignment optimizedRebased32GraphPhysicalIndex z)=
          z ⟨8+i.val,by omega⟩ := by
  have hb : ∀ i : Fin 8,
      xagSupportParity (optimizedRebased32OutputBasisSupports i)
        (fun j => xagAffineParity (optimizedRebased32GraphOutputResidualAffine j) z)=false := by
    intro i
    rw [← optimized_rebased32_source_output_graph_parity]
    exact xag_affine_zero_parity _ _ (hrows i)
  have hr := (optimized_rebased32_output_basis_equivalent _).mp hb
  intro i
  have h := hr i
  rw [optimized_rebased32_graph_output_residual_parity] at h
  cases hg : xagSupportParity (aesNist32RebasedOutputSupports i)
      (xagDecodePhysicalAssignment optimizedRebased32GraphPhysicalIndex z) <;>
    cases hy : z ⟨8+i.val,by omega⟩ <;> simp_all

end CryptoQUBO
