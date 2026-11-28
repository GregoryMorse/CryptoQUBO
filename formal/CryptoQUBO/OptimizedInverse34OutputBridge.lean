module
public import CryptoQUBO.OptimizedInverse34GraphBridge
public import CryptoQUBO.OptimizedInverse34PhysicalOutputs
public import CryptoQUBO.OptimizedAesOutputBases
public import CryptoQUBO.XagAffineParity
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 100000
set_option maxHeartbeats 80000000
namespace CryptoQUBO

def optimizedInverse34GraphOutputResidualAffine (i : Fin 8) : Affine 141 :=
  xagDecodedSupportAffine optimizedInverse34GraphPhysicalIndex
    (aesNist34InverseOutputSupports i) ++ [.linear 1 ⟨8+i.val,by omega⟩]

theorem optimized_inverse34_graph_output_residual_parity
    (i : Fin 8) (z : Assignment 141) :
    xagAffineParity (optimizedInverse34GraphOutputResidualAffine i) z=
      Bool.xor (xagSupportParity (aesNist34InverseOutputSupports i)
        (xagDecodePhysicalAssignment optimizedInverse34GraphPhysicalIndex z))
        (z ⟨8+i.val,by omega⟩) := by
  rw [optimizedInverse34GraphOutputResidualAffine,xag_affine_parity_append,
    xag_decoded_support_affine_parity]
  have h : xagAffineParity ([.linear 1 ⟨8+i.val,by omega⟩] : Affine 141) z=
      z ⟨8+i.val,by omega⟩ := by
    simp only [xagAffineParity,affineEval_cons,affineEval_nil,linearTermEval,
      Int.one_mul,Int.add_zero]
    exact xag_integer_parity_bit _
  rw [h]

def optimizedInverse34GraphOutputBasisAffine (i : Fin 8) : Affine 141 :=
  xagAffineSupportRows optimizedInverse34GraphOutputResidualAffine
    (optimizedInverse34OutputBasisSupports i)

def optimizedInverse34GraphOutputCoefficientCertificate (i : Fin 8) : Prop :=
  xagAffineConstant (optimizedInverse34PhysicalSourceOutputAffineAt i)%2=
    xagAffineConstant (optimizedInverse34GraphOutputBasisAffine i)%2 ∧
  (∀ j : Fin 141,
    xagAffineLinear (optimizedInverse34PhysicalSourceOutputAffineAt i) j%2=
      xagAffineLinear (optimizedInverse34GraphOutputBasisAffine i) j%2)

instance (i : Fin 8) :
    Decidable (optimizedInverse34GraphOutputCoefficientCertificate i) :=
  inferInstanceAs (Decidable (_ ∧ _))

theorem optimized_inverse34_graph_output_coefficients :
    ∀ i : Fin 8, optimizedInverse34GraphOutputCoefficientCertificate i := by
  decide +kernel

theorem optimized_inverse34_source_output_graph_parity (i : Fin 8)
    (z : Assignment 141) :
    xagAffineParity (optimizedInverse34PhysicalSourceOutputAffineAt i) z=
      xagSupportParity (optimizedInverse34OutputBasisSupports i)
        (fun j => xagAffineParity (optimizedInverse34GraphOutputResidualAffine j) z) := by
  have hc := optimized_inverse34_graph_output_coefficients i
  rw [← xag_affine_support_rows_parity]
  exact xag_affine_parity_coefficients _ _ hc.1 hc.2 z

theorem optimized_inverse34_source_output_equations_graph (z : Assignment 141)
    (hrows : ∀ i : Fin 8,
      affineEval (optimizedInverse34PhysicalSourceOutputAffineAt i) z=0) :
    ∀ i : Fin 8,
      xagSupportParity (aesNist34InverseOutputSupports i)
        (xagDecodePhysicalAssignment optimizedInverse34GraphPhysicalIndex z)=
          z ⟨8+i.val,by omega⟩ := by
  have hb : ∀ i : Fin 8,
      xagSupportParity (optimizedInverse34OutputBasisSupports i)
        (fun j => xagAffineParity (optimizedInverse34GraphOutputResidualAffine j) z)=false := by
    intro i
    rw [← optimized_inverse34_source_output_graph_parity]
    exact xag_affine_zero_parity _ _ (hrows i)
  have hr := (optimized_inverse34_output_basis_equivalent _).mp hb
  intro i
  have h := hr i
  rw [optimized_inverse34_graph_output_residual_parity] at h
  cases hg : xagSupportParity (aesNist34InverseOutputSupports i)
      (xagDecodePhysicalAssignment optimizedInverse34GraphPhysicalIndex z) <;>
    cases hy : z ⟨8+i.val,by omega⟩ <;> simp_all

end CryptoQUBO
