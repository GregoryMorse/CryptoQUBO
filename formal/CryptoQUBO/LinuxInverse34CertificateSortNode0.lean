module
import all CryptoQUBO.LinuxInverse34CertificateNode0SplitComplete
import all CryptoQUBO.LinuxInverse34CertificateNode0MergeComplete
import all CryptoQUBO.LinuxSparseSortStep
public import CryptoQUBO.LinuxInverse34CertificateData
import all CryptoQUBO.LinuxInverse34CertificateSortNode1
import all CryptoQUBO.LinuxInverse34CertificateSortNode32
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option maxRecDepth 200000
set_option maxHeartbeats 2000000000
namespace CryptoQUBO

private theorem optimizedInverse34CertificateNode0Proof : xagSparseSortFuel 7279 optimizedInverse34CertificateNode0Input = optimizedInverse34CertificateNode0Sorted := by
  have hfirst : optimizedInverse34CertificateComponentGate0.length = 56 := by rfl
  have hlength : 2 ≤ optimizedInverse34CertificateNode0Input.length := by
    simp only [optimizedInverse34CertificateNode0Input, optimizedInverse34CertificateComponentInput, optimizedInverse34CertificateComponentGateInput, List.length_append, hfirst]
    omega
  rw [linux_sparse_sort_step 7278 optimizedInverse34CertificateNode0Input optimizedInverse34CertificateNode1Input optimizedInverse34CertificateNode32Input hlength optimizedInverse34CertificateNode0Split]
  rw [optimizedInverse34CertificateNode1Proof, optimizedInverse34CertificateNode32Proof]
  exact optimizedInverse34CertificateNode0MergeFull
#check optimizedInverse34CertificateNode0Proof

#print axioms optimizedInverse34CertificateNode0Proof

end CryptoQUBO
