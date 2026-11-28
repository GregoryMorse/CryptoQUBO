module
public import CryptoQUBO.LinuxInverse34CertificateData
import all CryptoQUBO.LinuxInverse34CertificateSortSubtree10
import all CryptoQUBO.LinuxInverse34CertificateSortSubtree3
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option maxRecDepth 200000
set_option maxHeartbeats 2000000000
namespace CryptoQUBO

private theorem optimizedInverse34CertificateNode2Split : xagSparseSplit optimizedInverse34CertificateNode2Input = (optimizedInverse34CertificateNode3Input, optimizedInverse34CertificateNode10Input) := by
  rfl
#check optimizedInverse34CertificateNode2Split

private theorem optimizedInverse34CertificateNode2Proof : xagSparseSortFuel 7277 optimizedInverse34CertificateNode2Input = optimizedInverse34CertificateNode2Sorted := by
  rewrite (transparency := .default) [xagSparseSortFuel, optimizedInverse34CertificateNode2Split]
  dsimp only
  rewrite [optimizedInverse34CertificateNode3Proof, optimizedInverse34CertificateNode10Proof]
  decide +kernel
#check optimizedInverse34CertificateNode2Proof

#print axioms optimizedInverse34CertificateNode2Split
#print axioms optimizedInverse34CertificateNode2Proof

end CryptoQUBO
