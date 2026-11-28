module
public import CryptoQUBO.LinuxInverse34CertificateData
import all CryptoQUBO.LinuxInverse34CertificateSortNode17
import all CryptoQUBO.LinuxInverse34CertificateSortNode2
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option maxRecDepth 200000
set_option maxHeartbeats 2000000000
namespace CryptoQUBO

private theorem optimizedInverse34CertificateNode1Split : xagSparseSplit optimizedInverse34CertificateNode1Input = (optimizedInverse34CertificateNode2Input, optimizedInverse34CertificateNode17Input) := by
  decide +kernel
#check optimizedInverse34CertificateNode1Split

private theorem optimizedInverse34CertificateNode1Proof : xagSparseSortFuel 7278 optimizedInverse34CertificateNode1Input = optimizedInverse34CertificateNode1Sorted := by
  rewrite (transparency := .default) [xagSparseSortFuel, optimizedInverse34CertificateNode1Split]
  dsimp only
  rewrite [optimizedInverse34CertificateNode2Proof, optimizedInverse34CertificateNode17Proof]
  decide +kernel
#check optimizedInverse34CertificateNode1Proof

#print axioms optimizedInverse34CertificateNode1Split
#print axioms optimizedInverse34CertificateNode1Proof

end CryptoQUBO
