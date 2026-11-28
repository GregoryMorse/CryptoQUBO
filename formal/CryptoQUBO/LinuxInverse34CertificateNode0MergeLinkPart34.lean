module
public import CryptoQUBO.LinuxInverse34CertificateNode0MergeData
public import CryptoQUBO.LinuxInverse34CertificateNode0MergeLengthPrefixData
import all CryptoQUBO.LinuxInverse34CertificateNode0MergeLinkPart33
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option maxRecDepth 200000
set_option maxHeartbeats 2000000000
namespace CryptoQUBO

private theorem optimizedInverse34CertificateNode0MergeLength : optimizedInverse34CertificateNode1Sorted.length + optimizedInverse34CertificateNode32Sorted.length = 7279 := by
  exact (congrArg (fun a : Nat => a + optimizedInverse34CertificateNode32Sorted.length) optimizedInverse34CertificateNode0MergeLeftInputLengthWhole).trans (congrArg (fun b : Nat => 3640 + b) optimizedInverse34CertificateNode0MergeRightInputLengthWhole)

#print axioms optimizedInverse34CertificateNode0MergeLength
end CryptoQUBO
