module
public import CryptoQUBO.LinuxInverse34CertificateData
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option maxRecDepth 200000
set_option maxHeartbeats 2000000000
namespace CryptoQUBO

private theorem optimizedInverse34CertificateNode5Proof : xagSparseSortFuel 7274 optimizedInverse34CertificateNode5Input = optimizedInverse34CertificateNode5Sorted := by
  rfl
#check optimizedInverse34CertificateNode5Proof

private theorem optimizedInverse34CertificateNode6Proof : xagSparseSortFuel 7274 optimizedInverse34CertificateNode6Input = optimizedInverse34CertificateNode6Sorted := by
  rfl
#check optimizedInverse34CertificateNode6Proof

private theorem optimizedInverse34CertificateNode4Split : xagSparseSplit optimizedInverse34CertificateNode4Input = (optimizedInverse34CertificateNode5Input, optimizedInverse34CertificateNode6Input) := by
  rfl
#check optimizedInverse34CertificateNode4Split

private theorem optimizedInverse34CertificateNode4Proof : xagSparseSortFuel 7275 optimizedInverse34CertificateNode4Input = optimizedInverse34CertificateNode4Sorted := by
  rewrite (transparency := .default) [xagSparseSortFuel, optimizedInverse34CertificateNode4Split]
  dsimp only
  rewrite [optimizedInverse34CertificateNode5Proof, optimizedInverse34CertificateNode6Proof]
  rfl
#check optimizedInverse34CertificateNode4Proof

private theorem optimizedInverse34CertificateNode8Proof : xagSparseSortFuel 7274 optimizedInverse34CertificateNode8Input = optimizedInverse34CertificateNode8Sorted := by
  rfl
#check optimizedInverse34CertificateNode8Proof

private theorem optimizedInverse34CertificateNode9Proof : xagSparseSortFuel 7274 optimizedInverse34CertificateNode9Input = optimizedInverse34CertificateNode9Sorted := by
  rfl
#check optimizedInverse34CertificateNode9Proof

private theorem optimizedInverse34CertificateNode7Split : xagSparseSplit optimizedInverse34CertificateNode7Input = (optimizedInverse34CertificateNode8Input, optimizedInverse34CertificateNode9Input) := by
  rfl
#check optimizedInverse34CertificateNode7Split

private theorem optimizedInverse34CertificateNode7Proof : xagSparseSortFuel 7275 optimizedInverse34CertificateNode7Input = optimizedInverse34CertificateNode7Sorted := by
  rewrite (transparency := .default) [xagSparseSortFuel, optimizedInverse34CertificateNode7Split]
  dsimp only
  rewrite [optimizedInverse34CertificateNode8Proof, optimizedInverse34CertificateNode9Proof]
  rfl
#check optimizedInverse34CertificateNode7Proof

private theorem optimizedInverse34CertificateNode3Split : xagSparseSplit optimizedInverse34CertificateNode3Input = (optimizedInverse34CertificateNode4Input, optimizedInverse34CertificateNode7Input) := by
  rfl
#check optimizedInverse34CertificateNode3Split

private theorem optimizedInverse34CertificateNode3Proof : xagSparseSortFuel 7276 optimizedInverse34CertificateNode3Input = optimizedInverse34CertificateNode3Sorted := by
  rewrite (transparency := .default) [xagSparseSortFuel, optimizedInverse34CertificateNode3Split]
  dsimp only
  rewrite [optimizedInverse34CertificateNode4Proof, optimizedInverse34CertificateNode7Proof]
  rfl
#check optimizedInverse34CertificateNode3Proof

#print axioms optimizedInverse34CertificateNode5Proof
#print axioms optimizedInverse34CertificateNode6Proof
#print axioms optimizedInverse34CertificateNode4Split
#print axioms optimizedInverse34CertificateNode4Proof
#print axioms optimizedInverse34CertificateNode8Proof
#print axioms optimizedInverse34CertificateNode9Proof
#print axioms optimizedInverse34CertificateNode7Split
#print axioms optimizedInverse34CertificateNode7Proof
#print axioms optimizedInverse34CertificateNode3Split
#print axioms optimizedInverse34CertificateNode3Proof

end CryptoQUBO
