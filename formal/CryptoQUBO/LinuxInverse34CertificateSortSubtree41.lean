module
public import CryptoQUBO.LinuxInverse34CertificateData
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option maxRecDepth 200000
set_option maxHeartbeats 2000000000
namespace CryptoQUBO

private theorem optimizedInverse34CertificateNode43Proof : xagSparseSortFuel 7274 optimizedInverse34CertificateNode43Input = optimizedInverse34CertificateNode43Sorted := by
  rfl
#check optimizedInverse34CertificateNode43Proof

private theorem optimizedInverse34CertificateNode44Proof : xagSparseSortFuel 7274 optimizedInverse34CertificateNode44Input = optimizedInverse34CertificateNode44Sorted := by
  rfl
#check optimizedInverse34CertificateNode44Proof

private theorem optimizedInverse34CertificateNode42Split : xagSparseSplit optimizedInverse34CertificateNode42Input = (optimizedInverse34CertificateNode43Input, optimizedInverse34CertificateNode44Input) := by
  rfl
#check optimizedInverse34CertificateNode42Split

private theorem optimizedInverse34CertificateNode42Proof : xagSparseSortFuel 7275 optimizedInverse34CertificateNode42Input = optimizedInverse34CertificateNode42Sorted := by
  rewrite (transparency := .default) [xagSparseSortFuel, optimizedInverse34CertificateNode42Split]
  dsimp only
  rewrite [optimizedInverse34CertificateNode43Proof, optimizedInverse34CertificateNode44Proof]
  rfl
#check optimizedInverse34CertificateNode42Proof

private theorem optimizedInverse34CertificateNode46Proof : xagSparseSortFuel 7274 optimizedInverse34CertificateNode46Input = optimizedInverse34CertificateNode46Sorted := by
  rfl
#check optimizedInverse34CertificateNode46Proof

private theorem optimizedInverse34CertificateNode47Proof : xagSparseSortFuel 7274 optimizedInverse34CertificateNode47Input = optimizedInverse34CertificateNode47Sorted := by
  rfl
#check optimizedInverse34CertificateNode47Proof

private theorem optimizedInverse34CertificateNode45Split : xagSparseSplit optimizedInverse34CertificateNode45Input = (optimizedInverse34CertificateNode46Input, optimizedInverse34CertificateNode47Input) := by
  rfl
#check optimizedInverse34CertificateNode45Split

private theorem optimizedInverse34CertificateNode45Proof : xagSparseSortFuel 7275 optimizedInverse34CertificateNode45Input = optimizedInverse34CertificateNode45Sorted := by
  rewrite (transparency := .default) [xagSparseSortFuel, optimizedInverse34CertificateNode45Split]
  dsimp only
  rewrite [optimizedInverse34CertificateNode46Proof, optimizedInverse34CertificateNode47Proof]
  rfl
#check optimizedInverse34CertificateNode45Proof

private theorem optimizedInverse34CertificateNode41Split : xagSparseSplit optimizedInverse34CertificateNode41Input = (optimizedInverse34CertificateNode42Input, optimizedInverse34CertificateNode45Input) := by
  rfl
#check optimizedInverse34CertificateNode41Split

private theorem optimizedInverse34CertificateNode41Proof : xagSparseSortFuel 7276 optimizedInverse34CertificateNode41Input = optimizedInverse34CertificateNode41Sorted := by
  rewrite (transparency := .default) [xagSparseSortFuel, optimizedInverse34CertificateNode41Split]
  dsimp only
  rewrite [optimizedInverse34CertificateNode42Proof, optimizedInverse34CertificateNode45Proof]
  rfl
#check optimizedInverse34CertificateNode41Proof

#print axioms optimizedInverse34CertificateNode43Proof
#print axioms optimizedInverse34CertificateNode44Proof
#print axioms optimizedInverse34CertificateNode42Split
#print axioms optimizedInverse34CertificateNode42Proof
#print axioms optimizedInverse34CertificateNode46Proof
#print axioms optimizedInverse34CertificateNode47Proof
#print axioms optimizedInverse34CertificateNode45Split
#print axioms optimizedInverse34CertificateNode45Proof
#print axioms optimizedInverse34CertificateNode41Split
#print axioms optimizedInverse34CertificateNode41Proof

end CryptoQUBO
