module
public import CryptoQUBO.LinuxInverse34CertificateData
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option maxRecDepth 200000
set_option maxHeartbeats 2000000000
namespace CryptoQUBO

private theorem optimizedInverse34CertificateNode58Proof : xagSparseSortFuel 7274 optimizedInverse34CertificateNode58Input = optimizedInverse34CertificateNode58Sorted := by
  rfl
#check optimizedInverse34CertificateNode58Proof

private theorem optimizedInverse34CertificateNode59Proof : xagSparseSortFuel 7274 optimizedInverse34CertificateNode59Input = optimizedInverse34CertificateNode59Sorted := by
  rfl
#check optimizedInverse34CertificateNode59Proof

private theorem optimizedInverse34CertificateNode57Split : xagSparseSplit optimizedInverse34CertificateNode57Input = (optimizedInverse34CertificateNode58Input, optimizedInverse34CertificateNode59Input) := by
  rfl
#check optimizedInverse34CertificateNode57Split

private theorem optimizedInverse34CertificateNode57Proof : xagSparseSortFuel 7275 optimizedInverse34CertificateNode57Input = optimizedInverse34CertificateNode57Sorted := by
  rewrite (transparency := .default) [xagSparseSortFuel, optimizedInverse34CertificateNode57Split]
  dsimp only
  rewrite [optimizedInverse34CertificateNode58Proof, optimizedInverse34CertificateNode59Proof]
  rfl
#check optimizedInverse34CertificateNode57Proof

private theorem optimizedInverse34CertificateNode61Proof : xagSparseSortFuel 7274 optimizedInverse34CertificateNode61Input = optimizedInverse34CertificateNode61Sorted := by
  rfl
#check optimizedInverse34CertificateNode61Proof

private theorem optimizedInverse34CertificateNode62Proof : xagSparseSortFuel 7274 optimizedInverse34CertificateNode62Input = optimizedInverse34CertificateNode62Sorted := by
  rfl
#check optimizedInverse34CertificateNode62Proof

private theorem optimizedInverse34CertificateNode60Split : xagSparseSplit optimizedInverse34CertificateNode60Input = (optimizedInverse34CertificateNode61Input, optimizedInverse34CertificateNode62Input) := by
  rfl
#check optimizedInverse34CertificateNode60Split

private theorem optimizedInverse34CertificateNode60Proof : xagSparseSortFuel 7275 optimizedInverse34CertificateNode60Input = optimizedInverse34CertificateNode60Sorted := by
  rewrite (transparency := .default) [xagSparseSortFuel, optimizedInverse34CertificateNode60Split]
  dsimp only
  rewrite [optimizedInverse34CertificateNode61Proof, optimizedInverse34CertificateNode62Proof]
  rfl
#check optimizedInverse34CertificateNode60Proof

private theorem optimizedInverse34CertificateNode56Split : xagSparseSplit optimizedInverse34CertificateNode56Input = (optimizedInverse34CertificateNode57Input, optimizedInverse34CertificateNode60Input) := by
  rfl
#check optimizedInverse34CertificateNode56Split

private theorem optimizedInverse34CertificateNode56Proof : xagSparseSortFuel 7276 optimizedInverse34CertificateNode56Input = optimizedInverse34CertificateNode56Sorted := by
  rewrite (transparency := .default) [xagSparseSortFuel, optimizedInverse34CertificateNode56Split]
  dsimp only
  rewrite [optimizedInverse34CertificateNode57Proof, optimizedInverse34CertificateNode60Proof]
  rfl
#check optimizedInverse34CertificateNode56Proof

#print axioms optimizedInverse34CertificateNode58Proof
#print axioms optimizedInverse34CertificateNode59Proof
#print axioms optimizedInverse34CertificateNode57Split
#print axioms optimizedInverse34CertificateNode57Proof
#print axioms optimizedInverse34CertificateNode61Proof
#print axioms optimizedInverse34CertificateNode62Proof
#print axioms optimizedInverse34CertificateNode60Split
#print axioms optimizedInverse34CertificateNode60Proof
#print axioms optimizedInverse34CertificateNode56Split
#print axioms optimizedInverse34CertificateNode56Proof

end CryptoQUBO
