module
public import CryptoQUBO.LinuxInverse34CertificateData
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option maxRecDepth 200000
set_option maxHeartbeats 2000000000
namespace CryptoQUBO

private theorem optimizedInverse34CertificateNode36Proof : xagSparseSortFuel 7274 optimizedInverse34CertificateNode36Input = optimizedInverse34CertificateNode36Sorted := by
  rfl
#check optimizedInverse34CertificateNode36Proof

private theorem optimizedInverse34CertificateNode37Proof : xagSparseSortFuel 7274 optimizedInverse34CertificateNode37Input = optimizedInverse34CertificateNode37Sorted := by
  rfl
#check optimizedInverse34CertificateNode37Proof

private theorem optimizedInverse34CertificateNode35Split : xagSparseSplit optimizedInverse34CertificateNode35Input = (optimizedInverse34CertificateNode36Input, optimizedInverse34CertificateNode37Input) := by
  rfl
#check optimizedInverse34CertificateNode35Split

private theorem optimizedInverse34CertificateNode35Proof : xagSparseSortFuel 7275 optimizedInverse34CertificateNode35Input = optimizedInverse34CertificateNode35Sorted := by
  rewrite (transparency := .default) [xagSparseSortFuel, optimizedInverse34CertificateNode35Split]
  dsimp only
  rewrite [optimizedInverse34CertificateNode36Proof, optimizedInverse34CertificateNode37Proof]
  rfl
#check optimizedInverse34CertificateNode35Proof

private theorem optimizedInverse34CertificateNode39Proof : xagSparseSortFuel 7274 optimizedInverse34CertificateNode39Input = optimizedInverse34CertificateNode39Sorted := by
  rfl
#check optimizedInverse34CertificateNode39Proof

private theorem optimizedInverse34CertificateNode40Proof : xagSparseSortFuel 7274 optimizedInverse34CertificateNode40Input = optimizedInverse34CertificateNode40Sorted := by
  rfl
#check optimizedInverse34CertificateNode40Proof

private theorem optimizedInverse34CertificateNode38Split : xagSparseSplit optimizedInverse34CertificateNode38Input = (optimizedInverse34CertificateNode39Input, optimizedInverse34CertificateNode40Input) := by
  rfl
#check optimizedInverse34CertificateNode38Split

private theorem optimizedInverse34CertificateNode38Proof : xagSparseSortFuel 7275 optimizedInverse34CertificateNode38Input = optimizedInverse34CertificateNode38Sorted := by
  rewrite (transparency := .default) [xagSparseSortFuel, optimizedInverse34CertificateNode38Split]
  dsimp only
  rewrite [optimizedInverse34CertificateNode39Proof, optimizedInverse34CertificateNode40Proof]
  rfl
#check optimizedInverse34CertificateNode38Proof

private theorem optimizedInverse34CertificateNode34Split : xagSparseSplit optimizedInverse34CertificateNode34Input = (optimizedInverse34CertificateNode35Input, optimizedInverse34CertificateNode38Input) := by
  rfl
#check optimizedInverse34CertificateNode34Split

private theorem optimizedInverse34CertificateNode34Proof : xagSparseSortFuel 7276 optimizedInverse34CertificateNode34Input = optimizedInverse34CertificateNode34Sorted := by
  rewrite (transparency := .default) [xagSparseSortFuel, optimizedInverse34CertificateNode34Split]
  dsimp only
  rewrite [optimizedInverse34CertificateNode35Proof, optimizedInverse34CertificateNode38Proof]
  rfl
#check optimizedInverse34CertificateNode34Proof

#print axioms optimizedInverse34CertificateNode36Proof
#print axioms optimizedInverse34CertificateNode37Proof
#print axioms optimizedInverse34CertificateNode35Split
#print axioms optimizedInverse34CertificateNode35Proof
#print axioms optimizedInverse34CertificateNode39Proof
#print axioms optimizedInverse34CertificateNode40Proof
#print axioms optimizedInverse34CertificateNode38Split
#print axioms optimizedInverse34CertificateNode38Proof
#print axioms optimizedInverse34CertificateNode34Split
#print axioms optimizedInverse34CertificateNode34Proof

end CryptoQUBO
