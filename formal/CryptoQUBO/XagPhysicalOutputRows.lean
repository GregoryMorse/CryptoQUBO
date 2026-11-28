module
public import CryptoQUBO.XagAffineCoefficients
public import CryptoQUBO.XagOutputRows
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

structure XagPhysicalOutputRow (n : Nat) where
  support : List (Fin n)
  constant : Bool
  pivot : Fin n
  quotient : Fin (xagOutputWidth support.length) → Fin n

def xagPhysicalOutputQuotient {n : Nat} (row : XagPhysicalOutputRow n)
    (z : Assignment n) : Nat :=
  binaryValue (xagOutputWidth row.support.length) (fun i => z (row.quotient i))

def xagPhysicalOutputAffine {n : Nat} (row : XagPhysicalOutputRow n) : Affine n :=
  if row.constant then
    [.constant 1] ++ affineScale (-1) (xagSupportAffine row.support) ++
      affineScale 2 (binaryAffine (xagOutputWidth row.support.length) row.quotient)
  else
    xagSupportAffine row.support ++ [.linear (-2) row.pivot] ++
      affineScale (-2) (binaryAffine (xagOutputWidth row.support.length) row.quotient)

def xagPhysicalOutputResidual {n : Nat} (row : XagPhysicalOutputRow n)
    (z : Assignment n) : Int :=
  if row.constant then
    1-(xagSupportPopulation row.support z : Int)+2*(xagPhysicalOutputQuotient row z : Int)
  else
    (xagSupportPopulation row.support z : Int)-2*bit (z row.pivot)-
      2*(xagPhysicalOutputQuotient row z : Int)

theorem xag_physical_output_affine_eval {n : Nat} (row : XagPhysicalOutputRow n)
    (z : Assignment n) :
    affineEval (xagPhysicalOutputAffine row) z=xagPhysicalOutputResidual row z := by
  cases hc : row.constant <;>
    simp [xagPhysicalOutputAffine,xagPhysicalOutputResidual,hc,
      affineEval_append,affineScale_eval,xag_support_affine_eval,binaryAffine_correct,
      affineEval_cons,linearTermEval,xagPhysicalOutputQuotient]
  all_goals omega

theorem xag_physical_output_residual_sound {n : Nat} (row : XagPhysicalOutputRow n)
    (z : Assignment n) (hz : xagPhysicalOutputResidual row z=0) :
    xagSupportParity row.support z=row.constant := by
  have hp := xag_support_population_parity row.support z
  cases hc : row.constant <;>
    cases hs : xagSupportParity row.support z <;>
    cases hb : z row.pivot <;>
    simp [xagPhysicalOutputResidual,hc,bit,hb,natBit,hs] at hz hp ⊢
  all_goals omega

theorem xag_physical_output_affine_sound {n : Nat} (row : XagPhysicalOutputRow n)
    (z : Assignment n) (hz : affineEval (xagPhysicalOutputAffine row) z=0) :
    xagSupportParity row.support z=row.constant := by
  rw [xag_physical_output_affine_eval] at hz
  exact xag_physical_output_residual_sound row z hz

theorem xag_physical_output_quotient_unique {n : Nat} (row : XagPhysicalOutputRow n)
    (z t : Assignment n)
    (hpopulation : xagSupportPopulation row.support z=xagSupportPopulation row.support t)
    (hpivot : z row.pivot=t row.pivot)
    (hz : affineEval (xagPhysicalOutputAffine row) z=0)
    (ht : affineEval (xagPhysicalOutputAffine row) t=0) :
    (fun i => z (row.quotient i))=(fun i => t (row.quotient i)) := by
  apply binaryValue_injective
  rw [xag_physical_output_affine_eval] at hz ht
  by_cases hc : row.constant=true <;>
    simp only [xagPhysicalOutputResidual,hc,↓reduceIte,hpopulation,hpivot,
      xagPhysicalOutputQuotient] at hz ht
  all_goals omega

theorem xag_physical_output_rows_sound {n : Nat}
    (rows : List (XagPhysicalOutputRow n)) (z : Assignment n)
    (hz : ∀ row ∈ rows, affineEval (xagPhysicalOutputAffine row) z=0) :
    ∀ row ∈ rows, xagSupportParity row.support z=row.constant := by
  intro row hr
  exact xag_physical_output_affine_sound row z (hz row hr)

end CryptoQUBO
