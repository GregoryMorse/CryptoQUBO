module
public import CryptoQUBO.ManuscriptQuadraticDisplays
@[expose] public section
namespace CryptoQUBO

theorem corrected_current_eq6_mixed_terms (n aux : Nat)
    (coeff : Fin n → Fin aux → Int) (x : Assignment n) (s : Assignment aux) :
    termsEval (manuscriptProductTerms n aux coeff (inputIndex n aux) (auxIndex n aux))
      (joinAssignment x s)=
      sumFn n (fun i => sumFn aux (fun j => coeff i j*bit (x i)*bit (s j))) := by
  rw [manuscript_product_terms_eval]
  simp only [joinAssignment_input,joinAssignment_aux]

theorem corrected_current_eq6_mixed_term_count (n aux : Nat)
    (coeff : Fin n → Fin aux → Int) :
    (manuscriptProductTerms n aux coeff (inputIndex n aux) (auxIndex n aux)).length=n*aux := by
  exact manuscript_product_terms_length n aux coeff (inputIndex n aux) (auxIndex n aux)

end CryptoQUBO
