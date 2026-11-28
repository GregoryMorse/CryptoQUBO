module
public import CryptoQUBO.AesInverseCipherPolynomialData
public import CryptoQUBO.PaperInverse34CipherEncoding

@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option maxRecDepth 16384
set_option maxHeartbeats 1000000
namespace CryptoQUBO

def QuadNonnegative {n : Nat} (q : Quadratic n) : Prop := ∀ z, 0 ≤ q.eval z

private theorem pullback_nonnegative {n k a : Nat} (w : Fin k → Fin n)
    (q : Quadratic (k+a)) (h : QuadNonnegative q) :
    QuadNonnegative (pullbackPrimaryQubo n k a w q) := by
  intro z
  rw [pullbackPrimaryQubo, termsCompile_correct, reindex_terms_eval, quadratic_term_list_eval]
  exact h _

theorem polynomial_family_global_nonnegative {n : Nat} (cs : List (PolynomialConstraint n))
    (each : ∀ c ∈ cs, QuadNonnegative c.qubo) : QuadNonnegative (polynomialFamilyQubo cs) := by
  induction cs with
  | nil => intro z; simp [polynomialFamilyQubo, polynomialFamilyTerms, termsCompile_correct, termsEval]
  | cons c cs ih =>
    intro z
    change Assignment (n+(c.auxiliaryCount+polynomialFamilyAuxiliaryCount cs)) at z
    change 0 ≤ (termsCompile (reindexTerms (familyLeftWires n c.auxiliaryCount _) (quadraticTermList c.qubo) ++
      reindexTerms (familyTailWires n c.auxiliaryCount _) (polynomialFamilyTerms cs))).eval z
    rw [termsCompile_correct, termsEval_append, reindex_terms_eval, reindex_terms_eval,
      quadratic_term_list_eval, ← termsCompile_correct]
    exact Int.add_nonneg (each c List.mem_cons_self _)
      (ih (fun d hd => each d (List.mem_cons_of_mem c hd)) _)

private theorem branches_nonnegative {n : Nat} {p q : Prop} [Decidable p] [Decidable q]
    {left middle right : PolynomialConstraint n}
    (hl : QuadNonnegative left.qubo) (hm : QuadNonnegative middle.qubo) (hr : QuadNonnegative right.qubo) :
    QuadNonnegative (if p then left else if q then middle else right).qubo := by
  by_cases hp : p
  · rw [ite_eq_left hp]
    exact hl
  · rw [ite_eq_right hp]
    by_cases hq : q
    · rw [ite_eq_left hq]
      exact hm
    · rw [ite_eq_right hq]
      exact hr

private theorem word_nonnegative {a : Nat} (q : Quadratic (16+a)) (h : QuadNonnegative q)
    (size : AesKeySize) (i : Nat) :
    QuadNonnegative (aesKeyGeneratedWordPolynomialData q size i).qubo := by
  apply branches_nonnegative (p:=i%aesKeyWords size=0)
    (q:=6<aesKeyWords size ∧ i%aesKeyWords size=4)
  · exact aes_rot_rcon_word_write_qubo_global_nonnegative q _ h
  · exact aes_sub_word_write_qubo_global_nonnegative q h
  · exact aes_word_xor_qubo_global_nonnegative

private theorem round_nonnegative {a : Nat} (q : Quadratic (16+a)) (h : QuadNonnegative q)
    (size : AesKeySize) (round : Fin (aesRoundCount size+1)) :
    QuadNonnegative (aesInverseRoundLocalPolynomialData q size round).qubo := by
  have sub := aes_sbox_layer_qubo_global_nonnegative q h
  have add := aes_addroundkey_qubo_global_nonnegative
  apply branches_nonnegative (p:=round.val=0) (q:=round.val=aesRoundCount size)
  · exact add
  · exact existential_primary_global_nonnegative 384 128 (a*16+128) _
      (qubo_shared_pair_global_nonnegative (n:=512) (a:=a*16) (b:=128) _ _
        (qubo_lift_qubo_global_nonnegative (a:=a*16) aesSourceInverseLastRoundSubWires _ sub)
        (qubo_lift_qubo_global_nonnegative (a:=128) aesSourceInverseLastRoundAddWires _ add))
  · exact existential_primary_global_nonnegative 384 256 ((a*16+512)+128) _
      (qubo_shared_pair_global_nonnegative (n:=640) (a:=a*16+512) (b:=128) _ _
        (qubo_shared_pair_global_nonnegative (n:=640) (a:=a*16) (b:=512) _ _
          (qubo_lift_qubo_global_nonnegative (a:=a*16) aesSourceInverseRoundSubWires _ sub)
          (qubo_lift_qubo_global_nonnegative (a:=512) aesSourceInverseRoundMixWires _
            aes_mixcolumns_inverse_layer_global_nonnegative))
        (qubo_lift_qubo_global_nonnegative (a:=128) aesSourceInverseRoundAddWires _ add))

theorem inverse_cipher_layout_nonnegative_proof {a b : Nat} (key : Quadratic (16+a))
    (byte : Quadratic (16+b)) (hk : QuadNonnegative key) (hb : QuadNonnegative byte) (size : AesKeySize) :
    QuadNonnegative (aesInverseCipherPolynomialFlatQubo key byte size) := by
  apply existential_primary_global_nonnegative
  apply pullback_nonnegative
  apply polynomial_family_global_nonnegative
  intro c hc
  rcases List.mem_append.mp hc with hkey | hround
  · obtain ⟨d, hd, rfl⟩ := List.mem_map.mp hkey
    obtain ⟨entry, _, rfl⟩ := List.mem_map.mp hd
    exact pullback_nonnegative _ _ (pullback_nonnegative _ _
      (word_nonnegative key hk size (aesSourceKeyGroupIndex size entry)))
  · obtain ⟨round, rfl⟩ := List.mem_ofFn.mp hround
    exact pullback_nonnegative _ _ (round_nonnegative byte hb size round)

theorem inverse_cipher_polynomial_eval_nonnegative {a b : Nat}
    (key : Quadratic (16+a)) (byte : Quadratic (16+b))
    (hk : ∀ z, 0 ≤ key.eval z) (hb : ∀ z, 0 ≤ byte.eval z) (size : AesKeySize)
    (z : Assignment (aesCipherExternalCount size + (aesCipherIntermediateCount size +
      polynomialFamilyAuxiliaryCount (aesInverseCipherPolynomialData key byte size)))) :
    0 ≤ (aesInverseCipherPolynomialFlatQubo key byte size).eval z := by
  exact inverse_cipher_layout_nonnegative_proof key byte hk hb size z

/-- The selected forward byte polynomial for the inverse-cipher key schedule. -/
def inverse34SelectedForwardQuboWith (forward0 forward4 : Quadratic (16+94))
    (size : AesKeySize) : Quadratic (16+94) :=
  AesKeySize.casesOn size forward4 forward4 forward0

/-- The full flattened inverse-cipher polynomial, with its three selected byte polynomials
supplied as parameters. The key schedule, round maps, dimensions and clauses are fixed. -/
def inverse34SelectedLayoutQuboWith (forward0 forward4 : Quadratic (16+94))
    (inverse34 : Quadratic (16+125)) (size : AesKeySize) :=
  aesInverseCipherPolynomialFlatQubo (inverse34SelectedForwardQuboWith forward0 forward4 size)
    inverse34 size

/-- All-assignment nonnegativity of the selected compiler composition. -/
theorem inverse34_selected_cipher_layout_global_nonnegative_with
    (forward0 forward4 : Quadratic (16+94)) (inverse34 : Quadratic (16+125))
    (h0 : ∀ z, 0 ≤ forward0.eval z) (h4 : ∀ z, 0 ≤ forward4.eval z)
    (hinv : ∀ z, 0 ≤ inverse34.eval z) (size : AesKeySize)
    (z : Assignment (aesCipherExternalCount size + (aesCipherIntermediateCount size +
      polynomialFamilyAuxiliaryCount (aesInverseCipherPolynomialData
        (inverse34SelectedForwardQuboWith forward0 forward4 size) inverse34 size)))) :
    0 ≤ (inverse34SelectedLayoutQuboWith forward0 forward4 inverse34 size).eval z :=
  inverse_cipher_polynomial_eval_nonnegative _ _
    (by cases size <;> first | exact h0 | exact h4) hinv size z

private theorem inverse34_selected_forward_qubo (size : AesKeySize) :
    inverse34SelectedForwardQuboWith towerForward0MsbQubo towerForward4MsbQubo size =
      (aesTowerDefaultInverseKeyByteCertificate size).qubo := by
  cases size <;> rfl

theorem inverse34_selected_layout_exact_count (size : AesKeySize) :
    polynomialFamilyAuxiliaryCount (aesInverseCipherPolynomialData (a:=94) (b:=125)
      (inverse34SelectedForwardQuboWith towerForward0MsbQubo towerForward4MsbQubo size)
      paperInverse34ProgramQubo size) =
    constraintFamilyAuxiliaryCount (aesSourceInverseCipherConstraints
      (aesTowerDefaultInverseKeyByteCertificate size) paperInverse34ByteCertificate size) := by
  rw [inverse34_selected_forward_qubo, ← paper_inverse34_cipher_byte_formula]
  exact aes_inverse_cipher_polynomial_auxiliary_count _ _ size

theorem inverse34_selected_layout_exact_qubo (size : AesKeySize) :
    HEq (inverse34SelectedLayoutQuboWith towerForward0MsbQubo towerForward4MsbQubo
      paperInverse34ProgramQubo size) (paperInverse34CipherQubo size) := by
  unfold inverse34SelectedLayoutQuboWith
  rw [inverse34_selected_forward_qubo, ← paper_inverse34_cipher_byte_formula]
  exact aes_inverse_cipher_polynomial_flat_source _ _ size

private theorem inverse34_nonnegative_transport {n m : Nat} {q : Quadratic n} {p : Quadratic m}
    (count : n = m) (terms : HEq q p) (hq : ∀ z, 0 ≤ q.eval z) :
    ∀ z, 0 ≤ p.eval z := by
  cases count
  exact (eq_of_heq terms) ▸ hq

theorem paper_inverse34_cipher_qubo_global_nonnegative_reassembled (size : AesKeySize)
    (z : Assignment (aesCipherExternalCount size +
      (aesCipherIntermediateCount size + constraintFamilyAuxiliaryCount
        (aesSourceInverseCipherConstraints (aesTowerDefaultInverseKeyByteCertificate size)
          paperInverse34ByteCertificate size)))) :
    0 ≤ (paperInverse34CipherQubo size).eval z := by
  have good := inverse34_selected_cipher_layout_global_nonnegative_with
    towerForward0MsbQubo towerForward4MsbQubo paperInverse34ProgramQubo
    tower_forward0_msb_qubo_global_nonnegative tower_forward4_msb_qubo_global_nonnegative
    paper_inverse34_program_global_nonnegative size
  exact inverse34_nonnegative_transport
    (congrArg (fun k => aesCipherExternalCount size + (aesCipherIntermediateCount size+k))
      (inverse34_selected_layout_exact_count size))
    (inverse34_selected_layout_exact_qubo size) good z

end CryptoQUBO
