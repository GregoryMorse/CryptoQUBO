module
public import CryptoQUBO.AesCompilerCorePlan
public import CryptoQUBO.TowerSourceBlocks
public import CryptoQUBO.XagDirectAssembly
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- Affine substitution into the exact checked gadget coefficients. -/
def aesCoreSubstituteTerm {m : Nat} (forms : Fin m → Affine 79) : QTerm m → List (QTerm 79)
  | .constant c => [.constant c]
  | .linear c i => affineProduct [.constant c] (forms i)
  | .product c i j => scaleTerms c (affineProduct (forms i) (forms j))

def aesCoreSubstituteTerms {m : Nat} (forms : Fin m → Affine 79) :
    List (QTerm m) → List (QTerm 79)
  | [] => []
  | t :: rest => aesCoreSubstituteTerm forms t ++ aesCoreSubstituteTerms forms rest

theorem aes_core_substitute_eval {m : Nat} (forms : Fin m → Affine 79)
    (ts : List (QTerm m)) (z : Assignment 79)
    (h : ∀ i, affineEval (forms i) z = 0 ∨ affineEval (forms i) z = 1) :
    termsEval (aesCoreSubstituteTerms forms ts) z =
      termsEval ts (fun i => xagIntegerBit (affineEval (forms i) z)) := by
  have ht (t : QTerm m) : termsEval (aesCoreSubstituteTerm forms t) z =
      termEval (fun i => xagIntegerBit (affineEval (forms i) z)) t := by
    cases t with
    | constant c => simp [aesCoreSubstituteTerm, termsEval, termEval]
    | linear c i =>
      rw [aesCoreSubstituteTerm, affineProduct_eval]
      change affineEval [.constant c] z * affineEval (forms i) z =
        c * bit (xagIntegerBit (affineEval (forms i) z))
      rw [xag_integer_bit_reconstruction _ (h i)]
      simp [affineEval,linearTermEval]
    | product c i j =>
      rw [aesCoreSubstituteTerm, scale_terms_eval, affineProduct_eval]
      simp only [termEval, xag_integer_bit_reconstruction _ (h i),
        xag_integer_bit_reconstruction _ (h j), Int.mul_assoc]
  induction ts with
  | nil => rfl
  | cons t rest ih =>
    rw [aesCoreSubstituteTerms, termsEval_append, ht, ih]
    rfl

def aesCoreCacheFactor (i : Fin 10) : XagMaterializedFactor 79 :=
  aesCorePlanCache.get ⟨i.val, by change i.val < 10; exact i.isLt⟩

/-- Tags0..9 refer to the ten certified cache forms;tag10+i is physical port i. -/
def aesCoreTagForm (tag : Fin 89) : Affine 79 :=
  if h : tag.val < 10 then xagFactorAffine (aesCoreCacheFactor ⟨tag.val,h⟩)
  else [.linear 1 ⟨tag.val - 10, by omega⟩]

def aesCoreTagSupport (tag : Fin 89) : List Nat :=
  if h : tag.val < 10 then (aesCoreCacheFactor ⟨tag.val,h⟩).support.map Fin.val
  else [tag.val - 10]

/-- Nine multiplication records,in the exact relative order of the finite plan. -/
def aesCoreMulTags (r : Fin 9) (i : Fin 8) : Fin 89 :=
  let rows : List (List (Fin 89)) :=
    [[0,1,2,3,30,31,32,33], [14,15,10,11,34,35,36,37],
     [16,17,12,13,38,39,40,41], [8,9,0,1,57,58,59,60],
     [50,51,14,15,61,62,63,64], [52,53,16,17,65,66,67,68],
     [8,9,2,3,69,70,71,72], [50,51,10,11,73,74,75,76],
     [52,53,12,13,77,78,79,80]]
  ((rows[r.val]?.getD [])[i.val]?.getD 0)

def aesCoreInvTags (i : Fin 9) : Fin 89 :=
  ([4,5,6,7,50,51,52,53,54] : List (Fin 89))[i.val]?.getD 0

theorem aes_core_polynomial_port_tags :
    (List.ofFn fun r => (List.ofFn (aesCoreMulTags r)).map aesCoreTagSupport) =
      ((aesCorePlanExpected.2.2.1.filter (fun a => !a.1)).map
        (fun a => a.2.1 ++ a.2.2.1.map (fun i => [i]) ++ a.2.2.2.map (fun i => [i]))) ∧
    (List.ofFn aesCoreInvTags).map aesCoreTagSupport =
      [[0,4,20,21,24],[0,1,4,5,20,25],[1,3,5,7,20,21,28],
       [0,2,4,6,20,29],[40],[41],[42],[43],[44]] := by decide +kernel

def aesCoreRanges : List (Affine 79) := aesCorePlanCache.map xagFactorAffine

theorem aes_core_tag_boolean (z : Assignment 79)
    (h : ∀ row ∈ aesCoreRanges, affineEval row z = 0 ∨ affineEval row z = 1)
    (tag : Fin 89) : affineEval (aesCoreTagForm tag) z = 0 ∨
      affineEval (aesCoreTagForm tag) z = 1 := by
  unfold aesCoreTagForm
  split
  · apply h
    apply List.mem_map.mpr
    refine ⟨aesCoreCacheFactor ⟨tag.val,by assumption⟩, ?_, rfl⟩
    exact List.get_mem _ _
  · simp only [affineEval, List.map_cons, List.map_nil, List.sum_cons, List.sum_nil,
      linearTermEval, Int.one_mul, Int.add_zero]
    cases z ⟨tag.val - 10,by omega⟩ <;> simp [bit]

def aesCoreAtomTerms : List (QTerm 79) :=
  aesCoreSubstituteTerms (fun i => aesCoreTagForm (aesCoreInvTags i)) currentGF16Terms ++
    (List.ofFn fun r => aesCoreSubstituteTerms
      (fun i => aesCoreTagForm (aesCoreMulTags r i)) currentGF4Terms).flatten

theorem aes_core_atom_terms_nonnegative (z : Assignment 79)
    (h : ∀ row ∈ aesCoreRanges, affineEval row z = 0 ∨ affineEval row z = 1) :
    0 ≤ termsEval aesCoreAtomTerms z := by
  have hf := aes_core_tag_boolean z h
  have hi : 0 ≤ termsEval (aesCoreSubstituteTerms
      (fun i => aesCoreTagForm (aesCoreInvTags i)) currentGF16Terms) z := by
    rw [aes_core_substitute_eval _ _ _ (fun i => hf (aesCoreInvTags i))]
    exact tower_gf16_terms_nonnegative _
  have hm : 0 ≤ termsEval ((List.ofFn fun r => aesCoreSubstituteTerms
      (fun i => aesCoreTagForm (aesCoreMulTags r i)) currentGF4Terms).flatten) z := by
    rw [xag_terms_eval_flatten]
    apply list_sum_nonnegative
    intro value hv
    obtain ⟨ts,ht,rfl⟩ := List.mem_map.mp hv
    obtain ⟨r,rfl⟩ := List.mem_ofFn.mp ht
    rw [aes_core_substitute_eval _ _ _ (fun i => hf (aesCoreMulTags r i))]
    exact tower_gf4_terms_nonnegative _
  rw [aesCoreAtomTerms,termsEval_append]
  omega

/-- Actual output affine equations:materialized support minus external y0..y7. -/
def aesCoreOutputRows : List (Affine 79) :=
  List.ofFn fun i : Fin 8 => affineDifference
    (xagFactorAffine (aesCorePlanOutputFactors.get ⟨i.val,by change i.val < 8;exact i.isLt⟩))
    [.linear 1 ⟨i.val + 8,by omega⟩]

def aesCoreAtomQubo : Quadratic 79 := termsCompile aesCoreAtomTerms

/-- The bound is the exact sum of absolute COLLECTED upper-triangular coefficients. -/
def aesCoreAtomBound : Nat := xagCanonicalCoefficientBound aesCoreAtomQubo

def aesCorePolynomial : Quadratic 79 :=
  xagDirectAssemblyQubo aesCoreAtomQubo aesCoreRanges aesCoreOutputRows aesCoreAtomBound

theorem aes_core_polynomial_eval (z : Assignment 79) :
    aesCorePolynomial.eval z = termsEval aesCoreAtomTerms z +
      termsEval (xagSquareRowsTerms aesCoreOutputRows) z +
      xagDominanceWeight aesCoreAtomBound *
        xagRangeGuard (aesCoreRanges.map (fun row => affineEval row z)) := by
  rw [aesCorePolynomial, xag_direct_assembly_eval, aesCoreAtomQubo, termsCompile_correct]

theorem aes_core_polynomial_nonnegative (z : Assignment 79) :
    0 ≤ aesCorePolynomial.eval z := by
  apply xag_direct_assembly_nonnegative _ _ _ _ _ rfl
  intro h
  rw [aesCoreAtomQubo,termsCompile_correct]
  exact aes_core_atom_terms_nonnegative z h

theorem aes_core_polynomial_zero_iff (z : Assignment 79) :
    aesCorePolynomial.eval z = 0 ↔
      (∀ row ∈ aesCoreRanges, affineEval row z = 0 ∨ affineEval row z = 1) ∧
      termsEval aesCoreAtomTerms z = 0 ∧
      (∀ row ∈ aesCoreOutputRows, affineEval row z = 0) := by
  have h := xag_direct_assembly_zero_iff aesCoreAtomQubo aesCoreRanges
    aesCoreOutputRows aesCoreAtomBound z rfl (fun hc => by
      rw [aesCoreAtomQubo,termsCompile_correct]
      exact aes_core_atom_terms_nonnegative z hc)
  simpa only [aesCorePolynomial,aesCoreAtomQubo,termsCompile_correct] using h

end CryptoQUBO
