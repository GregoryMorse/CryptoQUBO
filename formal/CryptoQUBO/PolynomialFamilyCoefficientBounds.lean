module
public import CryptoQUBO.AesStructuralRoundCoefficientBounds
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO
attribute [local irreducible] termsCompile

/- Coefficient-only family composition. The semantic constraint field is absent:
these statements apply to the actual heterogeneous polynomial layout itself. -/

theorem polynomial_family_qubo_join {n : Nat} (c : PolynomialConstraint n)
    (cs : List (PolynomialConstraint n)) (x : Assignment n)
    (s : Assignment c.auxiliaryCount)
    (t : Assignment (polynomialFamilyAuxiliaryCount cs)) :
    (polynomialFamilyQubo (c::cs)).eval
        (joinAssignment x (joinAssignment s t)) =
      c.qubo.eval (joinAssignment x s) +
      (polynomialFamilyQubo cs).eval (joinAssignment x t) := by
  change (termsCompile
      (reindexTerms (familyLeftWires n c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs))
        (quadraticTermList c.qubo) ++
      reindexTerms (familyTailWires n c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs))
        (polynomialFamilyTerms cs))).eval (joinAssignment x (joinAssignment s t)) = _
  rw [termsCompile_correct,termsEval_append,reindex_terms_eval,reindex_terms_eval,
    family_left_wires_assignment,family_tail_wires_assignment,quadratic_term_list_eval]
  rw [polynomialFamilyQubo,termsCompile_correct]


theorem polynomial_family_constant_cons {n : Nat} (c : PolynomialConstraint n)
    (cs : List (PolynomialConstraint n)) :
    (polynomialFamilyQubo (c::cs)).constant =
      c.qubo.constant + (polynomialFamilyQubo cs).constant := by
  let F : Quadratic (n+(c.auxiliaryCount+polynomialFamilyAuxiliaryCount cs)) := polynomialFamilyQubo (c::cs)
  change F.constant =
      c.qubo.constant + (polynomialFamilyQubo cs).constant

  have h := polynomial_family_qubo_join c cs (coefficientZeroAssignment n)
    (coefficientZeroAssignment c.auxiliaryCount)
    (coefficientZeroAssignment (polynomialFamilyAuxiliaryCount cs))
  change F.eval (joinAssignment (coefficientZeroAssignment n) (joinAssignment (coefficientZeroAssignment c.auxiliaryCount) (coefficientZeroAssignment (polynomialFamilyAuxiliaryCount cs)))) = _ at h
  rw [coefficient_zero_join,coefficient_zero_join,coefficient_zero_join,
    coefficient_zero_join,quadratic_coefficient_zero_eval,
    quadratic_coefficient_zero_eval,quadratic_coefficient_zero_eval] at h
  exact h

theorem polynomial_family_logical_linear_cons {n : Nat} (c : PolynomialConstraint n)
    (cs : List (PolynomialConstraint n)) (v : Fin n) :
    (polynomialFamilyQubo (c::cs)).linear
        (inputIndex n (polynomialFamilyAuxiliaryCount (c::cs)) v) =
      c.qubo.linear (inputIndex n c.auxiliaryCount v) +
        (polynomialFamilyQubo cs).linear (inputIndex n (polynomialFamilyAuxiliaryCount cs) v) := by
  let F : Quadratic (n+(c.auxiliaryCount+polynomialFamilyAuxiliaryCount cs)) := polynomialFamilyQubo (c::cs)
  change F.linear
        (inputIndex n ((c.auxiliaryCount+polynomialFamilyAuxiliaryCount cs)) v) =
      c.qubo.linear (inputIndex n c.auxiliaryCount v) +
        (polynomialFamilyQubo cs).linear (inputIndex n (polynomialFamilyAuxiliaryCount cs) v)
  have hconst : F.constant=c.qubo.constant+(polynomialFamilyQubo cs).constant := polynomial_family_constant_cons c cs
  have h := polynomial_family_qubo_join c cs (coefficientOneAssignment v)
    (coefficientZeroAssignment c.auxiliaryCount)
    (coefficientZeroAssignment (polynomialFamilyAuxiliaryCount cs))
  change F.eval (joinAssignment (coefficientOneAssignment v) (joinAssignment (coefficientZeroAssignment c.auxiliaryCount) (coefficientZeroAssignment (polynomialFamilyAuxiliaryCount cs)))) = _ at h
  rw [coefficient_zero_join,coefficient_one_join_input,coefficient_one_join_input,
    coefficient_one_join_input,quadratic_coefficient_one_eval,
    quadratic_coefficient_one_eval,quadratic_coefficient_one_eval,
    hconst] at h
  omega

theorem polynomial_family_logical_linear_sum {n : Nat}
    (cs : List (PolynomialConstraint n)) (v : Fin n) :
    (polynomialFamilyQubo cs).linear (inputIndex n (polynomialFamilyAuxiliaryCount cs) v) =
      (cs.map (fun c : PolynomialConstraint n => c.qubo.linear (inputIndex n c.auxiliaryCount v))).sum := by
  induction cs with
  | nil => simp [polynomialFamilyQubo,polynomialFamilyTerms,termsCompile,quadZero]
  | cons c cs ih =>
    rw [polynomial_family_logical_linear_cons,ih]
    rfl

theorem polynomial_family_logical_pair_cons {n : Nat} (c : PolynomialConstraint n)
    (cs : List (PolynomialConstraint n)) (i j : Fin n) (hij : i.val < j.val) :
    (polynomialFamilyQubo (c::cs)).pair
        (inputIndex n (polynomialFamilyAuxiliaryCount (c::cs)) i)
        (inputIndex n (polynomialFamilyAuxiliaryCount (c::cs)) j) =
      c.qubo.pair (inputIndex n c.auxiliaryCount i) (inputIndex n c.auxiliaryCount j) +
      (polynomialFamilyQubo cs).pair (inputIndex n (polynomialFamilyAuxiliaryCount cs) i)
        (inputIndex n (polynomialFamilyAuxiliaryCount cs) j) := by
  let F : Quadratic (n+(c.auxiliaryCount+polynomialFamilyAuxiliaryCount cs)) := polynomialFamilyQubo (c::cs)
  change F.pair
        (inputIndex n ((c.auxiliaryCount+polynomialFamilyAuxiliaryCount cs)) i)
        (inputIndex n ((c.auxiliaryCount+polynomialFamilyAuxiliaryCount cs)) j) =
      c.qubo.pair (inputIndex n c.auxiliaryCount i) (inputIndex n c.auxiliaryCount j) +
      (polynomialFamilyQubo cs).pair (inputIndex n (polynomialFamilyAuxiliaryCount cs) i)
        (inputIndex n (polynomialFamilyAuxiliaryCount cs) j)
  have hconst : F.constant=c.qubo.constant+(polynomialFamilyQubo cs).constant := polynomial_family_constant_cons c cs
  have hlin : ∀ v : Fin n, F.linear (inputIndex n (c.auxiliaryCount+polynomialFamilyAuxiliaryCount cs) v)=c.qubo.linear (inputIndex n c.auxiliaryCount v)+(polynomialFamilyQubo cs).linear (inputIndex n (polynomialFamilyAuxiliaryCount cs) v) := polynomial_family_logical_linear_cons c cs
  have h := polynomial_family_qubo_join c cs (coefficientTwoAssignment i j)
    (coefficientZeroAssignment c.auxiliaryCount)
    (coefficientZeroAssignment (polynomialFamilyAuxiliaryCount cs))
  change F.eval (joinAssignment (coefficientTwoAssignment i j) (joinAssignment (coefficientZeroAssignment c.auxiliaryCount) (coefficientZeroAssignment (polynomialFamilyAuxiliaryCount cs)))) = _ at h
  rw [coefficient_zero_join,coefficient_two_join_input,coefficient_two_join_input,
    coefficient_two_join_input] at h
  rw [quadratic_coefficient_two_eval F
      (inputIndex n _ i) (inputIndex n _ j) hij,
    quadratic_coefficient_two_eval c.qubo (inputIndex n _ i) (inputIndex n _ j) hij,
    quadratic_coefficient_two_eval (polynomialFamilyQubo cs) (inputIndex n _ i) (inputIndex n _ j) hij,
    hconst,hlin,
    hlin] at h
  omega

theorem polynomial_family_logical_pair_sum {n : Nat}
    (cs : List (PolynomialConstraint n)) (i j : Fin n) (hij : i.val < j.val) :
    (polynomialFamilyQubo cs).pair (inputIndex n (polynomialFamilyAuxiliaryCount cs) i)
        (inputIndex n (polynomialFamilyAuxiliaryCount cs) j) =
      (cs.map (fun c : PolynomialConstraint n => c.qubo.pair (inputIndex n c.auxiliaryCount i)
        (inputIndex n c.auxiliaryCount j))).sum := by
  induction cs with
  | nil => simp [polynomialFamilyQubo,polynomialFamilyTerms,termsCompile,quadZero]
  | cons c cs ih =>
    rw [polynomial_family_logical_pair_cons _ _ _ _ hij,ih]
    rfl

theorem polynomial_family_auxiliary_linear_head {n : Nat} (c : PolynomialConstraint n)
    (cs : List (PolynomialConstraint n)) (i : Fin c.auxiliaryCount) :
    (polynomialFamilyQubo (c::cs)).linear
        (auxIndex n (polynomialFamilyAuxiliaryCount (c::cs))
          (inputIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) i)) =
      c.qubo.linear (auxIndex n c.auxiliaryCount i) := by
  let F : Quadratic (n+(c.auxiliaryCount+polynomialFamilyAuxiliaryCount cs)) := polynomialFamilyQubo (c::cs)
  change F.linear
        (auxIndex n ((c.auxiliaryCount+polynomialFamilyAuxiliaryCount cs))
          (inputIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) i)) =
      c.qubo.linear (auxIndex n c.auxiliaryCount i)
  have hconst : F.constant=c.qubo.constant+(polynomialFamilyQubo cs).constant := polynomial_family_constant_cons c cs
  have h := polynomial_family_qubo_join c cs (coefficientZeroAssignment n)
    (coefficientOneAssignment i) (coefficientZeroAssignment (polynomialFamilyAuxiliaryCount cs))
  change F.eval (joinAssignment (coefficientZeroAssignment n) (joinAssignment (coefficientOneAssignment i) (coefficientZeroAssignment (polynomialFamilyAuxiliaryCount cs)))) = _ at h
  rw [coefficient_one_join_input,coefficient_one_join_aux,coefficient_one_join_aux,
    coefficient_zero_join,quadratic_coefficient_one_eval,quadratic_coefficient_one_eval,
    quadratic_coefficient_zero_eval,hconst] at h
  omega

theorem polynomial_family_auxiliary_linear_tail {n : Nat} (c : PolynomialConstraint n)
    (cs : List (PolynomialConstraint n)) (i : Fin (polynomialFamilyAuxiliaryCount cs)) :
    (polynomialFamilyQubo (c::cs)).linear
        (auxIndex n (polynomialFamilyAuxiliaryCount (c::cs))
          (auxIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) i)) =
      (polynomialFamilyQubo cs).linear (auxIndex n (polynomialFamilyAuxiliaryCount cs) i) := by
  let F : Quadratic (n+(c.auxiliaryCount+polynomialFamilyAuxiliaryCount cs)) := polynomialFamilyQubo (c::cs)
  change F.linear
        (auxIndex n ((c.auxiliaryCount+polynomialFamilyAuxiliaryCount cs))
          (auxIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) i)) =
      (polynomialFamilyQubo cs).linear (auxIndex n (polynomialFamilyAuxiliaryCount cs) i)
  have hconst : F.constant=c.qubo.constant+(polynomialFamilyQubo cs).constant := polynomial_family_constant_cons c cs
  have h := polynomial_family_qubo_join c cs (coefficientZeroAssignment n)
    (coefficientZeroAssignment c.auxiliaryCount) (coefficientOneAssignment i)
  change F.eval (joinAssignment (coefficientZeroAssignment n) (joinAssignment (coefficientZeroAssignment c.auxiliaryCount) (coefficientOneAssignment i))) = _ at h
  rw [coefficient_one_join_aux,coefficient_one_join_aux,coefficient_one_join_aux,
    coefficient_zero_join,quadratic_coefficient_one_eval,quadratic_coefficient_zero_eval,
    quadratic_coefficient_one_eval,hconst] at h
  omega

theorem polynomial_family_mixed_pair_head {n : Nat} (c : PolynomialConstraint n)
    (cs : List (PolynomialConstraint n)) (i : Fin n) (j : Fin c.auxiliaryCount) :
    (polynomialFamilyQubo (c::cs)).pair (inputIndex n _ i)
      (auxIndex n _ (inputIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) j)) =
      c.qubo.pair (inputIndex n _ i) (auxIndex n _ j) := by
  let F : Quadratic (n+(c.auxiliaryCount+polynomialFamilyAuxiliaryCount cs)) := polynomialFamilyQubo (c::cs)
  change F.pair (inputIndex n _ i)
      (auxIndex n _ (inputIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) j)) =
      c.qubo.pair (inputIndex n _ i) (auxIndex n _ j)
  have hconst : F.constant=c.qubo.constant+(polynomialFamilyQubo cs).constant := polynomial_family_constant_cons c cs
  have hlin : ∀ v : Fin n, F.linear (inputIndex n (c.auxiliaryCount+polynomialFamilyAuxiliaryCount cs) v)=c.qubo.linear (inputIndex n c.auxiliaryCount v)+(polynomialFamilyQubo cs).linear (inputIndex n (polynomialFamilyAuxiliaryCount cs) v) := polynomial_family_logical_linear_cons c cs
  have hleft : ∀ v : Fin c.auxiliaryCount, F.linear (auxIndex n (c.auxiliaryCount+polynomialFamilyAuxiliaryCount cs) (inputIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) v))=c.qubo.linear (auxIndex n c.auxiliaryCount v) := polynomial_family_auxiliary_linear_head c cs
  have h := polynomial_family_qubo_join c cs (coefficientOneAssignment i)
    (coefficientOneAssignment j) (coefficientZeroAssignment (polynomialFamilyAuxiliaryCount cs))
  change F.eval (joinAssignment (coefficientOneAssignment i) (joinAssignment (coefficientOneAssignment j) (coefficientZeroAssignment (polynomialFamilyAuxiliaryCount cs)))) = _ at h
  rw [coefficient_one_join_input,coefficient_one_join_both,coefficient_one_join_both,
    coefficient_one_join_input] at h
  have ho : (inputIndex n ((c.auxiliaryCount+polynomialFamilyAuxiliaryCount cs)) i).val <
      (auxIndex n _ (inputIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) j)).val := by
    have hi := i.isLt; simp only [inputIndex,auxIndex]; omega
  have hc : (inputIndex n c.auxiliaryCount i).val < (auxIndex n c.auxiliaryCount j).val := by
    have hi := i.isLt; simp only [inputIndex,auxIndex]; omega
  rw [quadratic_coefficient_two_eval _ _ _ ho,quadratic_coefficient_two_eval _ _ _ hc,
    quadratic_coefficient_one_eval,hconst,
    hlin,hleft] at h
  omega

theorem polynomial_family_mixed_pair_tail {n : Nat} (c : PolynomialConstraint n)
    (cs : List (PolynomialConstraint n)) (i : Fin n) (j : Fin (polynomialFamilyAuxiliaryCount cs)) :
    (polynomialFamilyQubo (c::cs)).pair (inputIndex n _ i)
      (auxIndex n _ (auxIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) j)) =
      (polynomialFamilyQubo cs).pair (inputIndex n _ i) (auxIndex n _ j) := by
  let F : Quadratic (n+(c.auxiliaryCount+polynomialFamilyAuxiliaryCount cs)) := polynomialFamilyQubo (c::cs)
  change F.pair (inputIndex n _ i)
      (auxIndex n _ (auxIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) j)) =
      (polynomialFamilyQubo cs).pair (inputIndex n _ i) (auxIndex n _ j)
  have hconst : F.constant=c.qubo.constant+(polynomialFamilyQubo cs).constant := polynomial_family_constant_cons c cs
  have hlin : ∀ v : Fin n, F.linear (inputIndex n (c.auxiliaryCount+polynomialFamilyAuxiliaryCount cs) v)=c.qubo.linear (inputIndex n c.auxiliaryCount v)+(polynomialFamilyQubo cs).linear (inputIndex n (polynomialFamilyAuxiliaryCount cs) v) := polynomial_family_logical_linear_cons c cs
  have hright : ∀ v : Fin (polynomialFamilyAuxiliaryCount cs), F.linear (auxIndex n (c.auxiliaryCount+polynomialFamilyAuxiliaryCount cs) (auxIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) v))=(polynomialFamilyQubo cs).linear (auxIndex n (polynomialFamilyAuxiliaryCount cs) v) := polynomial_family_auxiliary_linear_tail c cs
  have h := polynomial_family_qubo_join c cs (coefficientOneAssignment i)
    (coefficientZeroAssignment c.auxiliaryCount) (coefficientOneAssignment j)
  change F.eval (joinAssignment (coefficientOneAssignment i) (joinAssignment (coefficientZeroAssignment c.auxiliaryCount) (coefficientOneAssignment j))) = _ at h
  rw [coefficient_one_join_aux,coefficient_one_join_both,coefficient_one_join_input,
    coefficient_one_join_both] at h
  have ho : (inputIndex n ((c.auxiliaryCount+polynomialFamilyAuxiliaryCount cs)) i).val <
      (auxIndex n _ (auxIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) j)).val := by
    have hi := i.isLt; simp only [inputIndex,auxIndex]; omega
  have ht : (inputIndex n (polynomialFamilyAuxiliaryCount cs) i).val <
      (auxIndex n (polynomialFamilyAuxiliaryCount cs) j).val := by
    have hi := i.isLt; simp only [inputIndex,auxIndex]; omega
  rw [quadratic_coefficient_two_eval _ _ _ ho,quadratic_coefficient_one_eval,
    quadratic_coefficient_two_eval _ _ _ ht,hconst,
    hlin,hright] at h
  omega

theorem polynomial_family_auxiliary_pair_head {n : Nat} (c : PolynomialConstraint n)
    (cs : List (PolynomialConstraint n)) (i j : Fin c.auxiliaryCount) (hij : i.val<j.val) :
    (polynomialFamilyQubo (c::cs)).pair
      (auxIndex n _ (inputIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) i))
      (auxIndex n _ (inputIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) j)) =
      c.qubo.pair (auxIndex n _ i) (auxIndex n _ j) := by
  let F : Quadratic (n+(c.auxiliaryCount+polynomialFamilyAuxiliaryCount cs)) := polynomialFamilyQubo (c::cs)
  change F.pair
      (auxIndex n _ (inputIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) i))
      (auxIndex n _ (inputIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) j)) =
      c.qubo.pair (auxIndex n _ i) (auxIndex n _ j)
  have hconst : F.constant=c.qubo.constant+(polynomialFamilyQubo cs).constant := polynomial_family_constant_cons c cs
  have hleft : ∀ v : Fin c.auxiliaryCount, F.linear (auxIndex n (c.auxiliaryCount+polynomialFamilyAuxiliaryCount cs) (inputIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) v))=c.qubo.linear (auxIndex n c.auxiliaryCount v) := polynomial_family_auxiliary_linear_head c cs
  have h := polynomial_family_qubo_join c cs (coefficientZeroAssignment n)
    (coefficientTwoAssignment i j) (coefficientZeroAssignment (polynomialFamilyAuxiliaryCount cs))
  change F.eval (joinAssignment (coefficientZeroAssignment n) (joinAssignment (coefficientTwoAssignment i j) (coefficientZeroAssignment (polynomialFamilyAuxiliaryCount cs)))) = _ at h
  rw [coefficient_two_join_input,coefficient_two_join_aux,coefficient_two_join_aux,
    coefficient_zero_join] at h
  have ho : (auxIndex n ((c.auxiliaryCount+polynomialFamilyAuxiliaryCount cs))
      (inputIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) i)).val <
      (auxIndex n _ (inputIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) j)).val := by
    simp only [auxIndex,inputIndex]; omega
  have hc : (auxIndex n c.auxiliaryCount i).val < (auxIndex n c.auxiliaryCount j).val := by
    simp only [auxIndex]; omega
  rw [quadratic_coefficient_two_eval _ _ _ ho,quadratic_coefficient_two_eval _ _ _ hc,
    quadratic_coefficient_zero_eval,hconst,
    hleft,hleft] at h
  omega

theorem polynomial_family_auxiliary_pair_tail {n : Nat} (c : PolynomialConstraint n)
    (cs : List (PolynomialConstraint n)) (i j : Fin (polynomialFamilyAuxiliaryCount cs))
    (hij : i.val<j.val) :
    (polynomialFamilyQubo (c::cs)).pair
      (auxIndex n _ (auxIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) i))
      (auxIndex n _ (auxIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) j)) =
      (polynomialFamilyQubo cs).pair (auxIndex n _ i) (auxIndex n _ j) := by
  let F : Quadratic (n+(c.auxiliaryCount+polynomialFamilyAuxiliaryCount cs)) := polynomialFamilyQubo (c::cs)
  change F.pair
      (auxIndex n _ (auxIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) i))
      (auxIndex n _ (auxIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) j)) =
      (polynomialFamilyQubo cs).pair (auxIndex n _ i) (auxIndex n _ j)
  have hconst : F.constant=c.qubo.constant+(polynomialFamilyQubo cs).constant := polynomial_family_constant_cons c cs
  have hright : ∀ v : Fin (polynomialFamilyAuxiliaryCount cs), F.linear (auxIndex n (c.auxiliaryCount+polynomialFamilyAuxiliaryCount cs) (auxIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) v))=(polynomialFamilyQubo cs).linear (auxIndex n (polynomialFamilyAuxiliaryCount cs) v) := polynomial_family_auxiliary_linear_tail c cs
  have h := polynomial_family_qubo_join c cs (coefficientZeroAssignment n)
    (coefficientZeroAssignment c.auxiliaryCount) (coefficientTwoAssignment i j)
  change F.eval (joinAssignment (coefficientZeroAssignment n) (joinAssignment (coefficientZeroAssignment c.auxiliaryCount) (coefficientTwoAssignment i j))) = _ at h
  rw [coefficient_two_join_aux,coefficient_zero_join,coefficient_two_join_aux,
    coefficient_two_join_aux] at h
  have ho : (auxIndex n ((c.auxiliaryCount+polynomialFamilyAuxiliaryCount cs))
      (auxIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) i)).val <
      (auxIndex n _ (auxIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) j)).val := by
    simp only [auxIndex]; omega
  have ht : (auxIndex n (polynomialFamilyAuxiliaryCount cs) i).val <
      (auxIndex n (polynomialFamilyAuxiliaryCount cs) j).val := by simp only [auxIndex]; omega
  rw [quadratic_coefficient_two_eval _ _ _ ho,quadratic_coefficient_zero_eval,
    quadratic_coefficient_two_eval _ _ _ ht,hconst,
    hright,hright] at h
  omega

theorem polynomial_family_cross_owner_pair_zero {n : Nat} (c : PolynomialConstraint n)
    (cs : List (PolynomialConstraint n)) (i : Fin c.auxiliaryCount)
    (j : Fin (polynomialFamilyAuxiliaryCount cs)) :
    (polynomialFamilyQubo (c::cs)).pair
      (auxIndex n _ (inputIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) i))
      (auxIndex n _ (auxIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) j)) = 0 := by
  let F : Quadratic (n+(c.auxiliaryCount+polynomialFamilyAuxiliaryCount cs)) := polynomialFamilyQubo (c::cs)
  change F.pair
      (auxIndex n _ (inputIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) i))
      (auxIndex n _ (auxIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) j)) = 0
  have hconst : F.constant=c.qubo.constant+(polynomialFamilyQubo cs).constant := polynomial_family_constant_cons c cs
  have hleft : ∀ v : Fin c.auxiliaryCount, F.linear (auxIndex n (c.auxiliaryCount+polynomialFamilyAuxiliaryCount cs) (inputIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) v))=c.qubo.linear (auxIndex n c.auxiliaryCount v) := polynomial_family_auxiliary_linear_head c cs
  have hright : ∀ v : Fin (polynomialFamilyAuxiliaryCount cs), F.linear (auxIndex n (c.auxiliaryCount+polynomialFamilyAuxiliaryCount cs) (auxIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) v))=(polynomialFamilyQubo cs).linear (auxIndex n (polynomialFamilyAuxiliaryCount cs) v) := polynomial_family_auxiliary_linear_tail c cs
  have h := polynomial_family_qubo_join c cs (coefficientZeroAssignment n)
    (coefficientOneAssignment i) (coefficientOneAssignment j)
  change F.eval (joinAssignment (coefficientZeroAssignment n) (joinAssignment (coefficientOneAssignment i) (coefficientOneAssignment j))) = _ at h
  rw [coefficient_one_join_both,coefficient_two_join_aux,coefficient_one_join_aux,
    coefficient_one_join_aux] at h
  have ho : (auxIndex n ((c.auxiliaryCount+polynomialFamilyAuxiliaryCount cs))
      (inputIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) i)).val <
      (auxIndex n _ (auxIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) j)).val := by
    have hi := i.isLt; simp only [inputIndex,auxIndex]; omega
  rw [quadratic_coefficient_two_eval _ _ _ ho,quadratic_coefficient_one_eval,
    quadratic_coefficient_one_eval,hconst,
    hleft,hright] at h
  omega

theorem polynomial_family_auxiliary_linear_bound_general {n : Nat}
    (cs : List (PolynomialConstraint n)) (b : Nat)
    (hb : ∀ c∈cs, ∀ i : Fin c.auxiliaryCount,
      (c.qubo.linear (auxIndex n c.auxiliaryCount i)).natAbs≤b) :
    ∀ i : Fin (polynomialFamilyAuxiliaryCount cs),
      ((polynomialFamilyQubo cs).linear (auxIndex n (polynomialFamilyAuxiliaryCount cs) i)).natAbs≤b := by
  induction cs with
  | nil => intro i; exact Fin.elim0 i
  | cons c cs ih =>
    intro i
    by_cases hi : i.val<c.auxiliaryCount
    · let u : Fin c.auxiliaryCount := ⟨i.val,hi⟩
      have he : i=inputIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) u := rfl
      rw [he,polynomial_family_auxiliary_linear_head]
      exact hb c (by simp) u
    · let u : Fin (polynomialFamilyAuxiliaryCount cs) := ⟨i.val-c.auxiliaryCount,by
        have h := i.isLt
        change i.val<c.auxiliaryCount+polynomialFamilyAuxiliaryCount cs at h
        omega⟩
      have he : i=auxIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) u := by
        apply Fin.ext; simp only [auxIndex,u]; omega
      rw [he,polynomial_family_auxiliary_linear_tail]
      exact ih (fun d hd => hb d (by simp [hd])) u

theorem polynomial_family_auxiliary_value_of_mem {n : Nat}
    (cs : List (PolynomialConstraint n)) (c : PolynomialConstraint n) (hc : c∈cs)
    (i : Fin c.auxiliaryCount) :
    ∃ j : Fin (polynomialFamilyAuxiliaryCount cs),
      (polynomialFamilyQubo cs).linear (auxIndex n _ j)=c.qubo.linear (auxIndex n _ i) := by
  induction cs with
  | nil => simp at hc
  | cons d ds ih =>
    rcases List.mem_cons.mp hc with h | h
    · subst d
      exact ⟨inputIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount ds) i,
        polynomial_family_auxiliary_linear_head c ds i⟩
    · obtain ⟨j,hj⟩ := ih h
      refine ⟨auxIndex d.auxiliaryCount (polynomialFamilyAuxiliaryCount ds) j,?_⟩
      rw [polynomial_family_auxiliary_linear_tail]
      exact hj

theorem polynomial_family_mixed_pair_bound_general {n : Nat} (cs : List (PolynomialConstraint n)) (b : Nat)
    (hb : ∀ c∈cs, ∀ i : Fin n, ∀ j : Fin c.auxiliaryCount,
      (c.qubo.pair (inputIndex n _ i) (auxIndex n _ j)).natAbs ≤ b) :
    ∀ i : Fin n, ∀ j : Fin (polynomialFamilyAuxiliaryCount cs),
      ((polynomialFamilyQubo cs).pair (inputIndex n _ i) (auxIndex n _ j)).natAbs ≤ b := by
  induction cs with
  | nil => intro i j; exact Fin.elim0 j
  | cons c cs ih =>
    have hc (u : Fin c.auxiliaryCount) : Fin.castAdd (polynomialFamilyAuxiliaryCount cs) u =
        inputIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) u := rfl
    have ht (u : Fin (polynomialFamilyAuxiliaryCount cs)) : Fin.natAdd c.auxiliaryCount u =
        auxIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) u := rfl
    intro i
    refine Fin.addCases ?_ ?_
    · intro j
      simp only [hc]
      rw [polynomial_family_mixed_pair_head]
      exact hb c (by simp) i j
    · intro j
      simp only [ht]
      rw [polynomial_family_mixed_pair_tail]
      exact ih (fun d hd => hb d (by simp [hd])) i j

theorem polynomial_family_auxiliary_pair_bound_general {n : Nat} (cs : List (PolynomialConstraint n)) (b : Nat)
    (hb : ∀ c∈cs, ∀ i j : Fin c.auxiliaryCount, i.val<j.val →
      (c.qubo.pair (auxIndex n _ i) (auxIndex n _ j)).natAbs ≤ b) :
    ∀ i j : Fin (polynomialFamilyAuxiliaryCount cs), i.val<j.val →
      ((polynomialFamilyQubo cs).pair (auxIndex n _ i) (auxIndex n _ j)).natAbs ≤ b := by
  induction cs with
  | nil => intro i; exact Fin.elim0 i
  | cons c cs ih =>
    have hc (u : Fin c.auxiliaryCount) : Fin.castAdd (polynomialFamilyAuxiliaryCount cs) u =
        inputIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) u := rfl
    have ht (u : Fin (polynomialFamilyAuxiliaryCount cs)) : Fin.natAdd c.auxiliaryCount u =
        auxIndex c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs) u := rfl
    intro i
    refine Fin.addCases ?_ ?_ i
    · intro u j
      refine Fin.addCases ?_ ?_ j
      · intro v huv
        simp only [hc]
        rw [polynomial_family_auxiliary_pair_head _ _ _ _ huv]
        exact hb c (by simp) u v huv
      · intro v _
        simp only [hc,ht]
        rw [polynomial_family_cross_owner_pair_zero]
        exact Nat.zero_le b
    · intro u j
      refine Fin.addCases ?_ ?_ j
      · intro v huv
        have hv := v.isLt
        change c.auxiliaryCount+u.val<v.val at huv
        omega
      · intro v huv
        have huv' : u.val<v.val := by change c.auxiliaryCount+u.val<c.auxiliaryCount+v.val at huv; omega
        simp only [ht]
        rw [polynomial_family_auxiliary_pair_tail _ _ _ _ huv']
        exact ih (fun d hd => hb d (by simp [hd])) u v huv'

/-- Full merged family bounds from its actual logical sums and private owners.
There is no multiplier on private bounds and no disjointness assumption on logical wires. -/
theorem polynomial_family_all_coefficient_bounds {n : Nat}
    (cs : List (PolynomialConstraint n)) (diagonal pair : Nat)
    (hl : ∀ i : Fin n,
      ((cs.map (fun c : PolynomialConstraint n => c.qubo.linear (inputIndex n c.auxiliaryCount i))).sum).natAbs≤diagonal)
    (hp : ∀ i j : Fin n, i.val<j.val →
      ((cs.map (fun c : PolynomialConstraint n => c.qubo.pair (inputIndex n c.auxiliaryCount i)
        (inputIndex n c.auxiliaryCount j))).sum).natAbs≤pair)
    (ha : ∀ c∈cs, ∀ i : Fin c.auxiliaryCount,
      (c.qubo.linear (auxIndex n c.auxiliaryCount i)).natAbs≤diagonal)
    (hm : ∀ c∈cs, ∀ i : Fin n, ∀ j : Fin c.auxiliaryCount,
      (c.qubo.pair (inputIndex n _ i) (auxIndex n _ j)).natAbs≤pair)
    (hb : ∀ c∈cs, ∀ i j : Fin c.auxiliaryCount, i.val<j.val →
      (c.qubo.pair (auxIndex n _ i) (auxIndex n _ j)).natAbs≤pair) :
    (∀ i, ((polynomialFamilyQubo cs).linear i).natAbs≤diagonal) ∧
    (∀ i j, i.val<j.val → ((polynomialFamilyQubo cs).pair i j).natAbs≤pair) := by
  have hdiag : ∀ i : Fin n,
      ((polynomialFamilyQubo cs).linear (inputIndex n _ i)).natAbs≤diagonal := by
    intro i
    rw [polynomial_family_logical_linear_sum]
    exact hl i
  have haux := polynomial_family_auxiliary_linear_bound_general cs diagonal ha
  have hmix := polynomial_family_mixed_pair_bound_general cs pair hm
  have hpriv := polynomial_family_auxiliary_pair_bound_general cs pair hb
  constructor
  · exact Fin.addCases hdiag haux
  · intro i j hij
    by_cases hi : i.val<n
    · let u : Fin n := ⟨i.val,hi⟩
      have he : i=inputIndex n (polynomialFamilyAuxiliaryCount cs) u := rfl
      rw [he]
      by_cases hj : j.val<n
      · let v : Fin n := ⟨j.val,hj⟩
        have he' : j=inputIndex n (polynomialFamilyAuxiliaryCount cs) v := rfl
        rw [he',polynomial_family_logical_pair_sum cs u v hij]
        exact hp u v hij
      · let v : Fin (polynomialFamilyAuxiliaryCount cs) := ⟨j.val-n,by
          have h:=j.isLt; omega⟩
        have he' : j=auxIndex n (polynomialFamilyAuxiliaryCount cs) v := by
          apply Fin.ext; simp only [auxIndex,v]; omega
        rw [he']
        exact hmix u v
    · have hj : ¬j.val<n := by omega
      let u : Fin (polynomialFamilyAuxiliaryCount cs) := ⟨i.val-n,by
        have h:=i.isLt; omega⟩
      let v : Fin (polynomialFamilyAuxiliaryCount cs) := ⟨j.val-n,by
        have h:=j.isLt; omega⟩
      have he : i=auxIndex n (polynomialFamilyAuxiliaryCount cs) u := by
        apply Fin.ext; simp only [auxIndex,u]; omega
      have he' : j=auxIndex n (polynomialFamilyAuxiliaryCount cs) v := by
        apply Fin.ext; simp only [auxIndex,v]; omega
      rw [he,he']
      exact hpriv u v (by change i.val-n<j.val-n; omega)

end CryptoQUBO
