module
public import CryptoQUBO.ConstraintFamily
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- The polynomial data of a constraint, independent of its semantic certificate. -/
def PolynomialConstraint (n : Nat) := (a : Nat) × Quadratic (n+a)

def PolynomialConstraint.auxiliaryCount {n : Nat} (c : PolynomialConstraint n) : Nat := c.1

def PolynomialConstraint.qubo {n : Nat} (c : PolynomialConstraint n) :
    Quadratic (n+c.auxiliaryCount) := c.2

def CompiledConstraint.polynomialData {n : Nat} (c : CompiledConstraint n) :
    PolynomialConstraint n := ⟨c.auxiliaryCount,c.qubo⟩

def polynomialFamilyAuxiliaryCount {n : Nat} : List (PolynomialConstraint n) → Nat
  | [] => 0
  | c::cs => c.auxiliaryCount+polynomialFamilyAuxiliaryCount cs

def polynomialFamilyTerms {n : Nat} : (cs : List (PolynomialConstraint n)) →
    List (QTerm (n+polynomialFamilyAuxiliaryCount cs))
  | [] => []
  | c::cs =>
    reindexTerms (familyLeftWires n c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs))
      (quadraticTermList c.qubo) ++
    reindexTerms (familyTailWires n c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs))
      (polynomialFamilyTerms cs)

def polynomialFamilyQubo {n : Nat} (cs : List (PolynomialConstraint n)) :
    Quadratic (n+polynomialFamilyAuxiliaryCount cs) :=
  termsCompile (polynomialFamilyTerms cs)

theorem polynomial_family_data_auxiliary_count {n : Nat} (cs : List (CompiledConstraint n)) :
    polynomialFamilyAuxiliaryCount (cs.map CompiledConstraint.polynomialData)=
      constraintFamilyAuxiliaryCount cs := by
  induction cs with
  | nil => rfl
  | cons c cs ih =>
    change c.auxiliaryCount+polynomialFamilyAuxiliaryCount (cs.map CompiledConstraint.polynomialData)=
      c.auxiliaryCount+constraintFamilyAuxiliaryCount cs
    exact congrArg (c.auxiliaryCount+·) ih

theorem polynomial_family_data_packet {n : Nat} (cs : List (CompiledConstraint n)) :
    (⟨polynomialFamilyAuxiliaryCount (cs.map CompiledConstraint.polynomialData),
      polynomialFamilyTerms (cs.map CompiledConstraint.polynomialData)⟩ :
      (a : Nat) × List (QTerm (n+a))) =
    ⟨constraintFamilyAuxiliaryCount cs,constraintFamilyTerms cs⟩ := by
  induction cs with
  | nil => rfl
  | cons c cs ih =>
    let prepend (p : (a : Nat) × List (QTerm (n+a))) :
        (a : Nat) × List (QTerm (n+a)) :=
      ⟨c.auxiliaryCount+p.1,
        reindexTerms (familyLeftWires n c.auxiliaryCount p.1) (quadraticTermList c.qubo) ++
          reindexTerms (familyTailWires n c.auxiliaryCount p.1) p.2⟩
    exact congrArg prepend ih

theorem polynomial_family_data_terms {n : Nat} (cs : List (CompiledConstraint n)) :
    HEq (polynomialFamilyTerms (cs.map CompiledConstraint.polynomialData))
      (constraintFamilyTerms cs) := by
  have project (p q : (a : Nat) × List (QTerm (n+a))) (h : p=q) : HEq p.2 q.2 := by
    cases h
    rfl
  exact project _ _ (polynomial_family_data_packet cs)

theorem polynomial_family_data_qubo {n : Nat} (cs : List (CompiledConstraint n)) :
    HEq (polynomialFamilyQubo (cs.map CompiledConstraint.polynomialData))
      (constraintFamilyQubo cs) := by
  have project (p q : (a : Nat) × Quadratic (n+a)) (h : p=q) : HEq p.2 q.2 := by
    cases h
    rfl
  have h := congrArg (fun p : (a : Nat) × List (QTerm (n+a)) =>
    (⟨p.1,termsCompile p.2⟩ : (a : Nat) × Quadratic (n+a)))
    (polynomial_family_data_packet cs)
  exact project _ _ h

end CryptoQUBO
