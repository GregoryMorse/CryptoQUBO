module
public import CryptoQUBO.ConstraintFamilyPolynomialData
public import CryptoQUBO.AesKeyScheduleQubo
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- Primary-wire renaming on polynomial data; no semantic certificate is an input. -/
def polynomialConstraintPullback {n k : Nat} (wire : Fin k → Fin n)
    (c : PolynomialConstraint k) : PolynomialConstraint n :=
  ⟨c.auxiliaryCount,pullbackPrimaryQubo n k c.auxiliaryCount wire c.qubo⟩

/-- All three key-schedule branches, including the AES256 extra SubWord branch. -/
def aesKeyGeneratedWordPolynomialData {a : Nat} (q : Quadratic (16+a))
    (size : AesKeySize) (i : Nat) : PolynomialConstraint 96 :=
  if i%aesKeyWords size=0 then
    ⟨32+(a*4+32),aesRotRconWordWriteQubo q (aesSourceRoundConstantAt (i/aesKeyWords size))⟩
  else if 6<aesKeyWords size ∧ i%aesKeyWords size=4 then
    ⟨32+(a*4+32),aesSubWordWriteQubo q⟩
  else ⟨32,aesWordXorQubo⟩

def aesKeyScheduleWordPolynomialData {a : Nat} (q : Quadratic (16+a))
    (size : AesKeySize) (entry : AesSourceKeyGroupEntry size) :
    PolynomialConstraint (aesExpandedWordCount size*32) :=
  polynomialConstraintPullback (aesKeyScheduleWordWires size entry)
    (aesKeyGeneratedWordPolynomialData q size (aesSourceKeyGroupIndex size entry))

def aesKeySchedulePolynomialData {a : Nat} (q : Quadratic (16+a)) (size : AesKeySize) :
    List (PolynomialConstraint (aesExpandedWordCount size*32)) :=
  (aesSourceKeyGroupedProgram size).map (aesKeyScheduleWordPolynomialData q size)

theorem polynomial_data_pullback {n k : Nat} (wire : Fin k → Fin n)
    (c : CompiledConstraint k) :
    (pullbackCompiledConstraint wire c).polynomialData=
      polynomialConstraintPullback wire c.polynomialData := rfl

theorem aes_key_generated_word_polynomial_data {a : Nat} (q : Quadratic (16+a))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1)) (size : AesKeySize) (i : Nat) :
    (aesKeyGeneratedWordConstraint q he size i).polynomialData=
      aesKeyGeneratedWordPolynomialData q size i := by
  unfold aesKeyGeneratedWordConstraint aesKeyGeneratedWordPolynomialData
  rw [apply_ite (@CompiledConstraint.polynomialData 96),
    apply_ite (@CompiledConstraint.polynomialData 96)]
  rfl

theorem aes_key_schedule_word_polynomial_data {a : Nat} (q : Quadratic (16+a))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) (entry : AesSourceKeyGroupEntry size) :
    (aesKeyScheduleWordConstraint q he size entry).polynomialData=
      aesKeyScheduleWordPolynomialData q size entry := by
  unfold aesKeyScheduleWordConstraint aesKeyScheduleWordPolynomialData
  rw [polynomial_data_pullback,aes_key_generated_word_polynomial_data]

theorem aes_key_schedule_polynomial_data {a : Nat} (q : Quadratic (16+a))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1)) (size : AesKeySize) :
    (aesKeyScheduleConstraints q he size).map CompiledConstraint.polynomialData=
      aesKeySchedulePolynomialData q size := by
  unfold aesKeyScheduleConstraints aesKeySchedulePolynomialData
  rw [List.map_map]
  apply congrArg (fun f => (aesSourceKeyGroupedProgram size).map f)
  funext entry
  exact aes_key_schedule_word_polynomial_data q he size entry

theorem aes_key_schedule_polynomial_data_qubo {a : Nat} (q : Quadratic (16+a))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1)) (size : AesKeySize) :
    HEq (polynomialFamilyQubo (aesKeySchedulePolynomialData q size))
      (constraintFamilyQubo (aesKeyScheduleConstraints q he size)) := by
  rw [←aes_key_schedule_polynomial_data q he size]
  exact polynomial_family_data_qubo _

end CryptoQUBO
