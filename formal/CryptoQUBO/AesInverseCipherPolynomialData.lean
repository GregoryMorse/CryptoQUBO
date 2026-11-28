module
public import CryptoQUBO.AesKeySchedulePolynomialData
public import CryptoQUBO.AesSourceInverseCipherQubo
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- Exact inverse-oriented normal-round polynomial, parameterized only by byte data. -/
def aesInverseNormalLogicalPolynomial {a : Nat} (q : Quadratic (16+a)) :
    Quadratic (640+((a*16+512)+128)) :=
  quboSharedPair (n:=640) (a:=a*16+512) (b:=128)
    (quboSharedPair (n:=640) (a:=a*16) (b:=512)
      (quboLiftQubo (a:=a*16) aesSourceInverseRoundSubWires (aesSboxLayerQubo q))
      aesSourceInverseRoundMixLift) aesSourceInverseRoundAddLift

def aesInverseLastLogicalPolynomial {a : Nat} (q : Quadratic (16+a)) :
    Quadratic (512+(a*16+128)) :=
  quboSharedPair (n:=512) (a:=a*16) (b:=128)
    (quboLiftQubo (a:=a*16) aesSourceInverseLastRoundSubWires (aesSboxLayerQubo q))
    aesSourceInverseLastRoundAddLift

def aesInverseNormalPolynomial {a : Nat} (q : Quadratic (16+a)) :
    Quadratic (384+(256+((a*16+512)+128))) :=
  existentialPrimaryQubo 384 256 ((a*16+512)+128) (aesInverseNormalLogicalPolynomial q)

def aesInverseLastPolynomial {a : Nat} (q : Quadratic (16+a)) :
    Quadratic (384+(128+(a*16+128))) :=
  existentialPrimaryQubo 384 128 (a*16+128) (aesInverseLastLogicalPolynomial q)

/-- Initial, final, and intermediate rounds retain the original priority and indices. -/
def aesInverseRoundLocalPolynomialData {a : Nat} (q : Quadratic (16+a))
    (size : AesKeySize) (round : Fin (aesRoundCount size+1)) : PolynomialConstraint 384 :=
  if round.val=0 then ⟨128,aesAddRoundKeyQubo⟩
  else if round.val=aesRoundCount size then ⟨128+(a*16+128),aesInverseLastPolynomial q⟩
  else ⟨256+((a*16+512)+128),aesInverseNormalPolynomial q⟩

def aesInverseRoundPolynomialData {a : Nat} (q : Quadratic (16+a))
    (size : AesKeySize) (round : Fin (aesRoundCount size+1)) :
    PolynomialConstraint (aesCipherLogicalCount size) :=
  polynomialConstraintPullback (aesCipherRoundWires size round)
    (aesInverseRoundLocalPolynomialData q size round)

def aesInverseRoundsPolynomialData {a : Nat} (q : Quadratic (16+a)) (size : AesKeySize) :
    List (PolynomialConstraint (aesCipherLogicalCount size)) :=
  List.ofFn (aesInverseRoundPolynomialData q size)

def aesCipherKeyPolynomialData {a : Nat} (q : Quadratic (16+a)) (size : AesKeySize) :
    List (PolynomialConstraint (aesCipherLogicalCount size)) :=
  (aesKeySchedulePolynomialData q size).map (polynomialConstraintPullback
    (inputIndex (aesExpandedWordCount size*32) (aesCipherStateCount size*128)))

def aesInverseCipherPolynomialData {a b : Nat} (key : Quadratic (16+a))
    (byte : Quadratic (16+b)) (size : AesKeySize) :
    List (PolynomialConstraint (aesCipherLogicalCount size)) :=
  aesCipherKeyPolynomialData key size ++ aesInverseRoundsPolynomialData byte size

def aesInverseCipherPolynomialFlatQubo {a b : Nat} (key : Quadratic (16+a))
    (byte : Quadratic (16+b)) (size : AesKeySize) :
    Quadratic (aesCipherExternalCount size+(aesCipherIntermediateCount size+
      polynomialFamilyAuxiliaryCount (aesInverseCipherPolynomialData key byte size))) :=
  existentialPrimaryQubo (aesCipherExternalCount size) (aesCipherIntermediateCount size)
    (polynomialFamilyAuxiliaryCount (aesInverseCipherPolynomialData key byte size))
    (pullbackPrimaryQubo
      (aesCipherExternalCount size+aesCipherIntermediateCount size) (aesCipherLogicalCount size)
      (polynomialFamilyAuxiliaryCount (aesInverseCipherPolynomialData key byte size))
      (aesCipherFlatLogicalWires size)
      (polynomialFamilyQubo (aesInverseCipherPolynomialData key byte size)))

theorem aes_inverse_normal_polynomial_source {a : Nat}
    (byte : AesVariableAuxInverseByteCertificate a) :
    aesInverseNormalPolynomial byte.qubo=aesSourceInverseNormalRoundQubo byte := rfl

theorem aes_inverse_last_polynomial_source {a : Nat}
    (byte : AesVariableAuxInverseByteCertificate a) :
    aesInverseLastPolynomial byte.qubo=aesSourceInverseLastRoundQubo byte := rfl

set_option maxRecDepth 4096 in
theorem aes_inverse_round_local_polynomial_data {a : Nat}
    (byte : AesVariableAuxInverseByteCertificate a) (size : AesKeySize)
    (round : Fin (aesRoundCount size+1)) :
    (aesSourceInverseCipherRoundLocalConstraint byte size round).polynomialData=
      aesInverseRoundLocalPolynomialData byte.qubo size round := by
  unfold aesSourceInverseCipherRoundLocalConstraint aesInverseRoundLocalPolynomialData
  rw [apply_ite (@CompiledConstraint.polynomialData 384),
    apply_ite (@CompiledConstraint.polynomialData 384)]
  rw [aes_inverse_last_polynomial_source byte, aes_inverse_normal_polynomial_source byte]
  rfl

theorem aes_inverse_round_polynomial_data {a : Nat}
    (byte : AesVariableAuxInverseByteCertificate a) (size : AesKeySize)
    (round : Fin (aesRoundCount size+1)) :
    (aesSourceInverseCipherRoundConstraint byte size round).polynomialData=
      aesInverseRoundPolynomialData byte.qubo size round := by
  unfold aesSourceInverseCipherRoundConstraint aesInverseRoundPolynomialData
  rw [polynomial_data_pullback,aes_inverse_round_local_polynomial_data]

theorem aes_inverse_rounds_polynomial_data {a : Nat}
    (byte : AesVariableAuxInverseByteCertificate a) (size : AesKeySize) :
    (aesSourceInverseCipherRoundConstraints byte size).map CompiledConstraint.polynomialData=
      aesInverseRoundsPolynomialData byte.qubo size := by
  unfold aesSourceInverseCipherRoundConstraints aesInverseRoundsPolynomialData
  rw [List.map_ofFn]
  apply congrArg List.ofFn
  funext round
  exact aes_inverse_round_polynomial_data byte size round

theorem aes_cipher_key_polynomial_data {a : Nat}
    (key : AesVariableAuxByteCertificate a) (size : AesKeySize) :
    (aesCipherKeyConstraints key.qubo key.encodes size).map CompiledConstraint.polynomialData=
      aesCipherKeyPolynomialData key.qubo size := by
  unfold aesCipherKeyConstraints aesCipherKeyPolynomialData
  rw [←aes_key_schedule_polynomial_data key.qubo key.encodes size,List.map_map,List.map_map]
  apply congrArg (fun f => (aesKeyScheduleConstraints key.qubo key.encodes size).map f)
  funext c
  exact polynomial_data_pullback _ c

theorem aes_inverse_cipher_polynomial_data {a b : Nat}
    (key : AesVariableAuxByteCertificate a) (byte : AesVariableAuxInverseByteCertificate b)
    (size : AesKeySize) :
    (aesSourceInverseCipherConstraints key byte size).map CompiledConstraint.polynomialData=
      aesInverseCipherPolynomialData key.qubo byte.qubo size := by
  unfold aesSourceInverseCipherConstraints aesInverseCipherPolynomialData
  rw [List.map_append,aes_cipher_key_polynomial_data,aes_inverse_rounds_polynomial_data]

theorem aes_inverse_cipher_polynomial_auxiliary_count {a b : Nat}
    (key : AesVariableAuxByteCertificate a) (byte : AesVariableAuxInverseByteCertificate b)
    (size : AesKeySize) :
    polynomialFamilyAuxiliaryCount (aesInverseCipherPolynomialData key.qubo byte.qubo size)=
      constraintFamilyAuxiliaryCount (aesSourceInverseCipherConstraints key byte size) := by
  rw [←aes_inverse_cipher_polynomial_data key byte size]
  exact polynomial_family_data_auxiliary_count _

theorem aes_inverse_cipher_polynomial_flat_source {a b : Nat}
    (key : AesVariableAuxByteCertificate a) (byte : AesVariableAuxInverseByteCertificate b)
    (size : AesKeySize) :
    HEq (aesInverseCipherPolynomialFlatQubo key.qubo byte.qubo size)
      (aesSourceInverseCipherFlatQubo key byte size) := by
  let pack (p : (a : Nat) × List (QTerm (aesCipherLogicalCount size+a))) :
      (a : Nat) × Quadratic (aesCipherExternalCount size+(aesCipherIntermediateCount size+a)) :=
    ⟨p.1,existentialPrimaryQubo (aesCipherExternalCount size) (aesCipherIntermediateCount size) p.1
      (pullbackPrimaryQubo (aesCipherExternalCount size+aesCipherIntermediateCount size)
        (aesCipherLogicalCount size) p.1 (aesCipherFlatLogicalWires size) (termsCompile p.2))⟩
  have h := polynomial_family_data_packet (aesSourceInverseCipherConstraints key byte size)
  rw [aes_inverse_cipher_polynomial_data key byte size] at h
  have hq := congrArg pack h
  have project (p q : (a : Nat) ×
      Quadratic (aesCipherExternalCount size+(aesCipherIntermediateCount size+a)))
      (h : p=q) : HEq p.2 q.2 := by
    cases h
    rfl
  exact project _ _ hq

end CryptoQUBO
