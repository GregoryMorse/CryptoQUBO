module
public import CryptoQUBO.LinuxInverse34CertificateComponents
public import CryptoQUBO.LinuxInverse34CertificateData
public import CryptoQUBO.OptimizedInverse34SourceWitness
public import CryptoQUBO.OptimizedInverse34Layout
public import CryptoQUBO.OptimizedInverse34PhysicalOutputs
public import CryptoQUBO.OptimizedInverse34AtomNormalization
public import CryptoQUBO.XagExplicitBoundAssembly
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option maxRecDepth 200000
set_option maxHeartbeats 2000000000
namespace CryptoQUBO


def optimizedInverse34SourceOutputs : List (Affine 141) :=
  List.ofFn optimizedInverse34PhysicalSourceOutputAffineAt

def optimizedInverse34SourceProgramTerms : List (QTerm 141) :=
  xagFactoredAtomTerms optimizedInverse34LayoutGates ++
    xagSquareRowsTerms optimizedInverse34SourceOutputs ++
      scaleTerms (xagDominanceWeight 6520)
        (xagAffineRangesTerms (optimizedInverse34LayoutCache.map xagFactorAffine))


private theorem optimizedInverse34CertificateComponentGate0Proof : (xagFactoredGateTerms ⟨optimizedInverse34LayoutFactor0, optimizedInverse34LayoutFactor1, ⟨16,by decide⟩⟩).map xagSparseOfTerm = optimizedInverse34CertificateComponentGate0 := by
  decide +kernel
#check optimizedInverse34CertificateComponentGate0Proof

private theorem optimizedInverse34CertificateComponentGate1Proof : (xagFactoredGateTerms ⟨optimizedInverse34LayoutFactor2, optimizedInverse34LayoutFactor3, ⟨17,by decide⟩⟩).map xagSparseOfTerm = optimizedInverse34CertificateComponentGate1 := by
  decide +kernel
#check optimizedInverse34CertificateComponentGate1Proof

private theorem optimizedInverse34CertificateComponentGate2Proof : (xagFactoredGateTerms ⟨optimizedInverse34LayoutFactor4, optimizedInverse34LayoutFactor5, ⟨28,by decide⟩⟩).map xagSparseOfTerm = optimizedInverse34CertificateComponentGate2 := by
  decide +kernel
#check optimizedInverse34CertificateComponentGate2Proof

private theorem optimizedInverse34CertificateComponentGate3Proof : (xagFactoredGateTerms ⟨optimizedInverse34LayoutFactor6, optimizedInverse34LayoutFactor7, ⟨39,by decide⟩⟩).map xagSparseOfTerm = optimizedInverse34CertificateComponentGate3 := by
  decide +kernel
#check optimizedInverse34CertificateComponentGate3Proof

private theorem optimizedInverse34CertificateComponentGate4Proof : (xagFactoredGateTerms ⟨optimizedInverse34LayoutFactor8, optimizedInverse34LayoutFactor9, ⟨44,by decide⟩⟩).map xagSparseOfTerm = optimizedInverse34CertificateComponentGate4 := by
  decide +kernel
#check optimizedInverse34CertificateComponentGate4Proof

private theorem optimizedInverse34CertificateComponentGate5Proof : (xagFactoredGateTerms ⟨optimizedInverse34LayoutFactor10, optimizedInverse34LayoutFactor11, ⟨45,by decide⟩⟩).map xagSparseOfTerm = optimizedInverse34CertificateComponentGate5 := by
  decide +kernel
#check optimizedInverse34CertificateComponentGate5Proof

private theorem optimizedInverse34CertificateComponentGate6Proof : (xagFactoredGateTerms ⟨optimizedInverse34LayoutFactor12, optimizedInverse34LayoutFactor13, ⟨46,by decide⟩⟩).map xagSparseOfTerm = optimizedInverse34CertificateComponentGate6 := by
  decide +kernel
#check optimizedInverse34CertificateComponentGate6Proof

private theorem optimizedInverse34CertificateComponentGate7Proof : (xagFactoredGateTerms ⟨optimizedInverse34LayoutFactor14, optimizedInverse34LayoutFactor15, ⟨47,by decide⟩⟩).map xagSparseOfTerm = optimizedInverse34CertificateComponentGate7 := by
  decide +kernel
#check optimizedInverse34CertificateComponentGate7Proof

private theorem optimizedInverse34CertificateComponentGate8Proof : (xagFactoredGateTerms ⟨optimizedInverse34LayoutFactor16, optimizedInverse34LayoutFactor17, ⟨48,by decide⟩⟩).map xagSparseOfTerm = optimizedInverse34CertificateComponentGate8 := by
  decide +kernel
#check optimizedInverse34CertificateComponentGate8Proof

private theorem optimizedInverse34CertificateComponentGate9Proof : (xagFactoredGateTerms ⟨optimizedInverse34LayoutFactor18, optimizedInverse34LayoutFactor19, ⟨49,by decide⟩⟩).map xagSparseOfTerm = optimizedInverse34CertificateComponentGate9 := by
  decide +kernel
#check optimizedInverse34CertificateComponentGate9Proof

private theorem optimizedInverse34CertificateComponentGate10Proof : (xagFactoredGateTerms ⟨optimizedInverse34LayoutFactor20, optimizedInverse34LayoutFactor21, ⟨18,by decide⟩⟩).map xagSparseOfTerm = optimizedInverse34CertificateComponentGate10 := by
  decide +kernel
#check optimizedInverse34CertificateComponentGate10Proof

private theorem optimizedInverse34CertificateComponentGate11Proof : (xagFactoredGateTerms ⟨optimizedInverse34LayoutFactor22, optimizedInverse34LayoutFactor23, ⟨19,by decide⟩⟩).map xagSparseOfTerm = optimizedInverse34CertificateComponentGate11 := by
  decide +kernel
#check optimizedInverse34CertificateComponentGate11Proof

private theorem optimizedInverse34CertificateComponentGate12Proof : (xagFactoredGateTerms ⟨optimizedInverse34LayoutFactor19, optimizedInverse34LayoutFactor24, ⟨20,by decide⟩⟩).map xagSparseOfTerm = optimizedInverse34CertificateComponentGate12 := by
  decide +kernel
#check optimizedInverse34CertificateComponentGate12Proof

private theorem optimizedInverse34CertificateComponentGate13Proof : (xagFactoredGateTerms ⟨optimizedInverse34LayoutFactor21, optimizedInverse34LayoutFactor35, ⟨21,by decide⟩⟩).map xagSparseOfTerm = optimizedInverse34CertificateComponentGate13 := by
  decide +kernel
#check optimizedInverse34CertificateComponentGate13Proof

private theorem optimizedInverse34CertificateComponentGate14Proof : (xagFactoredGateTerms ⟨optimizedInverse34LayoutFactor25, optimizedInverse34LayoutFactor18, ⟨22,by decide⟩⟩).map xagSparseOfTerm = optimizedInverse34CertificateComponentGate14 := by
  decide +kernel
#check optimizedInverse34CertificateComponentGate14Proof

private theorem optimizedInverse34CertificateComponentGate15Proof : (xagFactoredGateTerms ⟨optimizedInverse34LayoutFactor23, optimizedInverse34LayoutFactor36, ⟨23,by decide⟩⟩).map xagSparseOfTerm = optimizedInverse34CertificateComponentGate15 := by
  decide +kernel
#check optimizedInverse34CertificateComponentGate15Proof

private theorem optimizedInverse34CertificateComponentGate16Proof : (xagFactoredGateTerms ⟨optimizedInverse34LayoutFactor26, optimizedInverse34LayoutFactor1, ⟨24,by decide⟩⟩).map xagSparseOfTerm = optimizedInverse34CertificateComponentGate16 := by
  decide +kernel
#check optimizedInverse34CertificateComponentGate16Proof

private theorem optimizedInverse34CertificateComponentGate17Proof : (xagFactoredGateTerms ⟨optimizedInverse34LayoutFactor27, optimizedInverse34LayoutFactor3, ⟨25,by decide⟩⟩).map xagSparseOfTerm = optimizedInverse34CertificateComponentGate17 := by
  decide +kernel
#check optimizedInverse34CertificateComponentGate17Proof

private theorem optimizedInverse34CertificateComponentGate18Proof : (xagFactoredGateTerms ⟨optimizedInverse34LayoutFactor28, optimizedInverse34LayoutFactor5, ⟨26,by decide⟩⟩).map xagSparseOfTerm = optimizedInverse34CertificateComponentGate18 := by
  decide +kernel
#check optimizedInverse34CertificateComponentGate18Proof

private theorem optimizedInverse34CertificateComponentGate19Proof : (xagFactoredGateTerms ⟨optimizedInverse34LayoutFactor29, optimizedInverse34LayoutFactor7, ⟨27,by decide⟩⟩).map xagSparseOfTerm = optimizedInverse34CertificateComponentGate19 := by
  decide +kernel
#check optimizedInverse34CertificateComponentGate19Proof

private theorem optimizedInverse34CertificateComponentGate20Proof : (xagFactoredGateTerms ⟨optimizedInverse34LayoutFactor30, optimizedInverse34LayoutFactor9, ⟨29,by decide⟩⟩).map xagSparseOfTerm = optimizedInverse34CertificateComponentGate20 := by
  decide +kernel
#check optimizedInverse34CertificateComponentGate20Proof

private theorem optimizedInverse34CertificateComponentGate21Proof : (xagFactoredGateTerms ⟨optimizedInverse34LayoutFactor31, optimizedInverse34LayoutFactor11, ⟨30,by decide⟩⟩).map xagSparseOfTerm = optimizedInverse34CertificateComponentGate21 := by
  decide +kernel
#check optimizedInverse34CertificateComponentGate21Proof

private theorem optimizedInverse34CertificateComponentGate22Proof : (xagFactoredGateTerms ⟨optimizedInverse34LayoutFactor32, optimizedInverse34LayoutFactor13, ⟨31,by decide⟩⟩).map xagSparseOfTerm = optimizedInverse34CertificateComponentGate22 := by
  decide +kernel
#check optimizedInverse34CertificateComponentGate22Proof

private theorem optimizedInverse34CertificateComponentGate23Proof : (xagFactoredGateTerms ⟨optimizedInverse34LayoutFactor33, optimizedInverse34LayoutFactor15, ⟨32,by decide⟩⟩).map xagSparseOfTerm = optimizedInverse34CertificateComponentGate23 := by
  decide +kernel
#check optimizedInverse34CertificateComponentGate23Proof

private theorem optimizedInverse34CertificateComponentGate24Proof : (xagFactoredGateTerms ⟨optimizedInverse34LayoutFactor34, optimizedInverse34LayoutFactor17, ⟨33,by decide⟩⟩).map xagSparseOfTerm = optimizedInverse34CertificateComponentGate24 := by
  decide +kernel
#check optimizedInverse34CertificateComponentGate24Proof

private theorem optimizedInverse34CertificateComponentGate25Proof : (xagFactoredGateTerms ⟨optimizedInverse34LayoutFactor26, optimizedInverse34LayoutFactor0, ⟨34,by decide⟩⟩).map xagSparseOfTerm = optimizedInverse34CertificateComponentGate25 := by
  decide +kernel
#check optimizedInverse34CertificateComponentGate25Proof

private theorem optimizedInverse34CertificateComponentGate26Proof : (xagFactoredGateTerms ⟨optimizedInverse34LayoutFactor27, optimizedInverse34LayoutFactor2, ⟨35,by decide⟩⟩).map xagSparseOfTerm = optimizedInverse34CertificateComponentGate26 := by
  decide +kernel
#check optimizedInverse34CertificateComponentGate26Proof

private theorem optimizedInverse34CertificateComponentGate27Proof : (xagFactoredGateTerms ⟨optimizedInverse34LayoutFactor28, optimizedInverse34LayoutFactor4, ⟨36,by decide⟩⟩).map xagSparseOfTerm = optimizedInverse34CertificateComponentGate27 := by
  decide +kernel
#check optimizedInverse34CertificateComponentGate27Proof

private theorem optimizedInverse34CertificateComponentGate28Proof : (xagFactoredGateTerms ⟨optimizedInverse34LayoutFactor29, optimizedInverse34LayoutFactor6, ⟨37,by decide⟩⟩).map xagSparseOfTerm = optimizedInverse34CertificateComponentGate28 := by
  decide +kernel
#check optimizedInverse34CertificateComponentGate28Proof

private theorem optimizedInverse34CertificateComponentGate29Proof : (xagFactoredGateTerms ⟨optimizedInverse34LayoutFactor30, optimizedInverse34LayoutFactor8, ⟨38,by decide⟩⟩).map xagSparseOfTerm = optimizedInverse34CertificateComponentGate29 := by
  decide +kernel
#check optimizedInverse34CertificateComponentGate29Proof

private theorem optimizedInverse34CertificateComponentGate30Proof : (xagFactoredGateTerms ⟨optimizedInverse34LayoutFactor31, optimizedInverse34LayoutFactor10, ⟨40,by decide⟩⟩).map xagSparseOfTerm = optimizedInverse34CertificateComponentGate30 := by
  decide +kernel
#check optimizedInverse34CertificateComponentGate30Proof

private theorem optimizedInverse34CertificateComponentGate31Proof : (xagFactoredGateTerms ⟨optimizedInverse34LayoutFactor32, optimizedInverse34LayoutFactor12, ⟨41,by decide⟩⟩).map xagSparseOfTerm = optimizedInverse34CertificateComponentGate31 := by
  decide +kernel
#check optimizedInverse34CertificateComponentGate31Proof

private theorem optimizedInverse34CertificateComponentGate32Proof : (xagFactoredGateTerms ⟨optimizedInverse34LayoutFactor33, optimizedInverse34LayoutFactor14, ⟨42,by decide⟩⟩).map xagSparseOfTerm = optimizedInverse34CertificateComponentGate32 := by
  decide +kernel
#check optimizedInverse34CertificateComponentGate32Proof

private theorem optimizedInverse34CertificateComponentGate33Proof : (xagFactoredGateTerms ⟨optimizedInverse34LayoutFactor34, optimizedInverse34LayoutFactor16, ⟨43,by decide⟩⟩).map xagSparseOfTerm = optimizedInverse34CertificateComponentGate33 := by
  decide +kernel
#check optimizedInverse34CertificateComponentGate33Proof

private theorem optimizedInverse34CertificateComponentOutput0Proof : (xagSquareTerms optimizedInverse34PhysicalSourceOutputAffine0).map xagSparseOfTerm = optimizedInverse34CertificateComponentOutput0 := by
  decide +kernel
#check optimizedInverse34CertificateComponentOutput0Proof

private theorem optimizedInverse34CertificateComponentOutput1Proof : (xagSquareTerms optimizedInverse34PhysicalSourceOutputAffine1).map xagSparseOfTerm = optimizedInverse34CertificateComponentOutput1 := by
  decide +kernel
#check optimizedInverse34CertificateComponentOutput1Proof

private theorem optimizedInverse34CertificateComponentOutput2Proof : (xagSquareTerms optimizedInverse34PhysicalSourceOutputAffine2).map xagSparseOfTerm = optimizedInverse34CertificateComponentOutput2 := by
  decide +kernel
#check optimizedInverse34CertificateComponentOutput2Proof

private theorem optimizedInverse34CertificateComponentOutput3Proof : (xagSquareTerms optimizedInverse34PhysicalSourceOutputAffine3).map xagSparseOfTerm = optimizedInverse34CertificateComponentOutput3 := by
  decide +kernel
#check optimizedInverse34CertificateComponentOutput3Proof

private theorem optimizedInverse34CertificateComponentOutput4Proof : (xagSquareTerms optimizedInverse34PhysicalSourceOutputAffine4).map xagSparseOfTerm = optimizedInverse34CertificateComponentOutput4 := by
  decide +kernel
#check optimizedInverse34CertificateComponentOutput4Proof

private theorem optimizedInverse34CertificateComponentOutput5Proof : (xagSquareTerms optimizedInverse34PhysicalSourceOutputAffine5).map xagSparseOfTerm = optimizedInverse34CertificateComponentOutput5 := by
  decide +kernel
#check optimizedInverse34CertificateComponentOutput5Proof

private theorem optimizedInverse34CertificateComponentOutput6Proof : (xagSquareTerms optimizedInverse34PhysicalSourceOutputAffine6).map xagSparseOfTerm = optimizedInverse34CertificateComponentOutput6 := by
  decide +kernel
#check optimizedInverse34CertificateComponentOutput6Proof

private theorem optimizedInverse34CertificateComponentOutput7Proof : (xagSquareTerms optimizedInverse34PhysicalSourceOutputAffine7).map xagSparseOfTerm = optimizedInverse34CertificateComponentOutput7 := by
  decide +kernel
#check optimizedInverse34CertificateComponentOutput7Proof

private theorem optimizedInverse34CertificateComponentRange0Proof : (List.map (scaleTerm (xagDominanceWeight 6520)) (xagAffineRangeTerms (xagFactorAffine optimizedInverse34LayoutFactor0))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRange0 := by
  decide +kernel
#check optimizedInverse34CertificateComponentRange0Proof

private theorem optimizedInverse34CertificateComponentRange1Proof : (List.map (scaleTerm (xagDominanceWeight 6520)) (xagAffineRangeTerms (xagFactorAffine optimizedInverse34LayoutFactor1))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRange1 := by
  decide +kernel
#check optimizedInverse34CertificateComponentRange1Proof

private theorem optimizedInverse34CertificateComponentRange2Proof : (List.map (scaleTerm (xagDominanceWeight 6520)) (xagAffineRangeTerms (xagFactorAffine optimizedInverse34LayoutFactor2))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRange2 := by
  decide +kernel
#check optimizedInverse34CertificateComponentRange2Proof

private theorem optimizedInverse34CertificateComponentRange3Proof : (List.map (scaleTerm (xagDominanceWeight 6520)) (xagAffineRangeTerms (xagFactorAffine optimizedInverse34LayoutFactor3))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRange3 := by
  decide +kernel
#check optimizedInverse34CertificateComponentRange3Proof

private theorem optimizedInverse34CertificateComponentRange4Proof : (List.map (scaleTerm (xagDominanceWeight 6520)) (xagAffineRangeTerms (xagFactorAffine optimizedInverse34LayoutFactor4))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRange4 := by
  decide +kernel
#check optimizedInverse34CertificateComponentRange4Proof

private theorem optimizedInverse34CertificateComponentRange5Proof : (List.map (scaleTerm (xagDominanceWeight 6520)) (xagAffineRangeTerms (xagFactorAffine optimizedInverse34LayoutFactor5))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRange5 := by
  decide +kernel
#check optimizedInverse34CertificateComponentRange5Proof

private theorem optimizedInverse34CertificateComponentRange6Proof : (List.map (scaleTerm (xagDominanceWeight 6520)) (xagAffineRangeTerms (xagFactorAffine optimizedInverse34LayoutFactor6))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRange6 := by
  decide +kernel
#check optimizedInverse34CertificateComponentRange6Proof

private theorem optimizedInverse34CertificateComponentRange7Proof : (List.map (scaleTerm (xagDominanceWeight 6520)) (xagAffineRangeTerms (xagFactorAffine optimizedInverse34LayoutFactor7))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRange7 := by
  decide +kernel
#check optimizedInverse34CertificateComponentRange7Proof

private theorem optimizedInverse34CertificateComponentRange8Proof : (List.map (scaleTerm (xagDominanceWeight 6520)) (xagAffineRangeTerms (xagFactorAffine optimizedInverse34LayoutFactor8))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRange8 := by
  decide +kernel
#check optimizedInverse34CertificateComponentRange8Proof

private theorem optimizedInverse34CertificateComponentRange9Proof : (List.map (scaleTerm (xagDominanceWeight 6520)) (xagAffineRangeTerms (xagFactorAffine optimizedInverse34LayoutFactor9))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRange9 := by
  decide +kernel
#check optimizedInverse34CertificateComponentRange9Proof

private theorem optimizedInverse34CertificateComponentRange10Proof : (List.map (scaleTerm (xagDominanceWeight 6520)) (xagAffineRangeTerms (xagFactorAffine optimizedInverse34LayoutFactor10))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRange10 := by
  decide +kernel
#check optimizedInverse34CertificateComponentRange10Proof

private theorem optimizedInverse34CertificateComponentRange11Proof : (List.map (scaleTerm (xagDominanceWeight 6520)) (xagAffineRangeTerms (xagFactorAffine optimizedInverse34LayoutFactor11))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRange11 := by
  decide +kernel
#check optimizedInverse34CertificateComponentRange11Proof

private theorem optimizedInverse34CertificateComponentRange12Proof : (List.map (scaleTerm (xagDominanceWeight 6520)) (xagAffineRangeTerms (xagFactorAffine optimizedInverse34LayoutFactor12))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRange12 := by
  decide +kernel
#check optimizedInverse34CertificateComponentRange12Proof

private theorem optimizedInverse34CertificateComponentRange13Proof : (List.map (scaleTerm (xagDominanceWeight 6520)) (xagAffineRangeTerms (xagFactorAffine optimizedInverse34LayoutFactor13))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRange13 := by
  decide +kernel
#check optimizedInverse34CertificateComponentRange13Proof

private theorem optimizedInverse34CertificateComponentRange14Proof : (List.map (scaleTerm (xagDominanceWeight 6520)) (xagAffineRangeTerms (xagFactorAffine optimizedInverse34LayoutFactor14))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRange14 := by
  decide +kernel
#check optimizedInverse34CertificateComponentRange14Proof

private theorem optimizedInverse34CertificateComponentRange15Proof : (List.map (scaleTerm (xagDominanceWeight 6520)) (xagAffineRangeTerms (xagFactorAffine optimizedInverse34LayoutFactor15))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRange15 := by
  decide +kernel
#check optimizedInverse34CertificateComponentRange15Proof

private theorem optimizedInverse34CertificateComponentRange16Proof : (List.map (scaleTerm (xagDominanceWeight 6520)) (xagAffineRangeTerms (xagFactorAffine optimizedInverse34LayoutFactor16))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRange16 := by
  decide +kernel
#check optimizedInverse34CertificateComponentRange16Proof

private theorem optimizedInverse34CertificateComponentRange17Proof : (List.map (scaleTerm (xagDominanceWeight 6520)) (xagAffineRangeTerms (xagFactorAffine optimizedInverse34LayoutFactor17))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRange17 := by
  decide +kernel
#check optimizedInverse34CertificateComponentRange17Proof

private theorem optimizedInverse34CertificateComponentRange18Proof : (List.map (scaleTerm (xagDominanceWeight 6520)) (xagAffineRangeTerms (xagFactorAffine optimizedInverse34LayoutFactor18))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRange18 := by
  decide +kernel
#check optimizedInverse34CertificateComponentRange18Proof

private theorem optimizedInverse34CertificateComponentRange19Proof : (List.map (scaleTerm (xagDominanceWeight 6520)) (xagAffineRangeTerms (xagFactorAffine optimizedInverse34LayoutFactor19))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRange19 := by
  decide +kernel
#check optimizedInverse34CertificateComponentRange19Proof

private theorem optimizedInverse34CertificateComponentRange20Proof : (List.map (scaleTerm (xagDominanceWeight 6520)) (xagAffineRangeTerms (xagFactorAffine optimizedInverse34LayoutFactor20))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRange20 := by
  decide +kernel
#check optimizedInverse34CertificateComponentRange20Proof

private theorem optimizedInverse34CertificateComponentRange21Proof : (List.map (scaleTerm (xagDominanceWeight 6520)) (xagAffineRangeTerms (xagFactorAffine optimizedInverse34LayoutFactor21))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRange21 := by
  decide +kernel
#check optimizedInverse34CertificateComponentRange21Proof

private theorem optimizedInverse34CertificateComponentRange22Proof : (List.map (scaleTerm (xagDominanceWeight 6520)) (xagAffineRangeTerms (xagFactorAffine optimizedInverse34LayoutFactor22))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRange22 := by
  decide +kernel
#check optimizedInverse34CertificateComponentRange22Proof

private theorem optimizedInverse34CertificateComponentRange23Proof : (List.map (scaleTerm (xagDominanceWeight 6520)) (xagAffineRangeTerms (xagFactorAffine optimizedInverse34LayoutFactor23))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRange23 := by
  decide +kernel
#check optimizedInverse34CertificateComponentRange23Proof

private theorem optimizedInverse34CertificateComponentRange24Proof : (List.map (scaleTerm (xagDominanceWeight 6520)) (xagAffineRangeTerms (xagFactorAffine optimizedInverse34LayoutFactor24))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRange24 := by
  decide +kernel
#check optimizedInverse34CertificateComponentRange24Proof

private theorem optimizedInverse34CertificateComponentRange25Proof : (List.map (scaleTerm (xagDominanceWeight 6520)) (xagAffineRangeTerms (xagFactorAffine optimizedInverse34LayoutFactor25))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRange25 := by
  decide +kernel
#check optimizedInverse34CertificateComponentRange25Proof

private theorem optimizedInverse34CertificateComponentRange26Proof : (List.map (scaleTerm (xagDominanceWeight 6520)) (xagAffineRangeTerms (xagFactorAffine optimizedInverse34LayoutFactor26))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRange26 := by
  decide +kernel
#check optimizedInverse34CertificateComponentRange26Proof

private theorem optimizedInverse34CertificateComponentRange27Proof : (List.map (scaleTerm (xagDominanceWeight 6520)) (xagAffineRangeTerms (xagFactorAffine optimizedInverse34LayoutFactor27))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRange27 := by
  decide +kernel
#check optimizedInverse34CertificateComponentRange27Proof

private theorem optimizedInverse34CertificateComponentRange28Proof : (List.map (scaleTerm (xagDominanceWeight 6520)) (xagAffineRangeTerms (xagFactorAffine optimizedInverse34LayoutFactor28))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRange28 := by
  decide +kernel
#check optimizedInverse34CertificateComponentRange28Proof

private theorem optimizedInverse34CertificateComponentRange29Proof : (List.map (scaleTerm (xagDominanceWeight 6520)) (xagAffineRangeTerms (xagFactorAffine optimizedInverse34LayoutFactor29))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRange29 := by
  decide +kernel
#check optimizedInverse34CertificateComponentRange29Proof

private theorem optimizedInverse34CertificateComponentRange30Proof : (List.map (scaleTerm (xagDominanceWeight 6520)) (xagAffineRangeTerms (xagFactorAffine optimizedInverse34LayoutFactor30))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRange30 := by
  decide +kernel
#check optimizedInverse34CertificateComponentRange30Proof

private theorem optimizedInverse34CertificateComponentRange31Proof : (List.map (scaleTerm (xagDominanceWeight 6520)) (xagAffineRangeTerms (xagFactorAffine optimizedInverse34LayoutFactor31))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRange31 := by
  decide +kernel
#check optimizedInverse34CertificateComponentRange31Proof

private theorem optimizedInverse34CertificateComponentRange32Proof : (List.map (scaleTerm (xagDominanceWeight 6520)) (xagAffineRangeTerms (xagFactorAffine optimizedInverse34LayoutFactor32))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRange32 := by
  decide +kernel
#check optimizedInverse34CertificateComponentRange32Proof

private theorem optimizedInverse34CertificateComponentRange33Proof : (List.map (scaleTerm (xagDominanceWeight 6520)) (xagAffineRangeTerms (xagFactorAffine optimizedInverse34LayoutFactor33))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRange33 := by
  decide +kernel
#check optimizedInverse34CertificateComponentRange33Proof

private theorem optimizedInverse34CertificateComponentRange34Proof : (List.map (scaleTerm (xagDominanceWeight 6520)) (xagAffineRangeTerms (xagFactorAffine optimizedInverse34LayoutFactor34))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRange34 := by
  decide +kernel
#check optimizedInverse34CertificateComponentRange34Proof

private theorem optimizedInverse34CertificateComponentAtomMap : (xagFactoredAtomTerms optimizedInverse34LayoutGates).map xagSparseOfTerm = optimizedInverse34CertificateComponentGateInput := by
  simp only [optimizedInverse34LayoutGates, xagFactoredAtomTerms, List.map_append, List.map_nil, List.append_nil]
  rewrite [optimizedInverse34CertificateComponentGate0Proof, optimizedInverse34CertificateComponentGate1Proof, optimizedInverse34CertificateComponentGate2Proof, optimizedInverse34CertificateComponentGate3Proof, optimizedInverse34CertificateComponentGate4Proof, optimizedInverse34CertificateComponentGate5Proof, optimizedInverse34CertificateComponentGate6Proof, optimizedInverse34CertificateComponentGate7Proof, optimizedInverse34CertificateComponentGate8Proof, optimizedInverse34CertificateComponentGate9Proof, optimizedInverse34CertificateComponentGate10Proof, optimizedInverse34CertificateComponentGate11Proof, optimizedInverse34CertificateComponentGate12Proof, optimizedInverse34CertificateComponentGate13Proof, optimizedInverse34CertificateComponentGate14Proof, optimizedInverse34CertificateComponentGate15Proof, optimizedInverse34CertificateComponentGate16Proof, optimizedInverse34CertificateComponentGate17Proof, optimizedInverse34CertificateComponentGate18Proof, optimizedInverse34CertificateComponentGate19Proof, optimizedInverse34CertificateComponentGate20Proof, optimizedInverse34CertificateComponentGate21Proof, optimizedInverse34CertificateComponentGate22Proof, optimizedInverse34CertificateComponentGate23Proof, optimizedInverse34CertificateComponentGate24Proof, optimizedInverse34CertificateComponentGate25Proof, optimizedInverse34CertificateComponentGate26Proof, optimizedInverse34CertificateComponentGate27Proof, optimizedInverse34CertificateComponentGate28Proof, optimizedInverse34CertificateComponentGate29Proof, optimizedInverse34CertificateComponentGate30Proof, optimizedInverse34CertificateComponentGate31Proof, optimizedInverse34CertificateComponentGate32Proof, optimizedInverse34CertificateComponentGate33Proof]
  rfl
#check optimizedInverse34CertificateComponentAtomMap

private theorem optimizedInverse34CertificateComponentOutputRows : optimizedInverse34SourceOutputs = [optimizedInverse34PhysicalSourceOutputAffine0, optimizedInverse34PhysicalSourceOutputAffine1, optimizedInverse34PhysicalSourceOutputAffine2, optimizedInverse34PhysicalSourceOutputAffine3, optimizedInverse34PhysicalSourceOutputAffine4, optimizedInverse34PhysicalSourceOutputAffine5, optimizedInverse34PhysicalSourceOutputAffine6, optimizedInverse34PhysicalSourceOutputAffine7] := by
  rfl

private theorem optimizedInverse34CertificateComponentOutputMap : (xagSquareRowsTerms optimizedInverse34SourceOutputs).map xagSparseOfTerm = optimizedInverse34CertificateComponentOutputInput := by
  rewrite [optimizedInverse34CertificateComponentOutputRows]
  simp only [xagSquareRowsTerms, List.map_append, List.map_nil, List.append_nil]
  rewrite [optimizedInverse34CertificateComponentOutput0Proof, optimizedInverse34CertificateComponentOutput1Proof, optimizedInverse34CertificateComponentOutput2Proof, optimizedInverse34CertificateComponentOutput3Proof, optimizedInverse34CertificateComponentOutput4Proof, optimizedInverse34CertificateComponentOutput5Proof, optimizedInverse34CertificateComponentOutput6Proof, optimizedInverse34CertificateComponentOutput7Proof]
  rfl
#check optimizedInverse34CertificateComponentOutputMap

private theorem optimizedInverse34CertificateComponentRangeMap : (scaleTerms (xagDominanceWeight 6520) (xagAffineRangesTerms (optimizedInverse34LayoutCache.map xagFactorAffine))).map xagSparseOfTerm = optimizedInverse34CertificateComponentRangeInput := by
  simp only [optimizedInverse34LayoutCache, List.map_cons, List.map_nil, xagAffineRangesTerms, scaleTerms, List.map_append, List.append_nil]
  rewrite [optimizedInverse34CertificateComponentRange0Proof, optimizedInverse34CertificateComponentRange1Proof, optimizedInverse34CertificateComponentRange2Proof, optimizedInverse34CertificateComponentRange3Proof, optimizedInverse34CertificateComponentRange4Proof, optimizedInverse34CertificateComponentRange5Proof, optimizedInverse34CertificateComponentRange6Proof, optimizedInverse34CertificateComponentRange7Proof, optimizedInverse34CertificateComponentRange8Proof, optimizedInverse34CertificateComponentRange9Proof, optimizedInverse34CertificateComponentRange10Proof, optimizedInverse34CertificateComponentRange11Proof, optimizedInverse34CertificateComponentRange12Proof, optimizedInverse34CertificateComponentRange13Proof, optimizedInverse34CertificateComponentRange14Proof, optimizedInverse34CertificateComponentRange15Proof, optimizedInverse34CertificateComponentRange16Proof, optimizedInverse34CertificateComponentRange17Proof, optimizedInverse34CertificateComponentRange18Proof, optimizedInverse34CertificateComponentRange19Proof, optimizedInverse34CertificateComponentRange20Proof, optimizedInverse34CertificateComponentRange21Proof, optimizedInverse34CertificateComponentRange22Proof, optimizedInverse34CertificateComponentRange23Proof, optimizedInverse34CertificateComponentRange24Proof, optimizedInverse34CertificateComponentRange25Proof, optimizedInverse34CertificateComponentRange26Proof, optimizedInverse34CertificateComponentRange27Proof, optimizedInverse34CertificateComponentRange28Proof, optimizedInverse34CertificateComponentRange29Proof, optimizedInverse34CertificateComponentRange30Proof, optimizedInverse34CertificateComponentRange31Proof, optimizedInverse34CertificateComponentRange32Proof, optimizedInverse34CertificateComponentRange33Proof, optimizedInverse34CertificateComponentRange34Proof]
  rfl
#check optimizedInverse34CertificateComponentRangeMap

private theorem optimizedInverse34CertificateComponentJoin : optimizedInverse34CertificateComponentInput = optimizedInverse34CertificateNode0Input := by
  rfl
#check optimizedInverse34CertificateComponentJoin

private theorem optimizedInverse34CertificateMapProof : (optimizedInverse34SourceProgramTerms.map xagSparseOfTerm) = optimizedInverse34CertificateNode0Input := by
  unfold optimizedInverse34SourceProgramTerms
  rewrite [List.map_append, List.map_append, optimizedInverse34CertificateComponentAtomMap, optimizedInverse34CertificateComponentOutputMap, optimizedInverse34CertificateComponentRangeMap]
  exact optimizedInverse34CertificateComponentJoin

#check optimizedInverse34CertificateMapProof

private theorem optimizedInverse34CertificateLengthProof : optimizedInverse34CertificateNode0Input.length = 7279 := by
  rfl

#print axioms optimizedInverse34CertificateComponentGate0Proof
#print axioms optimizedInverse34CertificateComponentGate1Proof
#print axioms optimizedInverse34CertificateComponentGate2Proof
#print axioms optimizedInverse34CertificateComponentGate3Proof
#print axioms optimizedInverse34CertificateComponentGate4Proof
#print axioms optimizedInverse34CertificateComponentGate5Proof
#print axioms optimizedInverse34CertificateComponentGate6Proof
#print axioms optimizedInverse34CertificateComponentGate7Proof
#print axioms optimizedInverse34CertificateComponentGate8Proof
#print axioms optimizedInverse34CertificateComponentGate9Proof
#print axioms optimizedInverse34CertificateComponentGate10Proof
#print axioms optimizedInverse34CertificateComponentGate11Proof
#print axioms optimizedInverse34CertificateComponentGate12Proof
#print axioms optimizedInverse34CertificateComponentGate13Proof
#print axioms optimizedInverse34CertificateComponentGate14Proof
#print axioms optimizedInverse34CertificateComponentGate15Proof
#print axioms optimizedInverse34CertificateComponentGate16Proof
#print axioms optimizedInverse34CertificateComponentGate17Proof
#print axioms optimizedInverse34CertificateComponentGate18Proof
#print axioms optimizedInverse34CertificateComponentGate19Proof
#print axioms optimizedInverse34CertificateComponentGate20Proof
#print axioms optimizedInverse34CertificateComponentGate21Proof
#print axioms optimizedInverse34CertificateComponentGate22Proof
#print axioms optimizedInverse34CertificateComponentGate23Proof
#print axioms optimizedInverse34CertificateComponentGate24Proof
#print axioms optimizedInverse34CertificateComponentGate25Proof
#print axioms optimizedInverse34CertificateComponentGate26Proof
#print axioms optimizedInverse34CertificateComponentGate27Proof
#print axioms optimizedInverse34CertificateComponentGate28Proof
#print axioms optimizedInverse34CertificateComponentGate29Proof
#print axioms optimizedInverse34CertificateComponentGate30Proof
#print axioms optimizedInverse34CertificateComponentGate31Proof
#print axioms optimizedInverse34CertificateComponentGate32Proof
#print axioms optimizedInverse34CertificateComponentGate33Proof
#print axioms optimizedInverse34CertificateComponentOutput0Proof
#print axioms optimizedInverse34CertificateComponentOutput1Proof
#print axioms optimizedInverse34CertificateComponentOutput2Proof
#print axioms optimizedInverse34CertificateComponentOutput3Proof
#print axioms optimizedInverse34CertificateComponentOutput4Proof
#print axioms optimizedInverse34CertificateComponentOutput5Proof
#print axioms optimizedInverse34CertificateComponentOutput6Proof
#print axioms optimizedInverse34CertificateComponentOutput7Proof
#print axioms optimizedInverse34CertificateComponentRange0Proof
#print axioms optimizedInverse34CertificateComponentRange1Proof
#print axioms optimizedInverse34CertificateComponentRange2Proof
#print axioms optimizedInverse34CertificateComponentRange3Proof
#print axioms optimizedInverse34CertificateComponentRange4Proof
#print axioms optimizedInverse34CertificateComponentRange5Proof
#print axioms optimizedInverse34CertificateComponentRange6Proof
#print axioms optimizedInverse34CertificateComponentRange7Proof
#print axioms optimizedInverse34CertificateComponentRange8Proof
#print axioms optimizedInverse34CertificateComponentRange9Proof
#print axioms optimizedInverse34CertificateComponentRange10Proof
#print axioms optimizedInverse34CertificateComponentRange11Proof
#print axioms optimizedInverse34CertificateComponentRange12Proof
#print axioms optimizedInverse34CertificateComponentRange13Proof
#print axioms optimizedInverse34CertificateComponentRange14Proof
#print axioms optimizedInverse34CertificateComponentRange15Proof
#print axioms optimizedInverse34CertificateComponentRange16Proof
#print axioms optimizedInverse34CertificateComponentRange17Proof
#print axioms optimizedInverse34CertificateComponentRange18Proof
#print axioms optimizedInverse34CertificateComponentRange19Proof
#print axioms optimizedInverse34CertificateComponentRange20Proof
#print axioms optimizedInverse34CertificateComponentRange21Proof
#print axioms optimizedInverse34CertificateComponentRange22Proof
#print axioms optimizedInverse34CertificateComponentRange23Proof
#print axioms optimizedInverse34CertificateComponentRange24Proof
#print axioms optimizedInverse34CertificateComponentRange25Proof
#print axioms optimizedInverse34CertificateComponentRange26Proof
#print axioms optimizedInverse34CertificateComponentRange27Proof
#print axioms optimizedInverse34CertificateComponentRange28Proof
#print axioms optimizedInverse34CertificateComponentRange29Proof
#print axioms optimizedInverse34CertificateComponentRange30Proof
#print axioms optimizedInverse34CertificateComponentRange31Proof
#print axioms optimizedInverse34CertificateComponentRange32Proof
#print axioms optimizedInverse34CertificateComponentRange33Proof
#print axioms optimizedInverse34CertificateComponentRange34Proof
#print axioms optimizedInverse34CertificateComponentAtomMap
#print axioms optimizedInverse34CertificateComponentOutputRows
#print axioms optimizedInverse34CertificateComponentOutputMap
#print axioms optimizedInverse34CertificateComponentRangeMap
#print axioms optimizedInverse34CertificateComponentJoin
#print axioms optimizedInverse34CertificateMapProof
#print axioms optimizedInverse34CertificateLengthProof

end CryptoQUBO
