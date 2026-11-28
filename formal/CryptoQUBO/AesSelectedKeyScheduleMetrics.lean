module
public import CryptoQUBO.AesKeyScheduleMergedPairBounds
public import CryptoQUBO.AesSelectedInverse34CipherQubos
public import CryptoQUBO.AesSourceInverseCipherCounts
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] termsCompile aesLsbToMsbQubo towerForward4Qubo
attribute [local irreducible] aesKeyWordFlatQubo aesRotSubConstantQubo aesKeyWordCoreQubo

/-- Full coefficient convention and attaining entry, packaged for opaque transport. -/
def AesKeyScheduleSharpMaximum {a : Nat} (q : Quadratic (16+a))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) (b : Nat) : Prop :=
    (∀ i j : Fin (aesExpandedWordCount size*32+constraintFamilyAuxiliaryCount
      (aesKeyScheduleConstraints q he size)),
      (if i=j then 2*(aesKeyScheduleQubo q he size).linear i
       else if i.val<j.val then (aesKeyScheduleQubo q he size).pair i j
       else (aesKeyScheduleQubo q he size).pair j i).natAbs≤2*b) ∧
    (∃ i, 2*(aesKeyScheduleQubo q he size).linear i=2*(b : Int))

/-- Polynomial equality preserves the full property, including dependent layout types. -/
theorem aes_key_schedule_sharp_maximum_congr {a : Nat} (p q : Quadratic (16+a))
    (hp : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => p.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (h : p=q) (size : AesKeySize) (b : Nat)
    (hb : AesKeyScheduleSharpMaximum p hp size b) :
    AesKeyScheduleSharpMaximum q he size b := by
  subst q
  exact hb

theorem tower_forward4_key_schedule_sharp_maximum_packaged
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment 94) =>
        (aesLsbToMsbQubo (a:=94) towerForward4Qubo).eval
          (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) (hs : size=.aes128 ∨ size=.aes192) :
    AesKeyScheduleSharpMaximum (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size 49 := by
  exact tower_forward4_key_schedule_merged_twice_symmetric_maximum he size hs

/-- The named selected128/192 key certificate inherits the full merged sharp bound. -/
theorem aes_selected_key_schedule_twice_symmetric_maximum (size : AesKeySize)
    (hs : size=.aes128 ∨ size=.aes192) :
    AesKeyScheduleSharpMaximum (a:=94) (aesTowerDefaultInverseKeyByteCertificate size).qubo
      (aesTowerDefaultInverseKeyByteCertificate size).encodes size 49 := by
  have hq : aesLsbToMsbQubo (a:=94) towerForward4Qubo=
      (aesTowerDefaultInverseKeyByteCertificate size).qubo := by
    rcases hs with rfl | rfl <;> rfl
  exact aes_key_schedule_sharp_maximum_congr (a:=94)
    (aesLsbToMsbQubo (a:=94) towerForward4Qubo) (aesTowerDefaultInverseKeyByteCertificate size).qubo
    tower_forward4_msb_qubo_encodes_bytes (aesTowerDefaultInverseKeyByteCertificate size).encodes
    hq size 49 (tower_forward4_key_schedule_sharp_maximum_packaged tower_forward4_msb_qubo_encodes_bytes size hs)

/-- Auxiliary counts follow the generator layout, including AES256's selected basis0. -/
theorem aes_selected_key_schedule_auxiliary_counts (size : AesKeySize) :
    constraintFamilyAuxiliaryCount (aesKeyScheduleConstraints (a:=94)
      (aesTowerDefaultInverseKeyByteCertificate size).qubo
      (aesTowerDefaultInverseKeyByteCertificate size).encodes size)=
      match size with | .aes128 => 5360 | .aes192 => 4736 | .aes256 => 6968 := by
  rw [aes_key_schedule_auxiliary_count_formula]
  cases size <;> rfl

/-- The exact dimension of the named key-schedule polynomial, not a saved matrix. -/
theorem aes_selected_key_schedule_dimensions (size : AesKeySize) :
    aesExpandedWordCount size*32+constraintFamilyAuxiliaryCount (aesKeyScheduleConstraints (a:=94)
      (aesTowerDefaultInverseKeyByteCertificate size).qubo
      (aesTowerDefaultInverseKeyByteCertificate size).encodes size)=
      match size with | .aes128 => 6768 | .aes192 => 6400 | .aes256 => 8888 := by
  rw [aes_selected_key_schedule_auxiliary_counts]
  cases size <;> rfl

/-- Selected Inverse34's existential variables follow the proved generic cipher layout. -/
theorem aes_selected_inverse34_cipher_flat_auxiliary_counts (size : AesKeySize) :
    aesCipherIntermediateCount size+constraintFamilyAuxiliaryCount
      (aesSourceInverseCipherConstraints (aesTowerDefaultInverseKeyByteCertificate size)
        optimizedInverse34SelectedByteCertificate size)=
      match size with | .aes128 => 36368 | .aes192 => 41984 | .aes256 => 50456 := by
  rw [aes_source_inverse_cipher_flat_auxiliary_count_formula]
  cases size <;> rfl

/-- Exact selected Inverse34 algorithm dimension for each key size. -/
theorem aes_selected_inverse34_cipher_dimensions (size : AesKeySize) :
    aesCipherExternalCount size+(aesCipherIntermediateCount size+constraintFamilyAuxiliaryCount
      (aesSourceInverseCipherConstraints (aesTowerDefaultInverseKeyByteCertificate size)
        optimizedInverse34SelectedByteCertificate size))=
      match size with | .aes128 => 36752 | .aes192 => 42432 | .aes256 => 50968 := by
  rw [aes_source_inverse_cipher_flat_dimension_formula]
  cases size <;> rfl

/-- The original default tower inverse choice has its own exact algorithm dimension. -/
theorem aes_default_tower_inverse_cipher_dimensions (size : AesKeySize) :
    aesCipherExternalCount size+(aesCipherIntermediateCount size+constraintFamilyAuxiliaryCount
      (aesSourceInverseCipherConstraints (aesTowerDefaultInverseKeyByteCertificate size)
        (aesTowerDefaultInverseDataByteCertificate size) size))=
      match size with | .aes128 => 31792 | .aes192 => 36480 | .aes256 => 44024 := by
  rw [aes_source_inverse_cipher_flat_dimension_formula]
  cases size <;> rfl

end CryptoQUBO
