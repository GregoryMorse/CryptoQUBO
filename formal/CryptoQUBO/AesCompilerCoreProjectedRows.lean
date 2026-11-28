module
public import CryptoQUBO.AesBasis
public import CryptoQUBO.AesCipherBits
public import CryptoQUBO.AesMixedWidthSourceRows
public import CryptoQUBO.CurrentAffineProjectedSerialization
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Row transpose of the printed untwisted X2S columns, including the source
columns[7-inputIndex] convention. Coordinates are LSB first. -/
def aesCompilerCoreOutputMasks : Fin 8 → Nat :=
  fun i => [82,50,109,248,168,65,136,40].getD i.val 0

def aesCompilerCoreOutputConstants : Fin 8 → Bool := fun i => (99 : Nat).testBit i.val

def aesCompilerCoreInverseByte (a : AesByte) : AesByte :=
  gf256ToByte (gf256Inv (gf256FromByte (aesBasisApply aesInputColumns0 a)))

def aesCompilerCoreAffineByte (a : AesByte) : AesByte :=
  aesByteXor (aesBasisApply aesOutputColumns0 a) 99

def aesCompilerCoreNamedByte (names : Fin 8 → String) (value : String → Bool) : AesByte :=
  aesLsbByte (fun i => value (names i))

def aesCompilerCoreRetained (inputs core : Fin 8 → String) : CurrentAffineRetainedRelation :=
  (List.ofFn core,List.ofFn inputs,fun ys xs =>
    aesLsbByte (fun i => ys.getD i.val false) =
      aesCompilerCoreInverseByte (aesLsbByte (fun i => xs.getD i.val false)))

def aesCompilerCoreProjectedRows (outputs core : Fin 8 → String) : List (Finset String × Bool) :=
  currentAffineSourceExpandedRows outputs core aesCompilerCoreOutputMasks
    aesCompilerCoreOutputConstants (fun i => (aesPythonSboxOutputBasisTuple.getD i (0,none)).1)

set_option maxHeartbeats 25000000 in
set_option maxRecDepth 12000 in
/-- Exact finite mask/offset association, not an assumed row-preservation premise. -/
theorem aes_compiler_core_output_masks : ∀ (a : AesByte) (i : Fin 8),
    Bool.xor (xagSupportParity (currentAffineMaskSupport 8 (aesCompilerCoreOutputMasks i))
      (aesLsbAssignment a)) (aesCompilerCoreOutputConstants i) =
      aesLsbAssignment (aesCompilerCoreAffineByte a) i := by decide

/-- The literal optional preferences are genuine coefficients when present.
None means no preferred output, not an absent elimination step. -/
theorem aes_compiler_core_preferred_coefficients : ∀ i : Fin 8, ∀ j : Nat,
    (aesPythonSboxOutputBasisTuple.getD i.val (0,none)).2 = some j →
      j < 8 ∧ (aesPythonSboxOutputBasisTuple.getD i.val (0,none)).1.testBit j = true := by
  intro i j h
  fin_cases i <;> simp [aesPythonSboxOutputBasisTuple] at h ⊢ <;> subst j <;> decide

theorem aes_compiler_core_inverse_affine (a : AesByte) :
    aesCompilerCoreAffineByte (aesCompilerCoreInverseByte a) = aesReferenceSbox a :=
  aes_tower_sbox0_correct a

theorem aes_compiler_core_retained_truth (inputs core : Fin 8 → String) (value : String → Bool) :
    currentAffineRetainedTruth [aesCompilerCoreRetained inputs core] value ↔
      aesCompilerCoreNamedByte core value =
        aesCompilerCoreInverseByte (aesCompilerCoreNamedByte inputs value) := by
  simp only [currentAffineRetainedTruth,List.mem_singleton,forall_eq]
  simp only [aesCompilerCoreRetained,List.map_ofFn,List.getD_eq_getElem?_getD,
    List.getElem?_ofFn,dite_eq_left (Fin.isLt _),Option.getD_some]
  rfl

theorem aes_compiler_core_projected_rows (outputs core : Fin 8 → String) (value : String → Bool) :
    currentAffineSystemTruth (aesCompilerCoreProjectedRows outputs core) value ↔
      aesCompilerCoreNamedByte outputs value =
        aesCompilerCoreAffineByte (aesCompilerCoreNamedByte core value) := by
  rw [aesCompilerCoreProjectedRows,current_affine_source_system_basis,
    current_affine_basis_transform_correct _ _ _ aes_source_sbox_output_basis_inverse]
  have raw : currentAffineSystemTruth
      (List.ofFn (currentAffineSourceRows outputs core aesCompilerCoreOutputMasks
        aesCompilerCoreOutputConstants)) value ↔
      ∀ i, value (outputs i) = Bool.xor
        (xagSupportParity (currentAffineMaskSupport 8 (aesCompilerCoreOutputMasks i))
          (fun j => value (core j))) (aesCompilerCoreOutputConstants i) := by
    simp only [currentAffineSystemTruth,List.mem_ofFn,forall_exists_index,
      forall_apply_eq_imp_iff,← current_affine_row_error_false,currentAffineSourceRows,
      current_affine_source_state_error,currentXorListParity,List.foldr_cons,List.foldr_nil,
      Bool.xor_false]
    apply forall_congr'
    intro i
    cases value (outputs i) <;>
      cases xagSupportParity (currentAffineMaskSupport 8 (aesCompilerCoreOutputMasks i))
        (fun j => value (core j)) <;> cases aesCompilerCoreOutputConstants i <;> decide
  rw [raw]
  have masks (i : Fin 8) := aes_compiler_core_output_masks (aesCompilerCoreNamedByte core value) i
  simp only [aesCompilerCoreNamedByte,aes_lsb_assignment_byte] at masks
  simp_rw [masks]
  constructor
  · intro h
    have eq : (fun i => value (outputs i)) =
        aesLsbAssignment (aesCompilerCoreAffineByte (aesCompilerCoreNamedByte core value)) := funext h
    exact (congrArg aesLsbByte eq).trans (aes_lsb_byte_assignment _)
  · intro h i
    have eq := congrArg aesLsbAssignment h
    simp only [aesCompilerCoreNamedByte,aes_lsb_assignment_byte] at eq
    exact congrFun eq i

/-- Both parts use ONE valuation; aliases and inconsistent boundary data remain honest. -/
theorem aes_compiler_core_joint_rows (inputs core outputs : Fin 8 → String)
    (value : String → Bool) :
    (currentAffineRetainedTruth [aesCompilerCoreRetained inputs core] value ∧
      currentAffineSystemTruth (aesCompilerCoreProjectedRows outputs core) value) ↔
    (aesCompilerCoreNamedByte core value = aesCompilerCoreInverseByte (aesCompilerCoreNamedByte inputs value) ∧
      aesCompilerCoreNamedByte outputs value = aesReferenceSbox (aesCompilerCoreNamedByte inputs value)) := by
  rw [aes_compiler_core_retained_truth,aes_compiler_core_projected_rows]
  constructor
  · rintro ⟨hc,ho⟩
    exact ⟨hc,by simpa only [hc,aes_compiler_core_inverse_affine] using ho⟩
  · rintro ⟨hc,ho⟩
    exact ⟨hc,by simpa only [hc,aes_compiler_core_inverse_affine] using ho⟩

/-- Actual selected8-row affine basis composed with the total protected projector.
No supplied successful run, arbitrary preservation axiom, or nonlinear independence
assumption: the exact core input/output relation is retained by construction.
This equation-level theorem does NOT certify the separate63-auxiliary polynomial. -/
theorem aes_compiler_core_protected_projection {α β : Type} [LinearOrder α] [LinearOrder β]
    (variableScore : List (Nat × (Finset String × Bool)) → String → α)
    (pivotScore : List (Nat × (Finset String × Bool)) → String →
      (Nat × (Finset String × Bool)) → β)
    (order : LinearOrder String) (preferences : Nat → Option String)
    (inputs core outputs : Fin 8 → String) (referenced protectedNames : List String)
    (value : String → Bool) :
    let groups := [List.ofFn outputs]
    let relations := [aesCompilerCoreRetained inputs core]
    let hidden := currentAffineRetainedHidden groups referenced protectedNames relations
    let result := currentAffineSparseRun variableScore pivotScore hidden.toFinset
      (currentAffineSparseInit (aesCompilerCoreProjectedRows outputs core))
    (currentAffineRetainedTruth relations value ∧
      currentAffineProjectedTruth (currentAffineProjectedReturn order preferences result.2) value) ↔
    ∃ original, (∀ name, name ∉ hidden → original name = value name) ∧
      (∀ name, name ∈ protectedNames → original name = value name) ∧
      aesCompilerCoreNamedByte core original =
        aesCompilerCoreInverseByte (aesCompilerCoreNamedByte inputs original) ∧
      aesCompilerCoreNamedByte outputs original =
        aesReferenceSbox (aesCompilerCoreNamedByte inputs original) := by
  dsimp only
  have h := current_affine_protected_projector_complete variableScore pivotScore order preferences
    [List.ofFn outputs] referenced protectedNames [aesCompilerCoreRetained inputs core]
    (aesCompilerCoreProjectedRows outputs core) value
  dsimp only at h
  refine h.trans ?_
  apply exists_congr
  intro original
  exact and_congr_right fun _ => and_congr_right fun _ =>
    aes_compiler_core_joint_rows inputs core outputs original

end CryptoQUBO
