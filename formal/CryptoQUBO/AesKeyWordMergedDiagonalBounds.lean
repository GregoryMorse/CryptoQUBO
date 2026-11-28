module
public import CryptoQUBO.AesMsbOutputCoefficientBounds
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 0
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] termsCompile flipInputQubo aesLsbToMsbQubo

/-- Only the actual eight output rows can gain the key-word XOR diagonal. -/
theorem tower_forward4_output_budget_26 :
    ∀ j : Fin 8, towerForward4OutputBudget ⟨8+j.val,by omega⟩≤26 := by
  intro j
  fin_cases j <;> decide +kernel

theorem tower_forward4_output_flip_output_diagonal_26 (c : Assignment 8) (j : Fin 8) :
    ((flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c)
      (termsCompile (towerSourceProgramTerms towerForward4Blocks))).linear
        (inputIndex 16 94 (auxIndex 8 8 j))).natAbs≤26 := by
  exact byte_output_flip_from_contributions 94 c
    (termsCompile (towerSourceProgramTerms towerForward4Blocks)) ⟨8+j.val,by omega⟩
    ((towerForward4Blocks.map (fun b => towerBlockLinearContribution b ⟨8+j.val,by omega⟩)).sum)
    (fun k => towerForward4ProgramCross ⟨8+j.val,by omega⟩ ⟨8+k.val,by omega⟩) 26
    (tower_program_linear_contributions towerForward4Blocks _)
    (fun k => tower_forward4_program_cross_exact _ _) (tower_forward4_output_budget_26 j)

theorem aes_byte_reverse_output (j : Fin 8) :
    aesBytePairReverseWires (auxIndex 8 8 j)=auxIndex 8 8 ⟨7-j.val,by omega⟩ := by
  have hj := j.isLt
  have hn : ¬8+j.val<8 := by omega
  simp [aesBytePairReverseWires,auxIndex,hn]
  omega

theorem tower_forward4_msb_output_flip_output_diagonal_26 (c : Assignment 8) (j : Fin 8) :
    ((flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c)
      (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks)))).linear
        (inputIndex 16 94 (auxIndex 8 8 j))).natAbs≤26 := by
  rw [aes_lsb_to_msb_output_flip_linear,aes_byte_full_reverse_input,aes_byte_reverse_output]
  exact tower_forward4_output_flip_output_diagonal_26 _ _

/-- Output wires remain in the same word positions under the input-only rotation. -/
theorem aes_rot_rcon_output_wire (a : Nat) (i : Fin 32) :
    aesRotRconByteWires a ⟨i.val/8,by omega⟩
      (inputIndex 16 a (auxIndex 8 8 ⟨7-i.val%8,by omega⟩))=
      inputIndex 64 (a*4) (auxIndex 32 32 i) := by
  fin_cases i <;> rfl

theorem tower_forward4_msb_rot_rcon_output_diagonal_26 (c : Assignment 32) (i : Fin 32) :
    ((aesRotSubConstantQubo
      (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks))) c).linear
        (inputIndex 64 (94*4) (auxIndex 32 32 i))).natAbs≤26 := by
  rw [←aes_rot_rcon_output_wire 94 i,aes_rot_rcon_linear_at_byte,
    aes_rot_rcon_local_flags_as_output_mask]
  exact tower_forward4_msb_output_flip_output_diagonal_26 _ _

/-- Exact core ownership: only the temporary output diagonal adds1. -/
theorem aes_key_word_core_diagonal_bound (a b : Nat) (q : Quadratic (64+a))
    (hb : 4≤b) (hq : ∀ i, (q.linear i).natAbs≤b)
    (ht : ∀ i : Fin 32, (q.linear (inputIndex 64 a (auxIndex 32 32 i))+1).natAbs≤b)
    (i : Fin (128+(a+32))) : ((aesKeyWordCoreQubo q).linear i).natAbs≤b := by
  have hi := i.isLt
  by_cases h0 : i.val<32
  · have he : i=inputIndex 128 (a+32) (aesKeyWordBlockWire 0 ⟨i.val,h0⟩) := by
      apply Fin.ext
      change i.val=0*32+i.val
      omega
    rw [he,aes_key_word_core_previous_diagonal]
    exact hq _
  · by_cases h1 : i.val<64
    · have he : i=inputIndex 128 (a+32) (aesKeyWordBlockWire 1 ⟨i.val-32,by omega⟩) := by
        apply Fin.ext; simp only [inputIndex,aesKeyWordBlockWire]; omega
      rw [he,(aes_key_word_core_base_output_diagonal q _).1]
      change 1≤b
      omega
    · by_cases h2 : i.val<96
      · have he : i=inputIndex 128 (a+32) (aesKeyWordBlockWire 2 ⟨i.val-64,by omega⟩) := by
          apply Fin.ext; simp only [inputIndex,aesKeyWordBlockWire]; omega
        rw [he,(aes_key_word_core_base_output_diagonal q _).2]
        change 1≤b
        omega
      · by_cases h3 : i.val<128
        · have he : i=inputIndex 128 (a+32) (aesKeyWordBlockWire 3 ⟨i.val-96,by omega⟩) := by
            apply Fin.ext; simp only [inputIndex,aesKeyWordBlockWire]; omega
          rw [he,aes_key_word_core_temporary_diagonal]
          exact ht _
        · by_cases h4 : i.val<128+a
          · have he : i=auxIndex 128 (a+32) (inputIndex a 32 ⟨i.val-128,by omega⟩) := by
              apply Fin.ext; simp only [inputIndex,auxIndex]; omega
            rw [he,aes_key_word_core_byte_auxiliary_diagonal]
            exact hq _
          · have he : i=auxIndex 128 (a+32) (auxIndex a 32 ⟨i.val-(128+a),by omega⟩) := by
              apply Fin.ext; simp only [auxIndex]; omega
            rw [he,aes_key_word_core_xor_auxiliary_diagonal]
            exact hb

/-- The byte bound49 survives the actual merged temporary+1 contribution (at most27). -/
theorem tower_forward4_msb_key_word_core_diagonal_bound (c : Assignment 32)
    (i : Fin (128+(94*4+32))) :
    ((aesKeyWordCoreQubo (aesRotSubConstantQubo
      (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks))) c)).linear i).natAbs≤49 := by
  have hq (u : Fin (64+94*4)) :
      ((aesRotSubConstantQubo
        (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks))) c).linear u).natAbs≤49 := by
    have h := (tower_forward4_msb_rot_rcon_twice_symmetric_maximum c).1 u u
    simp only [↓reduceIte,Int.natAbs_mul] at h
    change 2*Int.natAbs _≤98 at h
    omega
  have ht (u : Fin 32) :
      ((aesRotSubConstantQubo
        (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks))) c).linear
        (inputIndex 64 (94*4) (auxIndex 32 32 u))+1).natAbs≤49 := by
    have h := tower_forward4_msb_rot_rcon_output_diagonal_26 c u
    have htri := Int.natAbs_add_le
      ((aesRotSubConstantQubo
        (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks))) c).linear
        (inputIndex 64 (94*4) (auxIndex 32 32 u))) 1
    change _≤_+1 at htri
    omega
  exact aes_key_word_core_diagonal_bound (94*4) 49 _ (by decide) hq ht i

theorem tower_forward4_msb_key_word_core_diagonal_attained (c : Assignment 32) :
    (aesKeyWordCoreQubo (aesRotSubConstantQubo
      (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks))) c)).linear
      (auxIndex 128 (94*4+32) (inputIndex (94*4) 32 66))=49 := by
  rw [aes_key_word_core_byte_auxiliary_diagonal]
  have h := (tower_forward4_msb_rot_rcon_twice_symmetric_maximum c).2
  change 2*((aesRotSubConstantQubo
    (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks))) c).linear
      (auxIndex 64 (94*4) 66))=98 at h
  omega

/-- Existential reclassification preserves every actual diagonal. -/
theorem aes_key_word_flat_diagonal_bound (a b : Nat) (q : Quadratic (64+a))
    (h : ∀ i, ((aesKeyWordCoreQubo q).linear i).natAbs≤b)
    (i : Fin (96+(32+(a+32)))) : ((aesKeyWordFlatQubo q).linear i).natAbs≤b := by
  let u : Fin (128+(a+32)) := ⟨i.val,by have hi := i.isLt; omega⟩
  have he : reassociatePrimaryWires 96 32 (a+32) u=i := by apply Fin.ext; rfl
  have ht := (existential_primary_coefficient_transport 96 32 (a+32) (aesKeyWordCoreQubo q)).2.1 u
  change (aesKeyWordFlatQubo q).linear (reassociatePrimaryWires 96 32 (a+32) u)=_ at ht
  rw [he] at ht
  rw [ht]
  exact h u

theorem tower_forward4_msb_key_word_flat_diagonal_bound (c : Assignment 32)
    (i : Fin (96+(32+(94*4+32)))) :
    ((aesKeyWordFlatQubo (aesRotSubConstantQubo
      (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks))) c)).linear i).natAbs≤49 := by
  exact aes_key_word_flat_diagonal_bound (94*4) 49 _
    (tower_forward4_msb_key_word_core_diagonal_bound c) i

theorem tower_forward4_msb_key_word_flat_diagonal_attained (c : Assignment 32) :
    (aesKeyWordFlatQubo (aesRotSubConstantQubo
      (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks))) c)).linear
      (auxIndex 96 (32+(94*4+32)) (auxIndex 32 (94*4+32) (inputIndex (94*4) 32 66)))=49 := by
  rw [aes_key_word_flat_byte_auxiliary_diagonal]
  have h := tower_forward4_msb_key_word_core_diagonal_attained c
  rw [aes_key_word_core_byte_auxiliary_diagonal] at h
  exact h

end CryptoQUBO
